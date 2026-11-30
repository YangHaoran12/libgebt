// Global assembly and the sparse direct solve.
// kynema-fmb counterparts: src/step/assemble_system_{residual,matrix}.hpp,
// src/step/assemble_constraints_{residual,matrix}.hpp, src/step/solve_system.hpp.
#include "gebt/solver/assembler.hpp"

#include <cmath>
#include <vector>

#include "gebt/math/quaternion.hpp"
#include "gebt/step/step.hpp"
#include "gebt/system/beam_kernels.hpp"
#include "gebt/system/mass_kernels.hpp"
#include "gebt/system/spring_kernels.hpp"

namespace gebt::solver {

namespace {


// Adds into A(row, col). The pattern was fixed by Model::Finalize(), so coeffRef always
// hits an existing entry; going through Eigen keeps this independent of how SparseLU or
// setFromTriplets happened to order the inner indices.
inline void AddTo(SparseMat& A, int row, int col, double value) {
    A.coeffRef(row, col) += value;
}
}  // namespace

SparseMat MakeMatrix(const Sparsity& sp) {
    // Build the exact pattern from the precomputed CSR arrays, then compress once.
    // Values are indexed through a (row,col) -> value lookup built at the same time, so
    // assembly never has to assume Eigen's internal ordering matches our row_ptr.
    SparseMat A(sp.n_dofs, sp.n_dofs);
    A.reserve(Eigen::VectorXi::Constant(sp.n_dofs, 0));
    A.makeCompressed();
    // Reserve per-row counts, then insert explicitly so inner indices stay sorted.
    std::vector<Eigen::Triplet<double, int>> triplets;
    triplets.reserve(static_cast<std::size_t>(sp.col_ind.size()));
    for (int row = 0; row < sp.n_dofs; ++row) {
        for (int k = sp.row_ptr[row]; k < sp.row_ptr[row + 1]; ++k) {
            triplets.emplace_back(row, sp.col_ind[static_cast<std::size_t>(k)], 0.);
        }
    }
    A.setFromTriplets(triplets.begin(), triplets.end());
    A.makeCompressed();
    return A;
}

Assembler::Assembler(const Model& model, const Sparsity& sp) : model_(model), sp_(sp) {}

void Assembler::AssembleResidual(const elements::Beams& beams, const State& s,
                                 const std::vector<double>& lambda, bool include_tangent,
                                 std::vector<double>& out) const {
    // B^T lambda uses the RAW gradient: kynema computes b_lambda_res with b_grad_trans
    // OUTSIDE the include_tangent branch (calculate_constraint_residual_gradient.hpp:329-330),
    // while only the assembled matrix blocks get the tangent multiplication. Those two are
    // different operators, and kynema's Newton is therefore quasi-Newton with respect to the
    // multipliers -- that is upstream behaviour, reproduced here deliberately.
    std::fill(out.begin(), out.end(), 0.);

    // Applied loads belong to nodes, which can be shared by several elements.
    const auto& layout = model_.Layout();
    for (int node = 0; node < layout.n_nodes; ++node) {
        const int base = layout.node_freedom_map[node];
        for (int c = 0; c < layout.active_dofs[node]; ++c) {
            out[static_cast<std::size_t>(base + c)] = -s.f[node](c);
        }
    }

    // Internal element forces, scattered to the system rows. kynema builds
    // b = R_internal - f and negates the whole vector before the solve.
    // The residual must be recomputed from the CURRENT state every call: Beams is a
    // read-only view built once, so e.residual holds stale/zero values otherwise.
    std::vector<Vec6> element_residual;
    for (const auto& e : beams.elems) {
        system::IntegrateResidual(e, s, element_residual);
        for (int i = 0; i < e.n_nodes; ++i) {
            const int base = e.node_freedom_table[i];
            for (int c = 0; c < 6; ++c) {
                out[static_cast<std::size_t>(base + c)] +=
                    element_residual[static_cast<std::size_t>(i)](c);
            }
        }
    }

    // Point masses / rigid bodies: one block of Fi - Fg at the element's node.
    // kynema contributes the same residual terms through
    // step/update_system_variables_masses.hpp + solver/contribute_masses_to_vector.hpp.
    const Vec3 gravity{model_.gravity[0], model_.gravity[1], model_.gravity[2]};
    for (const auto& e : model_.GetMassElements()) {
        const int base = layout.node_freedom_map[e.node];
        const Vec6 residual = system::MassResidual(e, gravity, s);
        for (int c = 0; c < 6; ++c) {
            out[static_cast<std::size_t>(base + c)] += residual(c);
        }
    }

    // Axial springs: +f at node0, -f at node1, translational dofs only.
    for (const auto& e : model_.GetSpringElements()) {
        const Vec3 f = system::SpringForce(e, s);
        const int base0 = layout.node_freedom_map[e.node0];
        const int base1 = layout.node_freedom_map[e.node1];
        for (int c = 0; c < 3; ++c) {
            out[static_cast<std::size_t>(base0 + c)] += f(c);
            out[static_cast<std::size_t>(base1 + c)] -= f(c);
        }
    }

    // Constraint contributions: Phi into the constraint rows, B^T lambda into the node rows.
    const auto& constraints = model_.GetConstraints();
    for (const auto& c : constraints) {
        Vec6 phi;
        Mat6 B_base;
        Mat6 B_target;
        ConstraintResidualAndGradient(c, s, phi, B_base, B_target);
        // kynema computes the B^T lambda term from `b_grad_trans`, i.e. the transpose of the
        // RAW gradient, OUTSIDE the include_tangent branch
        // (calculate_constraint_residual_gradient.hpp:322-330). Only the blocks that go into
        // the matrix get the tangent multiplication. Copy that exactly.

        const int n_rows = NumRowsForConstraint(c.type);
        for (int r = 0; r < n_rows; ++r) {
            out[static_cast<std::size_t>(c.row_begin + r)] += phi(r);
        }

        // B^T lambda. B_base/B_target are true Jacobians, i.e. B(row, col) = dPhi_row/dq_col,
        // so the node-dof entry is sum over rows of B(row, col) * lambda(row).
        const int lambda_begin = c.row_begin - layout.n_system_dofs;
        const int base = layout.node_freedom_map[c.base];
        for (int r = 0; r < n_rows; ++r) {
            for (int col = 0; col < 6; ++col) {
                out[static_cast<std::size_t>(base + col)] += B_base(r, col) * lambda[lambda_begin + r];
            }
        }
        if (c.type == ConstraintType::RigidJoint || c.type == ConstraintType::RevoluteJoint ||
            c.type == ConstraintType::RotationControl ||
            c.type == ConstraintType::RigidJoint6DOFsTo3DOFs) {
            const int tgt = layout.node_freedom_map[c.target];
            for (int r = 0; r < n_rows; ++r) {
                for (int col = 0; col < 6; ++col) {
                    out[static_cast<std::size_t>(tgt + col)] +=
                        B_target(r, col) * lambda[lambda_begin + r];
                }
            }
        }

        // Applied revolute-joint torque. kynema writes it into the TARGET node's rotational
        // residual rows as torque * (R_target * axis) (constraints/calculate_revolute_joint_force.hpp:40-45,
        // step/assemble_constraints_residual.hpp:27-33): the moment is applied about the hinge axis
        // carried by the target rotation. It is a load, so it enters this residual with the same
        // sign convention as State::f (out = -f + ... becomes b = +f after Solve() negates), and
        // kynema adds its system_residual_terms to b before negating -- verified against the
        // kynema golden of RotatingBeamTest.GeneratorTorque_Tilt0.
        if (c.type == ConstraintType::RevoluteJoint && c.control != nullptr) {
            const double torque = *c.control;
            if (torque != 0.) {
                const Vec3 axis = RevoluteJointAxis(c);
                const Vec3 moment = torque * math::RotateVectorByQuaternion(s.r[c.target], axis);
                const int tgt = layout.node_freedom_map[c.target];
                for (int k = 0; k < 3; ++k) out[static_cast<std::size_t>(tgt + 3 + k)] += moment(k);
            }
        }
    }
}

void Assembler::BuildStructuralTriplets(const elements::Beams& beams, const State& s,
                                        const StepParameters& params,
                                        std::vector<Eigen::Triplet<double, int>>& triplets) const {
    for (const auto& e : beams.elems) {
        system::ElementTangentBlocks tb;
        system::IntegrateTangent(e, s, params, tb);

        const int P = e.n_nodes;
        for (int i = 0; i < P; ++i) {
            for (int j = 0; j < P; ++j) {
                const auto idx = static_cast<std::size_t>(i * P + j);
                const Mat6 S = tb.mass[idx] + tb.damping[idx] + tb.stiffness[idx];
                const int row_base = e.node_freedom_table[i];
                const int col_base = e.node_freedom_table[j];
                for (int a = 0; a < 6; ++a)
                    for (int b = 0; b < 6; ++b)
                        if (S(a, b) != 0.) triplets.emplace_back(row_base + a, col_base + b, S(a, b));
            }
        }
    }

    // Point masses / rigid bodies: one 6x6 block per element on its node's diagonal.
    for (const auto& e : model_.GetMassElements()) {
        const Mat6 S = system::MassTangent(e, s, params);
        const int base = model_.Layout().node_freedom_map[e.node];
        for (int a = 0; a < 6; ++a)
            for (int b = 0; b < 6; ++b)
                if (S(a, b) != 0.) triplets.emplace_back(base + a, base + b, S(a, b));
    }

    // Axial springs: [[A, -A], [-A, A]] on the two nodes' translational blocks. kynema only
    // contributes spring stiffness when StepParameters::include_stiffness is set
    // (step/assemble_system_matrix.hpp:49-58).
    if (params.include_stiffness) {
        for (const auto& e : model_.GetSpringElements()) {
            const Mat3 A_spring = system::SpringStiffness(e, s);
            const int base0 = model_.Layout().node_freedom_map[e.node0];
            const int base1 = model_.Layout().node_freedom_map[e.node1];
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    if (A_spring(a, b) == 0.) continue;
                    triplets.emplace_back(base0 + a, base0 + b, A_spring(a, b));
                    triplets.emplace_back(base0 + a, base1 + b, -A_spring(a, b));
                    triplets.emplace_back(base1 + a, base0 + b, -A_spring(a, b));
                    triplets.emplace_back(base1 + a, base1 + b, A_spring(a, b));
                }
            }
        }
    }

}

void Assembler::AssembleStructuralMatrix(const elements::Beams& beams, const State& s,
                                         const StepParameters& params, SparseMat& A) const {
    std::vector<Eigen::Triplet<double, int>> triplets;
    BuildStructuralTriplets(beams, s, params, triplets);
    const int n = model_.Layout().n_dofs;
    A = SparseMat(n, n);
    A.setFromTriplets(triplets.begin(), triplets.end(),
                      [](const double& a, const double& b) { return a + b; });
    A.makeCompressed();
}

void Assembler::AssembleSystemMatrix(const elements::Beams& beams, const State& s,
                                     const StepParameters& params, SparseMat& A) const {
    // Assemble through triplets: coeffRef on a RowMajor matrix can reallocate and
    // invalidate value pointers, and SparseLU wants the pattern stable.
    std::vector<Eigen::Triplet<double, int>> triplets;
    BuildStructuralTriplets(beams, s, params, triplets);

    const auto& constraints = model_.GetConstraints();
    for (const auto& c : constraints) {
        Vec6 phi;
        Mat6 B_base;
        Mat6 B_target;
        ConstraintResidualAndGradient(c, s, phi, B_base, B_target);
        // kynema's assembled KKT block is INTENTIONALLY ASYMMETRIC
        // (calculate_constraint_residual_gradient.hpp:324-340 + assemble_constraints_matrix):
        //   constraint rows        <- b_grad_tan  = B * T   (acts on rotation-vector increments)
        //   node rows, lambda cols <- b_grad_trans = raw B^T
        // Constraint rows are ALWAYS post-multiplied by the node tangent: kynema's
        // UpdateConstraintVariables applies the tangent with its default `true` argument and
        // never reads StepParameters::include_tangent (step/step.hpp:70,
        // step/update_constraint_variables.hpp:14). StepParameters::include_tangent only gates
        // the beam stiffness block (kynema step_parameters.hpp:27).
        Mat6 Bt_base = B_base;
        Mat6 Bt_target = B_target;
        ApplyNodeTangent(s, c.base, Bt_base);
        if (c.type == ConstraintType::RigidJoint || c.type == ConstraintType::RevoluteJoint ||
            c.type == ConstraintType::RotationControl ||
            c.type == ConstraintType::RigidJoint6DOFsTo3DOFs)
            ApplyNodeTangent(s, c.target, Bt_target);

        const int n_rows = NumRowsForConstraint(c.type);
        const int base_dof = model_.Layout().node_freedom_map[c.base];
        const bool two_nodes =
            c.type == ConstraintType::RigidJoint || c.type == ConstraintType::RevoluteJoint ||
            c.type == ConstraintType::RotationControl ||
            c.type == ConstraintType::RigidJoint6DOFsTo3DOFs;
        const int target_dof =
            two_nodes ? model_.Layout().node_freedom_map[c.target] : base_dof;

        for (int r = 0; r < n_rows; ++r) {
            const int row = c.row_begin + r;
            for (int col = 0; col < 6; ++col) {
                // Constraint row: B*T (b_grad_tan).
                if (two_nodes && Bt_target(r, col) != 0.)
                    triplets.emplace_back(row, target_dof + col, Bt_target(r, col));
                if (Bt_base(r, col) != 0.)
                    triplets.emplace_back(row, base_dof + col, Bt_base(r, col));
                // Node row, lambda column: raw B^T (b_grad_trans), NOT the tangent one.
                if (B_base(r, col) != 0.)
                    triplets.emplace_back(base_dof + col, row, B_base(r, col));
                if (two_nodes && B_target(r, col) != 0.)
                    triplets.emplace_back(target_dof + col, row, B_target(r, col));
            }
        }
    }

    // Bottasso scaling is deliberately NOT applied here; see the note in Solve().
    const int n = model_.Layout().n_dofs;
    A = SparseMat(n, n);
    A.setFromTriplets(triplets.begin(), triplets.end(),
                      [](const double& a, const double& b) { return a + b; });
    A.makeCompressed();
}

bool Assembler::Solve(SparseMat& A, std::vector<double>& rhs,
                      const StepParameters& params) const {
    const auto& layout = model_.Layout();
    const int n_sys = layout.n_system_dofs;

    // Bottasso scaling is deliberately NOT applied.
    //
    // kynema multiplies the beam blocks of A and the system rows of b by conditioner = beta*h^2
    // (solver/contribute_beams_to_sparse_matrix.hpp:62, solver/condition_system.hpp:16,
    // step/solve_system.hpp:20-25) and divides the solved multipliers by the same factor
    // (solver/condition_system.hpp:30, step/solve_system.hpp:34-38). In exact arithmetic this is
    // a row scaling of the KKT system: dq is unchanged and dlambda is a c-scaled copy, so the
    // converged solution is identical.
    //
    // It is not free with Eigen::SparseLU, which has no internal equilibration (kynema's KLU
    // does). Measured on the revolute-hinge model of tests/revolute_joint.cpp: the scaled KKT
    // matrix factorises with info() == NumericalIssue, while the unscaled one solves to
    // |Ax-b| = 1.1e-12. Dense SVD of the same 47x47 system gives cond = 2.2e22 scaled versus
    // 9.9e20 unscaled, because only the system block is scaled and the constraint coupling blocks
    // B/B^T are not. So the port solves the unscaled system, leaves StepParameters::conditioner
    // unused, and reports the deviation here instead of silently writing a comment that claims
    // otherwise.
    for (auto& v : rhs) v = -v;   // b <- -b, kynema solve_system.hpp:25

    // Eigen::SparseLU requires a COLUMN-major matrix. A row-major input can factorise
    // "successfully" while returning a wrong solution (reproduced on a random 8x8: residual
    // 3.97 vs 2.9e-16). Our beam KKT matrices happen to come out benign, but a denser or
    // jointed model would silently return garbage, so copy.
    using ColMat = Eigen::SparseMatrix<double, Eigen::ColMajor, int>;
    const ColMat Ac = A;
    // Note: SparseLU::info() asserts unless the decomposition is initialised, so it may
    // only be queried after factorize(); querying it right after analyzePattern aborts in a
    // debug build and is meaningless in a release one.
    Eigen::SparseLU<ColMat> lu;
    lu.analyzePattern(Ac);
    lu.factorize(Ac);
    if (lu.info() != Eigen::Success) return false;

    Eigen::Map<Eigen::VectorXd> b(rhs.data(), static_cast<Eigen::Index>(rhs.size()));
    Eigen::VectorXd x = lu.solve(b);
    if (lu.info() != Eigen::Success) return false;
    // Guard against a factorisation that reports success but is unusable. Scale the check
    // by |A||x| so it is meaningful for both very small and very large right-hand sides.
    const double scale = std::max(1e-30, (Ac * x).norm() + b.norm());
    if (!x.allFinite() || (Ac * x - b).norm() > 1e-8 * scale) return false;

    for (std::size_t i = 0; i < rhs.size(); ++i) rhs[i] = x[static_cast<Eigen::Index>(i)];
    (void)n_sys;
    return true;
}

}  // namespace gebt::solver
