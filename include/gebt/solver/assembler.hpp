#pragma once
// Global assembly and the sparse direct solve. kynema-fmb counterpart: src/solver/*.hpp
// (contribute_*, create_full_matrix) and src/step/{assemble_system_*,
// assemble_constraints_*, solve_system}.hpp. Backend: Eigen::SparseLU (no DSS TPLs).
#include <Eigen/Sparse>
#include <string>
#include <vector>

#include "gebt/elements/beams.hpp"
#include "gebt/model/model.hpp"
#include "gebt/model/sparsity.hpp"
#include "gebt/state/state.hpp"
#include "gebt/system/beam_kernels.hpp"

namespace gebt::solver {

using SparseMat = Eigen::SparseMatrix<double, Eigen::RowMajor, int>;

// Reserves the value buffer for `sp` (pattern must already be built by Model::Finalize).
SparseMat MakeMatrix(const Sparsity& sp);

class Assembler {
public:
    // `sp` must outlive the assembler.
    Assembler(const Model& model, const Sparsity& sp);

    // Residual r = [R + B^T lambda ; Phi] into `out` (size model.Layout().n_dofs).
    // `include_tangent` must match AssembleSystemMatrix: the B^T lambda term in the
    // residual and the B/B^T blocks in the matrix have to use the same B.
    void AssembleResidual(const elements::Beams& beams, const State& s,
                          const std::vector<double>& lambda, bool include_tangent,
                          std::vector<double>& out) const;

    // Counterpart of AssembleSystemMatrix + AssembleConstraintsMatrix.
    // Uses the precomputed element tangent blocks; constraint blocks come from `constraints_`.
    void AssembleSystemMatrix(const elements::Beams& beams, const State& s,
                              const StepParameters& params, SparseMat& A) const;

    // The same assembly WITHOUT the constraint blocks: only beams, mass elements and springs.
    // kynema-fmb's AssembleSystemMatrix does exactly this (assemble_system_matrix.hpp:20-52 adds
    // beams/masses/springs; constraints are assembled in a separate pass), and
    // step/extract_system_matrices.hpp calls it to export M/C/K. Callers that want the pure
    // structural operator take the top-left n_system_dofs block.
    void AssembleStructuralMatrix(const elements::Beams& beams, const State& s,
                                  const StepParameters& params, SparseMat& A) const;

    // Bottasso scaling + Eigen::SparseLU on the as-assembled (forward) system.
    // Returns false if the factorisation failed.
    // Solve-status reporting is commented out until something needs it: the undetermined-spin
    // case is caught structurally at the end of Model::Finalize, which is earlier and names the
    // node ids. Re-enable with the commented block in src/step/step.cpp if a caller ever needs
    // to tell a failed factorisation from a bad residual.
    // enum class SolveStatus {
    //     Ok,
    //     FactorizationFailed,
    //     BadResidual
    // };
    // bool Solve(SparseMat& A, std::vector<double>& rhs, const StepParameters& params,
    //            SolveStatus* status = nullptr) const;
    bool Solve(SparseMat& A, std::vector<double>& rhs, const StepParameters& params) const;

private:
    void BuildStructuralTriplets(const elements::Beams& beams, const State& s,
                                 const StepParameters& params,
                                 std::vector<Eigen::Triplet<double, int>>& triplets) const;

    const Model& model_;
    const Sparsity& sp_;
};

// Constraint residual Phi and gradients B (base/target 6x6 blocks) for one constraint.
// Counterpart of kynema-fmb constraints/calculate_constraint_residual_gradient.hpp.
// Returns the RAW constraint gradient B(row, col) = dPhi_row/dq_col.
//
// The caller applies the node tangent operator where kynema does: the assembled B/B^T
// blocks are post-multiplied by T (so they act on rotation-vector increments), but the
// B^T lambda term in the residual uses the RAW B (kynema
// calculate_constraint_residual_gradient.hpp:329-330 computes b_lambda_res with
// b_grad_trans, outside the include_tangent branch). Mixing the two makes the multiplier
// iteration diverge.
void ConstraintResidualAndGradient(const Constraint& c, const State& s, Vec6& phi, Mat6& B_base,
                                   Mat6& B_target);

// Per-step constraint output. kynema's constraints/calculate_constraint_output.hpp:30-39 only
// dispatches on the constraint type; the revolute case is
// constraints/calculate_revolute_joint_output.hpp:30-90, which projects the rotation, angular
// velocity and angular acceleration onto the joint axis carried by the target node and stores
// them at 87-89.
// Only revolute joints produce a value: Constraint::output is left untouched for other types.
void CalculateConstraintOutput(const Constraint& c, const State& s);

// Unit hinge axis of a revolute joint. kynema normalizes the input axis and, when it is exactly
// zero, falls back to the normalized initial offset X0 (constraints/constraints.hpp:301-303); both
// the residual and the applied torque use that same direction.
Vec3 RevoluteJointAxis(const Constraint& c);

// Applies the tangent operator to a gradient block: B <- B * T, where State::tangent
// already stores T^T, so no further transpose is needed.
void ApplyNodeTangent(const State& s, std::uint32_t node, Mat6& B);

}  // namespace gebt::solver
