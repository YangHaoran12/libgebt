// Finite-difference verification of every constraint Jacobian, under libgebt's LEFT
// (spatial) increment convention: r <- exp(psi) (x) r_prev.
//
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <vector>

#include "gebt/elements/beams.hpp"
#include "gebt/math/quaternion.hpp"
#include "gebt/model/model.hpp"
#include "gebt/solver/assembler.hpp"
#include "gebt/state/state.hpp"
#include "gebt/step/step.hpp"

using namespace gebt;

namespace {

int failures = 0;
void Check(bool ok, const char* what, double err) {
    if (!ok) {
        std::printf("FAIL %-46s (%.3e)\n", what, err);
        ++failures;
    } else {
        std::printf("ok   %-46s (%.3e)\n", what, err);
    }
}

Quat LeftRotate(const Quat& r, const Vec3& d) {
    return math::QuaternionCompose(math::RotationVectorToQuaternion(d), r);
}

// Relative error of the analytic rotation Jacobian block against a central difference.
double RotationBlockError(const Constraint& c, const State& s, bool use_target,
                          int row_begin, int n_rows, bool allow_zero = false) {
    const double eps = 1e-7;
    const auto node = use_target ? c.target : c.base;
    Mat6 num = Mat6::Zero();
    for (int k = 0; k < 3; ++k) {
        Vec3 d = Vec3::Zero();
        d(k) = eps;
        State sp = s;
        State sm = s;
        sp.r[node] = LeftRotate(s.r[node], d);
        sm.r[node] = LeftRotate(s.r[node], -d);
        Vec6 pp;
        Vec6 pm;
        Mat6 a1, a2;
        solver::ConstraintResidualAndGradient(c, sp, pp, a1, a2);
        solver::ConstraintResidualAndGradient(c, sm, pm, a1, a2);
        num.col(3 + k) = (pp - pm) / (2. * eps);
    }
    Vec6 phi;
    Mat6 Bb, Bt;
    solver::ConstraintResidualAndGradient(c, s, phi, Bb, Bt);
    const Mat6& B = use_target ? Bt : Bb;
    // The block must actually be non-zero: an identically-zero analytic block compared
    // against an identically-zero finite difference would otherwise score a perfect 0 and
    // hide a constraint that constrains nothing (this is how the degenerate revolute axis
    // hid). Signal that as a huge error so the test fails.
    // Guard against an identically-zero block scoring a perfect 0. Checked per row rather
    // than over the whole block: with a zero offset, Phi_pos genuinely does not depend on
    // the base rotation, so those rows are allowed to be zero while the others are not.
    double magnitude = 0.;
    for (int r = row_begin; r < row_begin + n_rows; ++r) {
        double row_mag = 0.;
        for (int k = 0; k < 3; ++k) row_mag += std::abs(num(r, 3 + k));
        magnitude = std::max(magnitude, row_mag);
    }
    if (magnitude < 1e-9) return allow_zero ? 0. : 1e9;  // guards all-zero rows

    double e = 0., ref = 0.;
    for (int r = row_begin; r < row_begin + n_rows; ++r) {
        for (int k = 0; k < 3; ++k) {
            e += std::abs(B(r, 3 + k) - num(r, 3 + k));
            ref += std::abs(num(r, 3 + k));
        }
    }
    return e / std::max(ref, 1e-12);
}

State MakeState(Model& m) {
    State s;
    s.InitFromModel(m);
    return s;
}

void AddBeam(Model& m) {
    BeamElement be;
    be.node_ids = {0, 1};
    Mat6 Z = Mat6::Zero();
    for (int i = 0; i < 6; ++i) Z(i, i) = 1.;
    be.sections.push_back(BeamSection{0., Z, Z});
    be.sections.push_back(BeamSection{1., Z, Z});
    be.quadrature = {{-0.5, 1.0}, {0.5, 1.0}};
    m.AddBeamElement(be);
}

void Seed(Model& m) {
    // Non-trivial reference poses so no block is accidentally zero.
    m.GetNodes()[0].qu0 =
        math::NormalizeQuaternion(math::RotationVectorToQuaternion(Vec3{0.2, -0.1, 0.3}));
    m.GetNodes()[1].qu0 =
        math::NormalizeQuaternion(math::RotationVectorToQuaternion(Vec3{-0.15, 0.25, 0.1}));
    m.GetNodes()[0].x0 = {0., 0., 0.};
    m.GetNodes()[1].x0 = {2., 0.3, -0.2};
    m.GetNodes()[0].s = 0.;
    m.GetNodes()[1].s = 1.;
}

}  // namespace

int main() {
    const double tol = 1e-5;

    // ---- RigidJoint at several offsets (X0 = 0 is the case the cantilever never hits) ----
    for (Vec3 X0 : {Vec3(0., 0., 0.), Vec3(0.3, 0., 0.), Vec3(1., 0.2, -0.3)}) {
        Model m;
        m.gravity = {0., 0., 0.};
        m.AddNode(Node{});
        m.AddNode(Node{});
        Seed(m);
        AddBeam(m);
        m.AddRigidJoint(0, 1, X0);
        m.Finalize();
        State s = MakeState(m);
        // non-zero relative pose so dPhi/dtheta is not trivially identity
        s.u[1] = Vec3{0.02, -0.01, 0.03};
        s.u[0] = Vec3{-0.01, 0.02, 0.0};
        s.r[0] = math::RotationVectorToQuaternion(Vec3{0.2, -0.1, 0.3});
        s.r[1] = math::RotationVectorToQuaternion(Vec3{-0.15, 0.25, 0.1});
        const auto& c = m.GetConstraints()[0];
        char name[96];
        std::snprintf(name, sizeof(name), "RigidJoint X0=(%.1f,%.1f,%.1f) target", X0(0), X0(1),
                      X0(2));
        Check(RotationBlockError(c, s, true, 3, 3) < tol, name, RotationBlockError(c, s, true, 3, 3));
        std::snprintf(name, sizeof(name), "RigidJoint X0=(%.1f,%.1f,%.1f) base", X0(0), X0(1),
                      X0(2));
        // With X0 = 0 the position residual carries no base-rotation dependence at all;
        // that is correct, so the all-zero guard is waived for this case only.
        const bool allow_zero = X0.norm() < 1e-12;
        Check(RotationBlockError(c, s, false, 0, 3, allow_zero) < tol, name,
              RotationBlockError(c, s, false, 0, 3, allow_zero));
        const auto error = RotationBlockError(c, s, false, 3, 3);
        Check(error < tol, "RigidJoint base angular rows", error);
    }

    // ---- FixedBC / PrescribedBC ----
    {
        Model m;
        m.gravity = {0., 0., 0.};
        m.AddNode(Node{});
        m.AddNode(Node{});
        Seed(m);
        AddBeam(m);
        m.AddFixedBC(0);
        m.Finalize();
        State s = MakeState(m);
        s.u[0] = Vec3{0.01, -0.02, 0.03};
        s.r[0] = math::RotationVectorToQuaternion(Vec3{0.2, -0.1, 0.3});
        const auto& c = m.GetConstraints()[0];
        Check(RotationBlockError(c, s, false, 3, 3) < tol, "FixedBC rotation rows",
              RotationBlockError(c, s, false, 3, 3));
    }

    {
        Model m;
        m.gravity = {0., 0., 0.};
        for (int i = 0; i < 2; ++i) {
            Node node;
            node.s = i;
            node.x0 = i * Vec3::UnitX();
            m.AddNode(node);
        }
        AddBeam(m);
        const auto root = m.AddPrescribedBC(0, Vec3::Zero(), Quat{1., 0., 0., 0.});
        m.Finalize();
        elements::Beams beams;
        beams.Build(m);
        const auto params = StepParameters::FromRhoInf(false, 30, 1., 0., 1.e-11, 1.e-9);
        for (const double angle : {std::numbers::pi - .001, std::numbers::pi}) {
            for (const double sign : {1., -1.}) {
                const Quat demand = sign * math::RotationVectorToQuaternion(angle * Vec3::UnitX());
                m.SetPrescribedDisplacement(root, Vec3::Zero(), demand);
                State s = MakeState(m);
                std::vector<double> lambda(m.Layout().n_constraint_dofs, 0.);
                const auto result = step::SolveStep(m, beams, m.SparsityPattern(), s, lambda, params);
                const double error = std::min((s.r[0] - demand).norm(), (s.r[0] + demand).norm());
                Check(result.converged && error < 1.e-9, "PrescribedBC near or at half turn", error);
            }
        }
    }

    // ---- RevoluteJoint about three different axes ----
    for (Vec3 axis : {Vec3(1., 0., 0.), Vec3(0., 1., 0.), Vec3(0., -1., 0.),
                      Vec3(0., 0., 1.), Vec3(1., 1., 1.).normalized()}) {
        Model m;
        m.gravity = {0., 0., 0.};
        m.AddNode(Node{});
        m.AddNode(Node{});
        Seed(m);
        AddBeam(m);
        m.AddRevoluteJoint(0, 1, axis, nullptr);
        m.Finalize();
        State s = MakeState(m);
        s.u[1] = Vec3{0.02, -0.01, 0.03};
        const auto& c = m.GetConstraints()[0];
        char name[96];
        std::snprintf(name, sizeof(name), "RevoluteJoint axis=(%.1f,%.1f,%.1f) target", axis(0),
                      axis(1), axis(2));
        Check(RotationBlockError(c, s, true, 3, 2) < tol, name,
              RotationBlockError(c, s, true, 3, 2));
        std::snprintf(name, sizeof(name), "RevoluteJoint axis=(%.1f,%.1f,%.1f) base", axis(0),
                      axis(1), axis(2));
        Check(RotationBlockError(c, s, false, 3, 2) < tol, name,
              RotationBlockError(c, s, false, 3, 2));
    }


    // ---- RotationControl: ordering and Jacobian ----
    // Regression guard for the composition order. kynema's residual is
    // axial(R_t Rc^-1 R_b^-1) (calculate_rotation_control_constraint.hpp:95-100), i.e. the
    // constraint is satisfied when R_t = R_b R_c: the command sits BETWEEN the base and the
    // target. Computing R_t R_b^-1 Rc^-1 instead only agrees when R_b commutes with Rc, so a
    // base node that carries an azimuth (test_rotating_beam's compound case) would be wrong.
    for (const Vec3& axis : {Vec3(1., 0., 0.), Vec3{0., 2., 0.}}) {  // second one is non-unit
        double control = 0.3;
        Model m;
        m.gravity = {0., 0., 0.};
        m.AddNode(Node{});
        m.AddNode(Node{});
        Seed(m);
        AddBeam(m);
        m.AddRotationControl(0, 1, axis, &control);
        m.Finalize();
        State s = MakeState(m);
        s.u[0] = Vec3{-0.01, 0.02, 0.0};
        s.u[1] = Vec3{0.02, -0.01, 0.03};
        const Quat r_b = math::RotationVectorToQuaternion(Vec3{0.3, -0.2, 0.1});
        const Quat r_c =
            math::RotationVectorToQuaternion(axis.normalized() * control);
        const auto& c = m.GetConstraints()[0];

        // The constraint must be exactly satisfied by R_t = R_b R_c ...
        s.r[0] = r_b;
        s.r[1] = math::QuaternionCompose(r_b, r_c);
        Vec6 phi;
        Mat6 bb, bt;
        solver::ConstraintResidualAndGradient(c, s, phi, bb, bt);
        Check(phi.tail<3>().norm() < 1e-12, "RotationControl satisfied by R_t = R_b R_c",
              phi.tail<3>().norm());

        // ... and violated by the swapped order the port used to compute.
        s.r[1] = math::QuaternionCompose(r_c, r_b);
        solver::ConstraintResidualAndGradient(c, s, phi, bb, bt);
        Check(phi.tail<3>().norm() > 1e-2, "RotationControl rejects R_t = R_c R_b",
              phi.tail<3>().norm());

        s.r[0] = math::RotationVectorToQuaternion(Vec3{0.2, -0.1, 0.3});
        s.r[1] = math::RotationVectorToQuaternion(Vec3{-0.15, 0.25, 0.1});
        {
            char name[96];
            std::snprintf(name, sizeof(name), "RotationControl axis=(%.1f,%.1f,%.1f) target",
                          axis(0), axis(1), axis(2));
            const double e = RotationBlockError(c, s, true, 3, 3);
            Check(e < tol, name, e);
            std::snprintf(name, sizeof(name), "RotationControl axis=(%.1f,%.1f,%.1f) base pos",
                          axis(0), axis(1), axis(2));
            const double e_pos = RotationBlockError(c, s, false, 0, 3);
            Check(e_pos < tol, name, e_pos);
            std::snprintf(name, sizeof(name), "RotationControl axis=(%.1f,%.1f,%.1f) base rot",
                          axis(0), axis(1), axis(2));
            const double e_rot = RotationBlockError(c, s, false, 3, 3);
            Check(e_rot < tol, name, e_rot);
        }
    }

    if (failures == 0) std::printf("constraint_jacobian: ALL OK\n");
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
