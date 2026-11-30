// kynema-fmb tests/regression_tests/regression/verification/static_twisted_composite_beam_bending.cpp
// ported to libgebt.
//
// 15-node LSFE, 0 -> 90 deg reference twist, transversely isotropic section, tip load Pz = -4000 kN.
// kynema expected: ux = -1.14152599953942, uy = -1.71805334646388, uz = -3.59321324026952 (tol 1e-12)
//
// KEY POINT (the thing that makes this case hard to port):
//   kynema does NOT put the reference twist on the node reference orientation. beams/beam.cpp:119
//   hard-codes twist = 0 in TangentTwistToQuaternion(node_tangents[node], 0.). The twist enters
//   through the SECTION matrices instead, via math::RotateMatrix6(M_star, q_twist) where
//   q_twist = AngleAxis(twist, e1) -- see beam.cpp:254-255 for the two user keypoints and the
//   refinement loop at beam.cpp:305/321/379/415/442 for every interior section.
//
//   So the twist must be applied to EVERY refined section / quadrature point, i.e. evaluate
//   twist(s) at each section location and rotate that section's M*/C* by it. Interpolating the
//   two *already-rotated* keypoint matrices instead is WRONG: R(t) C R(t)^T is not linear in t,
//   so bilinear interpolation of the endpoints is only exact at t = 0 and t = 90 deg. Measured
//   error at t = 45 deg for this case's stiffness: 1.0e-2 relative (max element diff 2.0e8).
//
// Build: g++ -std=c++20 -O2 -I<libgebt>/include -I/usr/include/eigen3 case3.cpp <libgebt srcs>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <vector>

#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/math/quaternion.hpp"
#include "gebt/model/model.hpp"
#include "gebt/step/step.hpp"

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kLength = 10.;
constexpr int kNumNodes = 15;  // element_order = 14

int failures = 0;
void CheckNear(double got, double want, double tol, const char* what) {
    const double diff = std::abs(got - want);
    std::printf("  %-4s got %.15e want %.15e  diff %9.3e  rel %9.3e\n", what, got, want, diff,
                std::abs(diff / want));
    if (diff > tol * std::max(1.0, std::abs(want))) {
        std::printf("       -> FAIL (tol %.1e)\n", tol);
        ++failures;
    }
}

gebt::Mat6 Diag6(double a, double b, double c, double d, double e, double f) {
    gebt::Mat6 m = gebt::Mat6::Zero();
    m(0, 0) = a; m(1, 1) = b; m(2, 2) = c;
    m(3, 3) = d; m(4, 4) = e; m(5, 5) = f;
    return m;
}

// kynema math::LinearInterp(s, twist_grid, twist): piecewise-linear reference twist.
double TwistAt(double s, const std::vector<double>& twist_s, const std::vector<double>& twist_v) {
    if (twist_s.size() == 1) return twist_v.front();
    for (std::size_t k = 1; k < twist_s.size(); ++k) {
        if (s <= twist_s[k] || k == twist_s.size() - 1) {
            const double a = (s - twist_s[k - 1]) / (twist_s[k] - twist_s[k - 1]);
            return (1. - a) * twist_v[k - 1] + a * twist_v[k];
        }
    }
    return twist_v.back();
}

// kynema math::RotateMatrix6(m, q_twist): blkdiag(R,R) * m * blkdiag(R,R)^T.
// The twist is a rotation about the material 1-axis (the beam tangent).
gebt::Mat6 RotateMatrix6(gebt::Mat6 m, double twist) {
    const gebt::Quat q = gebt::math::RotationVectorToQuaternion(gebt::Vec3{twist, 0., 0.});
    const gebt::Mat3 R3 = gebt::math::QuaternionToRotationMatrix(q);
    gebt::Mat6 R6 = gebt::Mat6::Zero();
    R6.block<3, 3>(0, 0) = R3;
    R6.block<3, 3>(3, 3) = R3;
    return R6 * m * R6.transpose();
}

}  // namespace

int main() {
    using namespace gebt;

    // kynema stiffness (transversely isotropic, no material coupling); mass is a placeholder.
    const Mat6 C = Diag6(2.50e10, 8.2604167e9, 8.2604167e9, 1.41872656e8, 5.20833e8, 1.30208333e8);
    const Mat6 M = Mat6::Identity();

    // twist distribution: 0 at root, 90 deg at tip, linear in between
    const std::vector<double> twist_s{0., 1.};
    const std::vector<double> twist_v{0., 90. * kPi / 180.};

    Model model;
    model.gravity = {0., 0., 0.};  // kynema SolutionInput default

    // ---- nodes: 15 GLL-14 locations on [0,1], straight along x, twist NOT on q0 ----
    const auto gll = math::GetGllLocations(kNumNodes - 1);
    std::vector<std::uint32_t> ids;
    for (int i = 0; i < kNumNodes; ++i) {
        Node n;
        n.s = (gll[static_cast<std::size_t>(i)] + 1.) / 2.;
        n.x0 = Vec3{kLength * n.s, 0., 0.};
        // beam.cpp:119 -> twist = 0 here, always
        n.q0 = math::TangentTwistToQuaternion(Vec3{1., 0., 0.}, 0.);
        ids.push_back(model.AddNode(n));
    }

    // ---- element: Segmented Gauss-Legendre, section_refinement = 14 ----
    // CreateGaussLegendreQuadrature(section_grid, {0,1}, 15): 15 qps at the GL-15 locations,
    // weights = GetGlWeights(15) (sum 2). Sections are placed at those same locations, and
    // EACH one gets its own twist rotation.
    BeamElement beam;
    beam.node_ids = ids;
    const auto gl_x = math::GetGlLocations(kNumNodes);
    const auto gl_w = math::GetGlWeights(kNumNodes);
    for (int i = 0; i < kNumNodes; ++i) {
        const double s = (gl_x[static_cast<std::size_t>(i)] + 1.) / 2.;  // section position
        const double tw = TwistAt(s, twist_s, twist_v);                  // <-- per-section twist
        beam.sections.push_back(BeamSection{s, RotateMatrix6(M, tw), RotateMatrix6(C, tw)});
        beam.quadrature.push_back({gl_x[static_cast<std::size_t>(i)],
                                   gl_w[static_cast<std::size_t>(i)]});
    }
    model.AddBeamElement(beam);

    model.AddFixedBC(ids.front());  // PrescribedRootMotion(true) with zero motion
    const auto& layout = model.Finalize();
    const auto& sp = model.SparsityPattern();

    elements::Beams beams;
    beams.Build(model);

    State state;
    state.InitFromModel(model);
    std::vector<double> lambda(static_cast<std::size_t>(layout.n_constraint_dofs), 0.);

    // static, dt = 1, rho_inf = 1, max_iter = 15, atol 1e-11, rtol 1e-9
    auto params = StepParameters::FromRhoInf(false, 15, 1.0, 1.0, 1e-11, 1e-9);

    const auto tip = ids.back();
    state.f[tip](2) = -4000.e3;  // tip.loads[2] = -4000 kN

    const auto res = step::SolveStep(model, beams, sp, state, lambda, params);
    std::printf("static_twisted_composite_beam_bending: converged=%d iterations=%d\n",
                res.converged ? 1 : 0, res.iterations);
    std::printf("  convergence err:");
    for (double e : res.convergence_err) std::printf(" %.3e", e);
    std::printf("\n");

    if (!res.converged) {
        std::printf("FAILED to converge\n");
        return EXIT_FAILURE;
    }

    std::printf("tip displacement (identical for mass=I so any M* works):\n");
    CheckNear(state.u[tip](0), -1.14152599953942, 1e-12, "ux");
    CheckNear(state.u[tip](1), -1.71805334646388, 1e-12, "uy");
    CheckNear(state.u[tip](2), -3.59321324026952, 1e-12, "uz");

    std::printf("%s\n", failures == 0 ? "case 3: ALL OK" : "case 3: FAILURES");
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
