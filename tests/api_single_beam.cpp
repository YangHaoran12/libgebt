// Acceptance test 1: reproduce the dynamic_composite cross-validation case through the PUBLIC
// API (gebt/api/gebt.hpp) and compare the whole 200-step tip trajectory with
// xval/golden/dynamic_composite.tsv.
//
// The case is kynema-fmb's own verification case (tests/regression_tests/regression/verification/
// dynamic_composite_beam_bending.cpp:13-93) exactly as xval/kynema/gen_dynamic_composite.cpp
// drives it: clamped straight composite beam, 5 nodes, 5-point Gauss-Legendre over the whole beam,
// uniform section, transverse tip force 150, dt = 0.005, rho_inf = 0, max 15 Newton iterations,
// atol 1e-7, rtol 1e-5, 200 steps (1 s).
//
// tests/xval_dynamic_composite.cpp runs the same comparison through the LOW-LEVEL API. This test
// is the proof that the facade is not a different discretisation: the geometry fit, the
// WholeBeam/GaussLegendre quadrature, the root constraint and the generalized-alpha step have to
// come out the same, or the comparison fails. The acceptance criterion is the mixed one recorded in
// the golden header: |api - kynema| <= atol + rtol * |kynema| (atol = 1e-8, rtol = 1e-6).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../xval/golden.hpp"
#include "gebt/api/gebt.hpp"

#ifndef GEBT_XVAL_GOLDEN_DIR
#define GEBT_XVAL_GOLDEN_DIR "xval/golden"
#endif

namespace {

using gebt::api::Matrix6;

constexpr int kNodes = 5;
constexpr double kLength = 10.;
constexpr double kTimeStep = 0.005;
constexpr double kTipForce = 150.;

// Sectional data shared with the golden generator (moment of inertia / stiffness in the
// [axial, shear1, shear2, bend1, bend2, torsion] ordering).
Matrix6 MassMatrix() {
    Matrix6 m{};
    m[0][0] = m[1][1] = m[2][2] = 8.538e-2;
    m[3][3] = 1.4433e-2;
    m[4][4] = 0.4097e-2;
    m[5][5] = 1.0336e-2;
    return m;
}

Matrix6 StiffnessMatrix() {
    Matrix6 c{};
    c[0][0] = 1368.17e3;
    c[1][1] = 88.56e3;
    c[2][2] = 38.78e3;
    c[3][3] = 16.9600e3;
    c[3][4] = 17.6100e3;
    c[3][5] = -0.3510e3;
    c[4][3] = 17.6100e3;
    c[4][4] = 59.1200e3;
    c[4][5] = -0.3700e3;
    c[5][3] = -0.3510e3;
    c[5][4] = -0.3700e3;
    c[5][5] = 141.470e3;
    return c;
}

int Fail(const char* message) {
    std::printf("api single beam: FAILED -- %s\n", message);
    return EXIT_FAILURE;
}

// The reference-line fit is the piece of the facade a straight beam cannot test: a straight axis
// only ever produces q0 = identity. This checks the fit on a CUBIC reference line, which a
// four-keypoint least-squares fit reproduces exactly, in both branches of the fitting code
// (keypoints projected onto the element basis, and keypoints fitted directly when there are at
// least as many of them as nodes):
//   * every node position must be the cubic at that node's parametric location;
//   * q0 must rotate material axis 1 onto the analytic tangent -- i.e. the reference orientation
//     comes from the fitted tangent, and the material 1-axis is the beam tangent.
bool CheckReferenceLineFit() {
    const auto curve = [](double s) {
        return gebt::api::Vector3{10. * s, 3. * s * s, 1.5 * s * s * s};
    };
    const auto tangent = [](double s) {
        return gebt::api::Vector3{10., 6. * s, 4.5 * s * s};
    };

    bool ok = true;
    std::printf("api single beam: reference-line fit on a cubic axis\n");
    for (const std::size_t order : {std::size_t{8}, std::size_t{3}}) {
        gebt::api::InterfaceBuilder builder;
        builder.Solution().EnableStaticSolve().SetTolerances(1e-11, 1e-9);
        auto& beam = builder.Beam(0);
        beam.SetElementOrder(order);
        for (int k = 0; k < 4; ++k) {
            const double s = static_cast<double>(k) / 3.;
            beam.AddRefAxisPoint(s, curve(s));
        }
        beam.AddSection(0., MassMatrix(), StiffnessMatrix())
            .AddSection(1., MassMatrix(), StiffnessMatrix());
        const auto built = builder.Build();

        const auto body = built.GetBody(0);
        if (body.node_ids.size() != order + 1) {
            std::printf("  FAILED: order %zu produced %zu nodes\n", order, body.node_ids.size());
            ok = false;
            continue;
        }
        double worst_position = 0.;
        double worst_tangent = 0.;
        for (std::size_t node = 0; node < body.node_ids.size(); ++node) {
            const double s = 0.5 * (body.node_xi[node] + 1.);
            const auto data = built.GetNode(body.node_ids[node]);
            const auto expected = curve(s);
            for (std::size_t c = 0; c < 3; ++c) {
                worst_position =
                    std::max(worst_position, std::abs(data.position[c] - expected[c]));
            }
            // Before the first step r = identity, so q_total = q0. The first column of R(q0) is
            // the material 1-axis expressed in the global frame, and it must be the tangent.
            const double w = data.position[3];
            const double x = data.position[4];
            const double y = data.position[5];
            const double z = data.position[6];
            const gebt::api::Vector3 axis1{w * w + x * x - y * y - z * z, 2. * (x * y + w * z),
                                          2. * (x * z - w * y)};
            const auto t = tangent(s);
            const double norm = std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
            for (std::size_t c = 0; c < 3; ++c) {
                worst_tangent = std::max(worst_tangent, std::abs(axis1[c] - t[c] / norm));
            }
        }
        const bool pass = worst_position < 1e-12 && worst_tangent < 1e-9;
        std::printf(
            "  %zu-node element: max |position - cubic| = %.2e, max |q0 e1 - tangent| = %.2e  %s\n",
            order + 1, worst_position, worst_tangent, pass ? "PASS" : "FAIL");
        ok &= pass;
    }
    return ok;
}

}  // namespace

int main() {
    const bool fit_ok = CheckReferenceLineFit();

    const std::string golden_path = std::string{GEBT_XVAL_GOLDEN_DIR} + "/dynamic_composite.tsv";
    gebt::xval::Golden golden;
    std::string error;
    if (!gebt::xval::LoadGolden(golden_path, golden, error)) {
        return Fail(error.c_str());
    }
    if (golden.columns !=
        std::vector<std::string>{"ux", "uy", "uz", "qw", "qx", "qy", "qz"}) {
        return Fail("unexpected golden columns");
    }

    // ---- the model, through the facade only ------------------------------------------------
    gebt::api::InterfaceBuilder builder;
    builder.Solution()
        .EnableDynamicSolve()
        .SetTimeStep(kTimeStep)
        .SetDampingFactor(0.)
        .SetMaximumNonlinearIterations(15)
        .SetAbsoluteErrorTolerance(1e-7)
        .SetRelativeErrorTolerance(1e-5);

    builder.Beam()
        .SetElementOrder(kNodes - 1)
        .SetSectionRefinement(kNodes - 1)
        .SetQuadratureRule(gebt::api::QuadratureRule::GaussLegendre)
        .SetQuadratureStyle(gebt::api::QuadratureStyle::WholeBeam)
        .PrescribeRootMotion()
        .AddRefAxisTwist(0., 0.)
        .AddRefAxisTwist(1., 0.)
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {kLength, 0., 0.})
        .AddSection(0., MassMatrix(), StiffnessMatrix())
        .AddSection(1., MassMatrix(), StiffnessMatrix());

    auto beam = builder.Build();

    // ---- the fitted model is the one the golden was generated from -------------------------
    if (beam.NumBodies() != 1 || beam.NumNodes() != kNodes) {
        return Fail("unexpected body/node count (expected one 5-node beam)");
    }
    if (beam.RootNode() != 0 || beam.TipNode() != kNodes - 1) {
        return Fail("root/tip node numbering is not 0..4");
    }
    if (beam.GetBody(0).node_ids != std::vector<std::size_t>{0, 1, 2, 3, 4}) {
        return Fail("body 0 does not own nodes 0..4");
    }
    if (beam.GetBody(0).prescribed_root_constraint_id == gebt::api::kInvalidId) {
        return Fail("PrescribeRootMotion() did not create a root constraint");
    }
    if (beam.NumConstraints() != 1 || beam.NumConstraintDofs() != 6) {
        return Fail("a clamped root must be one 6-row constraint");
    }
    if (beam.NodeAt(0.) != beam.RootNode() || beam.NodeAt(1.) != beam.TipNode()) {
        return Fail("NodeAt does not map s = 0/1 to the root/tip node");
    }
    // The two keypoints are fitted onto the five GLL nodes of the element: the beam must run from
    // x = 0 to x = 10 with an identity reference orientation at every node.
    for (std::size_t node = 0; node < kNodes; ++node) {
        const auto data = beam.GetNode(node);
        const double expected_x = kLength * (0.5 * (beam.GetBody(0).node_xi[node] + 1.));
        if (std::abs(data.position[0] - expected_x) > 1e-12 ||
            std::abs(data.position[1]) > 1e-12 || std::abs(data.position[2]) > 1e-12) {
            return Fail("fitted node position is not the straight reference line");
        }
        if (std::abs(data.position[3] - 1.) > 1e-14 || std::abs(data.position[4]) > 1e-14 ||
            std::abs(data.position[5]) > 1e-14 || std::abs(data.position[6]) > 1e-14) {
            return Fail("fitted reference orientation is not identity for a straight beam");
        }
    }

    // ---- the tip load, and only the tip load -----------------------------------------------
    const gebt::api::Vector6 tip_load{0., 0., kTipForce, 0., 0., 0.};
    beam.SetTipLoad(tip_load);
    {
        const auto tip = beam.GetNode(beam.TipNode());
        if (tip.loads[2] != kTipForce) return Fail("SetTipLoad did not reach the tip node");
        for (std::size_t node = 0; node + 1 < kNodes; ++node) {
            const auto data = beam.GetNode(node);
            for (std::size_t c = 0; c < 6; ++c) {
                if (data.loads[c] != 0.) return Fail("SetTipLoad leaked onto a non-tip node");
            }
        }
        // AddNodeLoad accumulates, SetNodeLoad replaces.
        beam.AddNodeLoad(beam.TipNode(), gebt::api::Vector6{1., 0., 0., 0., 0., 0.});
        if (beam.GetNode(beam.TipNode()).loads[0] != 1.) return Fail("AddNodeLoad does not add");
        beam.SetNodeLoad(beam.TipNode(), tip_load);
        if (beam.GetNode(beam.TipNode()).loads[0] != 0.) return Fail("SetNodeLoad does not replace");
        // ... and ClearLoads zeroes the row again, so re-apply the tip load.
        beam.ClearLoads();
        if (beam.GetNode(beam.TipNode()).loads[2] != 0.) return Fail("ClearLoads left a load");
        beam.SetTipLoad(tip_load);
    }

    // ---- 200 steps, compare every column of every row --------------------------------------
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    for (int step = 1; step <= static_cast<int>(golden.steps.size()); ++step) {
        if (!beam.Step()) {
            std::printf("api single beam: not converged at step %d\n", step);
            return EXIT_FAILURE;
        }
        const auto diagnostics = beam.LastStep();
        if (!diagnostics.converged || diagnostics.solve_attempts != 1 ||
            diagnostics.iterations == 0 || diagnostics.convergence_err.empty()) {
            return Fail("StepDiagnostics does not describe the dynamic step");
        }
        const auto tip = beam.GetNode(beam.TipNode());
        std::vector<double> row(7);
        for (std::size_t c = 0; c < 3; ++c) row[c] = tip.displacement[c];
        // A quaternion and its negation are the same rotation; normalise the sign against the
        // reference so a 2*pi wrap cannot be reported as an error.
        double dot = 0.;
        for (std::size_t i = 0; i < 4; ++i) {
            dot += tip.displacement[3 + i] *
                   golden.values[static_cast<std::size_t>(step - 1)][3 + i];
        }
        const double sign = dot < 0. ? -1. : 1.;
        for (std::size_t i = 0; i < 4; ++i) row[3 + i] = sign * tip.displacement[3 + i];
        actual.push_back(std::move(row));
    }

    // ---- facade bookkeeping -----------------------------------------------------------------
    if (beam.TimeStepIndex() != golden.steps.size()) {
        return Fail("TimeStepIndex does not match the number of steps taken");
    }
    if (beam.TimeStepSize() != kTimeStep) return Fail("TimeStepSize is not the configured step");
    if (std::abs(beam.Time() - static_cast<double>(golden.steps.size()) * kTimeStep) > 1e-12) {
        return Fail("Time() is not time_step_index * dt");
    }

    const int golden_status =
        gebt::xval::Report("api single_beam (dynamic_composite through the public api)", golden,
                           gebt::xval::Compare(golden, actual));
    return (golden_status == EXIT_SUCCESS && fit_ok) ? EXIT_SUCCESS : EXIT_FAILURE;
}
