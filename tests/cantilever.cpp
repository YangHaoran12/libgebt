// Acceptance test: reproduces kynema-fmb's cantilever regression case exactly.
// Source: kynema-fmb tests/regression_tests/regression/test_cantilever_beam.cpp
// Golden values are that test's, compared at its own default tolerance (1e-6).
//
// This is the gate for the whole port: if this passes, the element math, assembly,
// generalized-alpha integrator and constraint rows all agree with kynema-fmb.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "gebt/elements/beams.hpp"
#include "gebt/model/model.hpp"
#include "gebt/step/step.hpp"

namespace {

// kynema-fmb test_cantilever_beam.cpp:36-50
const double kMass[6][6] = {
    {8.538e-2, 0., 0., 0., 0., 0.},       {0., 8.538e-2, 0., 0., 0., 0.},
    {0., 0., 8.538e-2, 0., 0., 0.},       {0., 0., 0., 1.4433e-2, 0., 0.},
    {0., 0., 0., 0., 0.40972e-2, 0.},     {0., 0., 0., 0., 0., 1.0336e-2},
};
const double kStiff[6][6] = {
    {1368.17e3, 0., 0., 0., 0., 0.},      {0., 88.56e3, 0., 0., 0., 0.},
    {0., 0., 38.78e3, 0., 0., 0.},        {0., 0., 0., 16.9600e3, 17.6100e3, -0.3510e3},
    {0., 0., 0., 17.6100e3, 59.1200e3, -0.3700e3},
    {0., 0., 0., -0.3510e3, -0.3700e3, 141.470e3},
};

// 5 GLL nodes on [0,1]; quadrature is the 7-point Gauss-Legendre rule on [-1,1].
const double kNodeS[5] = {0., 0.17267316464601146, 0.5, 0.8273268353539885, 1.};
const double kQuad[7][2] = {
    {-0.9491079123427585, 0.1294849661688697}, {-0.7415311855993943, 0.27970539148927664},
    {-0.40584515137739696, 0.3818300505051189}, {6.123233995736766e-17, 0.4179591836734694},
    {0.4058451513773971, 0.3818300505051189},  {0.7415311855993945, 0.27970539148927664},
    {0.9491079123427585, 0.1294849661688697},
};

// kynema-fmb test_cantilever_beam.cpp:116,127,139 (first 3 components of node 4)
const double kExpected[3][3] = {
    {-8.15173937E-08, -1.86549248E-07, 6.97278045E-04},
    {-1.00926258E-06, -7.91711079E-07, 2.65017558E-03},
    {-5.05830945E-06, -2.29457246E-06, 6.30508154E-03},
};

int failures = 0;
void CheckClose(double got, double want, double tol, const char* what) {
    if (std::abs(got - want) > tol * std::max(1.0, std::abs(want))) {
        std::printf("FAIL %s: got %.10e want %.10e\n", what, got, want);
        ++failures;
    }
}

}  // namespace

int main() {
    using namespace gebt;

    Mat6 M, C;
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            M(i, j) = kMass[i][j];
            C(i, j) = kStiff[i][j];
        }
    }

    Model model;
    model.gravity = {0., 0., 0.};

    std::vector<std::uint32_t> ids;
    for (double s : kNodeS) {
        Node n;
        n.s = s;
        n.x0 = Vec3{10. * s, 0., 0.};   // straight along x, 10 m long
        ids.push_back(model.AddNode(n));
    }

    BeamElement beam;
    beam.node_ids = ids;
    beam.sections.push_back(BeamSection{0., M, C});
    beam.sections.push_back(BeamSection{1., M, C});
    for (auto& q : kQuad) beam.quadrature.push_back({q[0], q[1]});
    model.AddBeamElement(beam);

    model.AddFixedBC(ids.front());

    const auto& layout = model.Finalize();
    const auto& sp = model.SparsityPattern();
    elements::Beams beams;
    beams.Build(model);

    State state;
    state.InitFromModel(model);   // copies x0/q0/v0 from the model (kynema CopyNodesToState)
    std::vector<double> lambda(layout.n_constraint_dofs, 0.);

    auto params = StepParameters::FromRhoInf(true, 5, 0.005, 0.0);

    const auto tip = ids.back();
    for (int step = 0; step < 3; ++step) {
        // kynema-fmb applies 100*sin(10*t) in z at the tip node.
        state.f[tip](2) = 100. * std::sin(10.0 * 0.005 * (step + 1));
        auto res = step::SolveStep(model, beams, sp, state, lambda, params);
        if (!res.converged) {
            std::printf("FAIL: step %d did not converge (%d iters)\n", step, res.iterations);
            ++failures;
            break;
        }
        CheckClose(state.u[tip](0), kExpected[step][0], 1e-6, "tip ux");
        CheckClose(state.u[tip](1), kExpected[step][1], 1e-6, "tip uy");
        CheckClose(state.u[tip](2), kExpected[step][2], 1e-6, "tip uz");
    }

    if (failures == 0) std::printf("cantilever: ALL OK\n");
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
