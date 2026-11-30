// Cross-validation: RotatingBeamTest.StepConvergence (kynema-fmb
// tests/regression_tests/regression/test_rotating_beam.cpp:265-340).
//
// 6-node beam along x, root translated to (2,0,0) and spun about z at 0.1 rad/s by a prescribed
// boundary condition that advances each step; dynamic generalized-alpha, dt = 0.01 s,
// rho_inf = 0.9, 5 Newton iterations max, 10 steps. Reference trajectory:
// xval/golden/rotating_beam_step_convergence.tsv (kynema-fmb itself, same case).
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../xval/golden.hpp"
#include "gebt/math/quaternion.hpp"
#include "gebt/step/step.hpp"
#include "rotating_beam_fixture.hpp"

#ifndef GEBT_XVAL_GOLDEN_DIR
#define GEBT_XVAL_GOLDEN_DIR "xval/golden"
#endif

namespace {

using namespace gebt;

constexpr double kOmega = 0.1;

struct Case {
    Case() {
        model.gravity = {0., 0., 0.};
        ids = test::AddRotatingBeam(model, kOmega);
        root = model.AddPrescribedBC(ids.front(), Vec3::Zero(), Quat{1., 0., 0., 0.});
        model.Finalize();
        beams.Build(model);
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
    }

    bool Step(int i) {
        const double angle = kOmega * test::kTimeStep * (i + 1);
        const Quat q = math::RotationVectorToQuaternion(Vec3{0., 0., angle});
        const Vec3 x_root = math::RotateVectorByQuaternion(q, Vec3{test::kHubSize, 0., 0.});
        model.SetPrescribedDisplacement(root, x_root - Vec3{test::kHubSize, 0., 0.}, q);
        const auto result =
            step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params);
        return result.converged;
    }

    Model model;
    std::vector<std::uint32_t> ids;
    std::uint32_t root{0};
    elements::Beams beams;
    State state;
    std::vector<double> lambda;
    StepParameters params{StepParameters::FromRhoInf(true, 5, test::kTimeStep, 0.9)};
};

}  // namespace

int main() {
    const std::string golden_path =
        std::string{GEBT_XVAL_GOLDEN_DIR} + "/rotating_beam_step_convergence.tsv";
    xval::Golden golden;
    std::string error;
    if (!xval::LoadGolden(golden_path, golden, error)) {
        std::printf("xval rotating_beam: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    if (golden.columns.size() != static_cast<std::size_t>(test::kBeamNodes * 7)) {
        std::printf("xval rotating_beam: golden has %zu columns, expected %d\n",
                    golden.columns.size(), test::kBeamNodes * 7);
        return EXIT_FAILURE;
    }

    Case beam;
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    for (int i = 0; i < static_cast<int>(golden.steps.size()); ++i) {
        if (!beam.Step(i)) {
            std::printf("xval rotating_beam: not converged at step %d\n", i + 1);
            return EXIT_FAILURE;
        }
        actual.push_back(test::PackNodes(beam.state, beam.ids, golden.values[static_cast<std::size_t>(i)]));
    }
    return xval::Report("xval rotating_beam_step_convergence", golden, xval::Compare(golden, actual));
}
