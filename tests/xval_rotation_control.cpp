// Cross-validation: RotatingBeamTest.RotationControlConstraint
// (kynema-fmb tests/regression_tests/regression/test_rotating_beam.cpp:499-567).
//
// Hub fixed at the origin; a RotationControl prescribes the pitch about x as t*pi/2 while the
// beam is loaded only by its own dynamics. 10 steps of dt = 0.01 s, rho_inf = 0.9.
// Reference trajectory: xval/golden/rotating_beam_rotation_control.tsv (kynema-fmb itself).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numbers>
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

constexpr int kAllNodes = test::kBeamNodes + 1;  // hub last

struct Case {
    Case() {
        model.gravity = {0., 0., 0.};
        ids = test::AddRotatingBeam(model);
        Node hub;
        hub.s = 0.;
        hub.x0 = Vec3::Zero();
        hub_id = model.AddNode(hub);
        // pitch is read through this pointer at every residual evaluation (member: the Case is
        // constructed in place and never copied).
        model.AddRotationControl(hub_id, ids.front(), Vec3::UnitX(), &pitch);
        model.AddFixedBC(hub_id);
        model.Finalize();
        beams.Build(model);
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
    }

    bool Step(int i) {
        pitch = test::kTimeStep * static_cast<double>(i + 1) * std::numbers::pi / 2.;
        const auto result =
            step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params);
        return result.converged;
    }

    std::vector<std::uint32_t> Nodes() const {
        std::vector<std::uint32_t> all = ids;
        all.push_back(hub_id);
        return all;
    }

    Model model;
    std::vector<std::uint32_t> ids;
    std::uint32_t hub_id{0};
    double pitch{0.};
    elements::Beams beams;
    State state;
    std::vector<double> lambda;
    StepParameters params{StepParameters::FromRhoInf(true, 5, test::kTimeStep, 0.9)};
};

}  // namespace

int main() {
    const std::string golden_path =
        std::string{GEBT_XVAL_GOLDEN_DIR} + "/rotating_beam_rotation_control.tsv";
    xval::Golden golden;
    std::string error;
    if (!xval::LoadGolden(golden_path, golden, error)) {
        std::printf("xval rotation_control: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    if (golden.columns.size() != static_cast<std::size_t>(kAllNodes * 7)) {
        std::printf("xval rotation_control: golden has %zu columns, expected %d\n",
                    golden.columns.size(), kAllNodes * 7);
        return EXIT_FAILURE;
    }

    Case beam;
    const auto nodes = beam.Nodes();
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    for (int i = 0; i < static_cast<int>(golden.steps.size()); ++i) {
        if (!beam.Step(i)) {
            std::printf("xval rotation_control: not converged at step %d\n", i + 1);
            return EXIT_FAILURE;
        }
        actual.push_back(test::PackNodes(beam.state, nodes, golden.values[static_cast<std::size_t>(i)]));
    }
    return xval::Report("xval rotating_beam_rotation_control", golden, xval::Compare(golden, actual));
}
