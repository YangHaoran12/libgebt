// Cross-validation: RotatingBeamTest.CompoundRotationControlConstraint
// (kynema-fmb tests/regression_tests/regression/test_rotating_beam.cpp:569-629).
//
// Hub prescribed to rotate about z (azimuth) while a RotationControl prescribes the pitch about x,
// so the commanded rotation and the base rotation do not commute -- exactly the situation in which
// the port's old RotationControl composition order (R_t R_b^-1 R_c^-1 instead of kynema's
// R_t R_c^-1 R_b^-1) produced a different physical configuration. Reference trajectory from
// kynema-fmb itself: xval/golden/rotating_beam_compound_rotation.tsv.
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
        // pitch is read through this pointer on every residual evaluation; it must outlive the
        // model (member here, Case constructed in place and never copied).
        model.AddRotationControl(hub_id, ids.front(), Vec3::UnitX(), &pitch);
        hub_bc = model.AddPrescribedBC(hub_id, Vec3::Zero(), Quat{1., 0., 0., 0.});
        model.Finalize();
        beams.Build(model);
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
    }

    bool Step(int i) {
        const double t = test::kTimeStep * static_cast<double>(i + 1);
        pitch = t * std::numbers::pi / 2.;
        const double azimuth = 0.5 * t * std::numbers::pi / 2.;
        const Quat q = math::RotationVectorToQuaternion(Vec3{0., 0., azimuth});
        model.SetPrescribedDisplacement(hub_bc, Vec3::Zero(), q);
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
    std::uint32_t hub_bc{0};
    double pitch{0.};
    elements::Beams beams;
    State state;
    std::vector<double> lambda;
    StepParameters params{StepParameters::FromRhoInf(true, 5, test::kTimeStep, 0.9)};
};

}  // namespace

int main() {
    const std::string golden_path =
        std::string{GEBT_XVAL_GOLDEN_DIR} + "/rotating_beam_compound_rotation.tsv";
    xval::Golden golden;
    std::string error;
    if (!xval::LoadGolden(golden_path, golden, error)) {
        std::printf("xval compound_rotation: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    if (golden.columns.size() != static_cast<std::size_t>(kAllNodes * 7)) {
        std::printf("xval compound_rotation: golden has %zu columns, expected %d\n",
                    golden.columns.size(), kAllNodes * 7);
        return EXIT_FAILURE;
    }

    Case beam;
    const auto nodes = beam.Nodes();
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    for (int i = 0; i < static_cast<int>(golden.steps.size()); ++i) {
        if (!beam.Step(i)) {
            std::printf("xval compound_rotation: not converged at step %d\n", i + 1);
            return EXIT_FAILURE;
        }
        actual.push_back(test::PackNodes(beam.state, nodes, golden.values[static_cast<std::size_t>(i)]));
    }
    return xval::Report("xval rotating_beam_compound_rotation", golden,
                        xval::Compare(golden, actual));
}
