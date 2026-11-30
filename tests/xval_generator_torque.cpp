// Cross-validation: RotatingBeamTest.GeneratorTorque_Tilt0
// (kynema-fmb tests/regression_tests/regression/test_rotating_beam.cpp:711-716, setup :190-250).
//
// Rotor train of massless nodes: fixed shaft base -> revolute joint (axis z) carrying a generator
// torque of 100 -> azimuth node -> rigid joint -> hub at (0,0,1) -> rigid joint -> beam root.
// rho_inf = 0 (maximum numerical damping), 10 steps of dt = 0.01 s.
//
// This is the case that pins the applied revolute-joint torque, which the port used to accept in
// its API and silently ignore. Reference trajectory: xval/golden/rotating_beam_generator_torque.tsv
// (kynema-fmb itself). The golden also carries the azimuth node velocity and the revolute joint
// output, so the torque's sign, magnitude and the joint-output projection are all checked.
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../xval/golden.hpp"
#include "gebt/step/step.hpp"
#include "rotating_beam_fixture.hpp"

#ifndef GEBT_XVAL_GOLDEN_DIR
#define GEBT_XVAL_GOLDEN_DIR "xval/golden"
#endif

namespace {

using namespace gebt;

constexpr int kExtraNodes = 3;  // shaft base, azimuth, hub
constexpr int kAllNodes = test::kBeamNodes + kExtraNodes;
constexpr int kColumns = kAllNodes * 7 + 6 + 3;  // state + azimuth velocity + joint output
constexpr double kTorque = 100.;

struct Case {
    Case() {
        model.gravity = {0., 0., 0.};
        ids = test::AddRotatingBeam(model);  // no initial spin: the torque drives the train

        Node shaft;
        shaft.s = 0.;
        shaft.x0 = Vec3::Zero();
        shaft_id = model.AddNode(shaft);

        Node azimuth;
        azimuth.s = 0.;
        azimuth.x0 = Vec3::Zero();
        azimuth_id = model.AddNode(azimuth);

        Node hub;
        hub.s = 0.;
        hub.x0 = Vec3{0., 0., 1.};  // (0, sin(tilt), cos(tilt)) at tilt = 0
        hub_id = model.AddNode(hub);

        model.AddFixedBC(shaft_id);
        rj_id = model.AddRevoluteJoint(shaft_id, azimuth_id, Vec3::UnitZ(), &torque);
        model.AddRigidJoint(azimuth_id, hub_id);
        model.AddRigidJoint(hub_id, ids.front());

        model.Finalize();
        beams.Build(model);
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
    }

    bool Step() {
        const auto result =
            step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params);
        return result.converged;
    }

    std::vector<std::uint32_t> Nodes() const {
        std::vector<std::uint32_t> all = ids;
        all.push_back(shaft_id);
        all.push_back(azimuth_id);
        all.push_back(hub_id);
        return all;
    }

    Model model;
    std::vector<std::uint32_t> ids;
    std::uint32_t shaft_id{0};
    std::uint32_t azimuth_id{0};
    std::uint32_t hub_id{0};
    std::uint32_t rj_id{0};
    double torque{kTorque};
    elements::Beams beams;
    State state;
    std::vector<double> lambda;
    StepParameters params{StepParameters::FromRhoInf(true, 5, test::kTimeStep, 0.)};
};

}  // namespace

int main() {
    const std::string golden_path =
        std::string{GEBT_XVAL_GOLDEN_DIR} + "/rotating_beam_generator_torque.tsv";
    xval::Golden golden;
    std::string error;
    if (!xval::LoadGolden(golden_path, golden, error)) {
        std::printf("xval generator_torque: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    if (golden.columns.size() != static_cast<std::size_t>(kColumns)) {
        std::printf("xval generator_torque: golden has %zu columns, expected %d\n",
                    golden.columns.size(), kColumns);
        return EXIT_FAILURE;
    }

    Case train;
    const auto nodes = train.Nodes();
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    for (int i = 0; i < static_cast<int>(golden.steps.size()); ++i) {
        if (!train.Step()) {
            std::printf("xval generator_torque: not converged at step %d\n", i + 1);
            return EXIT_FAILURE;
        }
        auto row = test::PackNodes(train.state, nodes, golden.values[static_cast<std::size_t>(i)]);
        for (int k = 0; k < 6; ++k) row.push_back(train.state.v[train.azimuth_id](k));
        const auto& output = train.model.GetConstraints()[train.rj_id].output;
        for (int k = 0; k < 3; ++k) row.push_back(output[static_cast<std::size_t>(k)]);
        actual.push_back(std::move(row));
    }
    return xval::Report("xval rotating_beam_generator_torque", golden, xval::Compare(golden, actual));
}
