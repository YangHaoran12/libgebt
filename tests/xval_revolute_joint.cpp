// Cross-validation: RotatingBeamTest.RevoluteJointConstraint
// (kynema-fmb tests/regression_tests/regression/test_rotating_beam.cpp:631-709).
//
// Ground fixed at (0,0,-1); revolute joint with a ZERO axis between ground and hub; hub rigidly
// jointed to the beam root; initial rigid-body spin 0.1 rad/s about z; 5 steps of dt = 0.01 s,
// rho_inf = 0.9.
//
// The zero axis is deliberate: kynema falls back to the normalized initial offset X0
// (constraints/constraints.hpp:301-303), which is +z here. Before the port's fallback was added
// (C5 in docs/upstream_parity_audit.md) this model silently lost both hinge rotation rows; this
// test is the end-to-end guard. Reference trajectory:
// xval/golden/rotating_beam_revolute_joint.tsv (kynema-fmb itself).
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

constexpr int kAllNodes = test::kBeamNodes + 2;  // hub then ground
constexpr double kOmega = 0.1;

struct Case {
    Case() {
        model.gravity = {0., 0., 0.};
        ids = test::AddRotatingBeam(model, kOmega);

        Node hub;
        hub.s = 0.;
        hub.x0 = Vec3::Zero();
        hub_id = model.AddNode(hub);

        Node ground;
        ground.s = 0.;
        ground.x0 = Vec3{0., 0., -1.};
        ground_id = model.AddNode(ground);

        model.AddFixedBC(ground_id);
        // Zero axis on purpose: the port must fall back to the normalized offset (+z), as kynema
        // does. torque stays zero so the case is load-free.
        model.AddRevoluteJoint(ground_id, hub_id, Vec3::Zero(), &torque);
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
        all.push_back(hub_id);
        all.push_back(ground_id);
        return all;
    }

    Model model;
    std::vector<std::uint32_t> ids;
    std::uint32_t hub_id{0};
    std::uint32_t ground_id{0};
    double torque{0.};
    elements::Beams beams;
    State state;
    std::vector<double> lambda;
    StepParameters params{StepParameters::FromRhoInf(true, 5, test::kTimeStep, 0.9)};
};

}  // namespace

int main() {
    const std::string golden_path =
        std::string{GEBT_XVAL_GOLDEN_DIR} + "/rotating_beam_revolute_joint.tsv";
    xval::Golden golden;
    std::string error;
    if (!xval::LoadGolden(golden_path, golden, error)) {
        std::printf("xval revolute_joint: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    if (golden.columns.size() != static_cast<std::size_t>(kAllNodes * 7)) {
        std::printf("xval revolute_joint: golden has %zu columns, expected %d\n",
                    golden.columns.size(), kAllNodes * 7);
        return EXIT_FAILURE;
    }

    Case beam;
    const auto nodes = beam.Nodes();
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    for (int i = 0; i < static_cast<int>(golden.steps.size()); ++i) {
        if (!beam.Step()) {
            std::printf("xval revolute_joint: not converged at step %d\n", i + 1);
            return EXIT_FAILURE;
        }
        actual.push_back(test::PackNodes(beam.state, nodes, golden.values[static_cast<std::size_t>(i)]));
    }
    return xval::Report("xval rotating_beam_revolute_joint", golden, xval::Compare(golden, actual));
}
