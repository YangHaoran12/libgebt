// Cross-validation: MassesTest.ExternalForce
// (kynema-fmb tests/regression_tests/regression/test_masses.cpp:77-142).
//
// Single free mass (m = 1, J = diag(1,1,1)), no gravity, no constraints, constant nodal force
// fx = 5 and torque wy = 3 applied through State::f; 1000 steps of dt = 0.001 s, rho_inf = 0.
// Checks the external-load path into a mass element (v = F t / m at the end).
// Reference trajectory: xval/golden/mass_external_force.tsv (kynema-fmb itself).
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../xval/golden.hpp"

#include "gebt/model/model.hpp"
#include "gebt/state/state.hpp"
#include "gebt/step/step.hpp"

#ifndef GEBT_XVAL_GOLDEN_DIR
#define GEBT_XVAL_GOLDEN_DIR "xval/golden"
#endif

namespace {

using namespace gebt;

struct Case {
    Case() {
        model.gravity = {0., 0., 0.};
        Node node;
        id = model.AddNode(node);

        MassElement body;
        body.node = id;
        body.M_star = Mat6::Zero();
        for (int k = 0; k < 6; ++k) body.M_star(k, k) = 1.;  // m = 1, J = diag(1,1,1)
        model.AddMassElement(body);

        model.Finalize();
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
        state.f[id](0) = 5.;
        state.f[id](4) = 3.;
    }

    bool Step() {
        const auto result =
            step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params);
        return result.converged;
    }

    std::vector<double> Velocity() const {
        std::vector<double> row;
        row.reserve(6);
        for (int k = 0; k < 6; ++k) row.push_back(state.v[id](k));
        return row;
    }

    Model model;
    std::uint32_t id{0};
    elements::Beams beams;  // no beams: the assembler tolerates an empty beam set
    State state;
    std::vector<double> lambda;
    StepParameters params{StepParameters::FromRhoInf(true, 5, 0.001, 0.)};
};

}  // namespace

int main() {
    const std::string golden_path =
        std::string{GEBT_XVAL_GOLDEN_DIR} + "/mass_external_force.tsv";
    xval::Golden golden;
    std::string error;
    if (!xval::LoadGolden(golden_path, golden, error)) {
        std::printf("xval mass_force: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    if (golden.columns.size() != 6) {
        std::printf("xval mass_force: golden has %zu columns, expected 6\n", golden.columns.size());
        return EXIT_FAILURE;
    }

    Case body;
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    for (int i = 0; i < static_cast<int>(golden.steps.size()); ++i) {
        if (!body.Step()) {
            std::printf("xval mass_force: not converged at step %d\n", i + 1);
            return EXIT_FAILURE;
        }
        actual.push_back(body.Velocity());
    }
    return xval::Report("xval mass_external_force", golden, xval::Compare(golden, actual));
}
