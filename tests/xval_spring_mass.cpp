// Cross-validation: SpringMassSystemTest (kynema-fmb
// tests/regression_tests/regression/test_spring_mass_system.cpp:24-94).
//
// One fixed node at the origin, one mass (m = 1, J = I) at (2,0,0), joined by a linear spring
// (k = 10, zero undeformed length). The mass oscillates with period T = 2*pi*sqrt(m/k); the run
// covers exactly one period in 1000 steps of dt = T/1000 with rho_inf = 0. Sampled every 10 steps.
//
// Deviations from the upstream setup, both harmless here: libgebt nodes have 6 dofs (kynema uses a
// position-only spring node), and the spring's rotational dofs carry inertia from the mass element
// but no spring stiffness, exactly as in kynema where they do not exist.
// Reference trajectory: xval/golden/spring_mass.tsv (kynema-fmb itself).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numbers>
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
        Node fixed;
        fixed.x0 = Vec3::Zero();
        fixed_id = model.AddNode(fixed);
        Node mass;
        mass.x0 = Vec3{2., 0., 0.};
        mass_id = model.AddNode(mass);

        MassElement body;
        body.node = mass_id;
        body.M_star = Mat6::Zero();
        for (int k = 0; k < 6; ++k) body.M_star(k, k) = 1.;
        model.AddMassElement(body);

        model.AddFixedBC(fixed_id);
        model.AddSpringElement(fixed_id, mass_id, 10., 0.);

        model.Finalize();
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
        // Same time step the upstream test derives: one full period in 1000 steps.
        const double period = 2. * std::numbers::pi * std::sqrt(1. / 10.);
        params = StepParameters::FromRhoInf(true, 6, period / 1000., 0.);
    }

    bool Step() {
        const auto result =
            step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params);
        return result.converged;
    }

    std::vector<double> Pack() const {
        std::vector<double> row;
        row.reserve(14);
        for (const auto id : {fixed_id, mass_id}) {
            for (int k = 0; k < 3; ++k) row.push_back(state.u[id](k));
            for (int k = 0; k < 4; ++k) row.push_back(state.r[id](k));
        }
        return row;
    }

    Model model;
    std::uint32_t fixed_id{0};
    std::uint32_t mass_id{0};
    elements::Beams beams;  // no beams: the assembler tolerates an empty beam set
    State state;
    std::vector<double> lambda;
    StepParameters params{StepParameters::FromRhoInf(true, 6, 0.001, 0.)};
};

}  // namespace

int main() {
    const std::string golden_path = std::string{GEBT_XVAL_GOLDEN_DIR} + "/spring_mass.tsv";
    xval::Golden golden;
    std::string error;
    if (!xval::LoadGolden(golden_path, golden, error)) {
        std::printf("xval spring_mass: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    if (golden.columns.size() != 14) {
        std::printf("xval spring_mass: golden has %zu columns, expected 14\n", golden.columns.size());
        return EXIT_FAILURE;
    }

    Case system;
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    int next_sample = 0;
    const int last_step = golden.steps.back();
    for (int i = 1; i <= last_step; ++i) {
        if (!system.Step()) {
            std::printf("xval spring_mass: not converged at step %d\n", i);
            return EXIT_FAILURE;
        }
        if (next_sample < static_cast<int>(golden.steps.size()) &&
            i == golden.steps[static_cast<std::size_t>(next_sample)]) {
            auto row = system.Pack();
            for (int node = 0; node < 2; ++node) {
                double dot = 0.;
                for (int k = 0; k < 4; ++k)
                    dot += row[7 * node + 3 + k] *
                           golden.values[static_cast<std::size_t>(next_sample)][7 * node + 3 + k];
                if (dot < 0.)
                    for (int k = 0; k < 4; ++k) row[7 * node + 3 + k] = -row[7 * node + 3 + k];
            }
            actual.push_back(std::move(row));
            ++next_sample;
        }
    }
    return xval::Report("xval spring_mass", golden, xval::Compare(golden, actual));
}
