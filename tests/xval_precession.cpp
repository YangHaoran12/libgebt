// Cross-validation: PrecessionTest.FinalRotation
// (kynema-fmb tests/regression_tests/regression/test_precession.cpp:8-48).
//
// A single free rigid body (m = 1, J = diag(1,1,0.5)), initial angular velocity (0.5,0.5,1.0),
// no gravity, no constraints, 500 steps of dt = 0.01 s with rho_inf = 1 (no numerical damping).
// This is the minimal mass-element case: the precession cone is only right if the rotated mass
// matrix Muu, the gyroscopic matrix Guu and the inertia-stiffness matrix Kuu are all right.
// Reference trajectory: xval/golden/precession.tsv (kynema-fmb itself).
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
        node.v0 = Vec6{0., 0., 0., 0.5, 0.5, 1.0};
        id = model.AddNode(node);

        MassElement body;
        body.node = id;
        body.M_star = Mat6::Zero();
        body.M_star(0, 0) = body.M_star(1, 1) = body.M_star(2, 2) = 1.;
        body.M_star(3, 3) = body.M_star(4, 4) = 1.;
        body.M_star(5, 5) = 0.5;
        model.AddMassElement(body);

        model.Finalize();
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
    }

    bool Step() {
        const auto result =
            step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params);
        return result.converged;
    }

    std::vector<double> Pack() const {
        std::vector<double> row;
        row.reserve(7);
        row.push_back(state.u[id](0));
        row.push_back(state.u[id](1));
        row.push_back(state.u[id](2));
        for (int k = 0; k < 4; ++k) row.push_back(state.r[id](k));
        return row;
    }

    Model model;
    std::uint32_t id{0};
    elements::Beams beams;  // no beams in this model; the assembler tolerates an empty set
    State state;
    std::vector<double> lambda;
    StepParameters params{StepParameters::FromRhoInf(true, 6, 0.01, 1.0)};
};

}  // namespace

int main() {
    const std::string golden_path = std::string{GEBT_XVAL_GOLDEN_DIR} + "/precession.tsv";
    xval::Golden golden;
    std::string error;
    if (!xval::LoadGolden(golden_path, golden, error)) {
        std::printf("xval precession: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    if (golden.columns.size() != 7) {
        std::printf("xval precession: golden has %zu columns, expected 7\n", golden.columns.size());
        return EXIT_FAILURE;
    }

    Case body;
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    for (int i = 0; i < static_cast<int>(golden.steps.size()); ++i) {
        if (!body.Step()) {
            std::printf("xval precession: not converged at step %d\n", i + 1);
            return EXIT_FAILURE;
        }
        auto row = body.Pack();
        // Quaternion sign: q and -q are the same rotation. Align with the reference row.
        double dot = 0.;
        for (int k = 0; k < 4; ++k) dot += row[3 + k] * golden.values[static_cast<std::size_t>(i)][3 + k];
        if (dot < 0.)
            for (int k = 0; k < 4; ++k) row[3 + k] = -row[3 + k];
        actual.push_back(std::move(row));
    }
    return xval::Report("xval precession", golden, xval::Compare(golden, actual));
}
