// Cross-validation: HeavyTopTest.FinalState
// (kynema-fmb tests/regression_tests/regression/test_heavy_top.cpp:8-83).
//
// Same rigid body and spherical joint as xval_heavy_top.cpp, but the regression variant: different
// initial accelerations, dt = 2e-3 s, 0.8 s (400 steps), atol 1e-5, rtol 1e-3, max 10 iterations.
// Reference trajectory: xval/golden/heavy_top_regression.tsv (kynema-fmb itself, every 10 steps).
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../xval/golden.hpp"
#include "heavy_top_case.hpp"

#ifndef GEBT_XVAL_GOLDEN_DIR
#define GEBT_XVAL_GOLDEN_DIR "xval/golden"
#endif

namespace {

using namespace gebt;

struct Case {
    Case()
        : top(Vec6{0., -21.3017325444, -30.9608307692, 661.3461692307691919, 0., 0.}, 10, 2e-3, 0.9, 1e-5, 1e-3) {}

    gebt::test::HeavyTopCase top;
};

}  // namespace

int main() {
    const std::string golden_path = std::string{GEBT_XVAL_GOLDEN_DIR} + "/heavy_top_regression.tsv";
    xval::Golden g;
    std::string error;
    if (!xval::LoadGolden(golden_path, g, error)) {
        std::printf("xval heavy_top_regression: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    if (g.columns.size() != 7) {
        std::printf("xval heavy_top_regression: golden has %zu columns, expected 7\n", g.columns.size());
        return EXIT_FAILURE;
    }

    Case run;
    std::vector<std::vector<double>> actual;
    actual.reserve(g.steps.size());
    int next_sample = 0;
    const int last_step = g.steps.back();
    for (int i = 1; i <= last_step; ++i) {
        if (!run.top.Step()) {
            std::printf("xval heavy_top_regression: not converged at step %d\n", i);
            return EXIT_FAILURE;
        }
        if (next_sample < static_cast<int>(g.steps.size()) &&
            i == g.steps[static_cast<std::size_t>(next_sample)]) {
            auto row = run.top.Pose();
            double dot = 0.;
            for (int k = 0; k < 4; ++k)
                dot += row[3 + k] * g.values[static_cast<std::size_t>(next_sample)][3 + k];
            if (dot < 0.)
                for (int k = 0; k < 4; ++k) row[3 + k] = -row[3 + k];
            actual.push_back(std::move(row));
            ++next_sample;
        }
    }
    return xval::Report("xval heavy_top_regression", g, xval::Compare(g, actual));
}
