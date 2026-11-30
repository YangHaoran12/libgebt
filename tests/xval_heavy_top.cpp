// Cross-validation: VerificationTest.Dynamic_HeavyTopSpinningUnderGravity
// (kynema-fmb tests/regression_tests/regression/verification/dynamic_heavy_top.cpp:9-121).
//
// Heavy top: rigid body (m = 15, J = diag(0.234375, 0.46875, 0.234375)) spinning under gravity,
// held at the origin by a 3-row spherical joint. 2 s with dt = 2e-4 s, rho_inf = 0.9,
// atol 1e-7, rtol 1e-6, max 15 iterations. Exercises the spherical constraint and a mass element
// under gravity with non-zero initial accelerations; the reference trajectory is kynema-fmb's own
// result (xval/golden/heavy_top.tsv, sampled every 100 steps).
//
// Deviation: kynema's ground node is position-only, libgebt's is 6-dof with AddFixedBC; the
// spherical joint reads positions only, so the two models are physically identical.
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
        : top(Vec6{0., 0., -0.654, -692.307, 0., 0.}, 15, 2e-4, 0.9, 1e-7, 1e-6) {}

    gebt::test::HeavyTopCase top;
};

}  // namespace

int main() {
    const std::string golden_path = std::string{GEBT_XVAL_GOLDEN_DIR} + "/heavy_top.tsv";
    xval::Golden g;
    std::string error;
    if (!xval::LoadGolden(golden_path, g, error)) {
        std::printf("xval heavy_top: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    if (g.columns.size() != 7) {
        std::printf("xval heavy_top: golden has %zu columns, expected 7\n", g.columns.size());
        return EXIT_FAILURE;
    }

    Case run;
    std::vector<std::vector<double>> actual;
    actual.reserve(g.steps.size());
    int next_sample = 0;
    const int last_step = g.steps.back();
    for (int i = 1; i <= last_step; ++i) {
        if (!run.top.Step()) {
            std::printf("xval heavy_top: not converged at step %d\n", i);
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
    return xval::Report("xval heavy_top", g, xval::Compare(g, actual));
}
