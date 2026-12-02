// Cross-validation: run the dynamic_composite case through libgebt and compare every step of
// the trajectory with kynema-fmb's own result on the same case.
//
// The reference trajectory is xval/golden/dynamic_composite.tsv, produced by
// xval/kynema/gen_dynamic_composite.cpp driving kynema-fmb through its public library
// interface. See xval/README.md for provenance and how to regenerate.
//
// What this adds over the retired core tests/dynamic_composite.cpp: that test compared against
// BeamDyn values at 20 times with a 20% tolerance, which passed even if the port was systematically
// off by a few percent. This one pins agreement with kynema-fmb to ~1e-8 absolute over the whole 200-step
// trajectory (measured worst case 5.3e-10; see xval/README.md).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../xval/golden.hpp"
#include "dynamic_composite_case.hpp"

#ifndef GEBT_XVAL_GOLDEN_DIR
#define GEBT_XVAL_GOLDEN_DIR "xval/golden"
#endif

int main() {
    const std::string golden_path = std::string{GEBT_XVAL_GOLDEN_DIR} + "/dynamic_composite.tsv";
    gebt::xval::Golden golden;
    std::string error;
    if (!gebt::xval::LoadGolden(golden_path, golden, error)) {
        std::printf("xval dynamic_composite: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    if (golden.columns !=
        std::vector<std::string>{"ux", "uy", "uz", "qw", "qx", "qy", "qz"}) {
        std::printf("xval dynamic_composite: unexpected golden columns in %s\n",
                    golden_path.c_str());
        return EXIT_FAILURE;
    }

    gebt::test::DynamicCompositeCase beam;
    const int num_steps = static_cast<int>(golden.steps.size());
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    for (int k = 1; k <= num_steps; ++k) {
        const auto r = beam.RunStep();
        if (!r.converged) {
            std::printf("xval dynamic_composite: not converged at step %d\n", k);
            return EXIT_FAILURE;
        }
        std::vector<double> row{beam.TipDisplacement(0), beam.TipDisplacement(1),
                                beam.TipDisplacement(2)};
        // A quaternion and its negation are the same rotation; normalise the sign against the
        // reference so a 2*pi wrap cannot be reported as an error.
        const gebt::Quat q = beam.TipRotation();
        double dot = 0.;
        for (int i = 0; i < 4; ++i) dot += q(i) * golden.values[static_cast<std::size_t>(k - 1)][3 + i];
        const double sign = dot < 0. ? -1. : 1.;
        for (int i = 0; i < 4; ++i) row.push_back(sign * q(i));
        actual.push_back(std::move(row));
    }

    return gebt::xval::Report("xval dynamic_composite", golden,
                              gebt::xval::Compare(golden, actual));
}
