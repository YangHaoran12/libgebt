// kynema verification: dynamic_composite_beam_bending
// 5-node straight beam, tip force 150, dt=0.005, rho_inf=0 (max damping), 200 steps.
// Compares uz at 20 times against BeamDyn reference (20% relative tolerance).
//
// This is kynema-fmb's own assertion, ported as-is; it says the port is in the right ballpark
// but not that it reproduces kynema-fmb. The machine-level cross-check against kynema-fmb
// itself is tests/xval_dynamic_composite.cpp.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>

#include "dynamic_composite_case.hpp"

int main() {
    const std::map<double, double> ref{
        {0.05, 7.6836577300452E-01}, {0.1, 2.0534850126406E+00},  {0.15, 2.2052968852838E+00},
        {0.2, 1.1064712884566E+00},  {0.25, 1.5758876087082E-01}, {0.3, 5.5309538849698E-01},
        {0.35, 1.8159069869944E+00}, {0.4, 2.2654942795857E+00},  {0.45, 1.3113534620467E+00},
        {0.5, 2.7880849115281E-01},  {0.55, 4.4070037636959E-01}, {0.6, 1.5982497943061E+00},
        {0.65, 2.2970328612154E+00}, {0.7, 1.5343329056122E+00},  {0.75, 3.4515990609276E-01},
        {0.8, 2.7817188933310E-01},  {0.85, 1.3946588334800E+00}, {0.9, 2.2886913889084E+00},
        {0.95, 1.8093410364286E+00}, {1., 5.4135602327642E-01}};

    // Map step numbers to reference times, as kynema's test does, so the lookup never depends
    // on floating-point equality of k*dt.
    std::map<int, double> step_to_time;
    for (const auto& [time, _] : ref)
        step_to_time[static_cast<int>(std::lround(time / gebt::test::DynamicCompositeCase::kTimeStep))] =
            time;

    gebt::test::DynamicCompositeCase beam;
    int nonconv = 0;
    int worst_cnt = 0;
    double worst_rel = 0.;
    double worst_t = 0.;
    for (int k = 1; k <= gebt::test::DynamicCompositeCase::kNumSteps; ++k) {
        const auto r = beam.RunStep();
        if (!r.converged) ++nonconv;
        const auto it = step_to_time.find(k);
        if (it == step_to_time.end()) continue;
        const double got = beam.TipDisplacement(2);
        const double want = ref.at(it->second);
        const double rel = std::abs(got - want) / std::max(1e-6, std::abs(want));
        if (rel > worst_rel) { worst_rel = rel; worst_t = it->second; }
        if (rel > 0.20) ++worst_cnt;
        if (it->second <= 0.05 || it->second >= 0.95 || std::abs(it->second - 0.5) < 1e-9)
            std::printf("  t=%.2f  uz=%.6f  ref=%.6f  rel=%.1f%%\n", it->second, got, want,
                        100 * rel);
    }
    std::printf(
        "dynamic composite: nonconverged steps=%d/%d, worst rel=%.1f%% at t=%.2f, "
        "outside-tol count=%d\n",
        nonconv, gebt::test::DynamicCompositeCase::kNumSteps, 100 * worst_rel, worst_t, worst_cnt);
    std::printf("%s", worst_cnt == 0 ? "dynamic: ALL OK (within 20% of BeamDyn)\n"
                                     : "dynamic: FAILED\n");
    return worst_cnt == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
