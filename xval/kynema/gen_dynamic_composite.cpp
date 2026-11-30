// Golden generator for the dynamic_composite case.
//
// Drives kynema-fmb through its PUBLIC library interface (BladeInterfaceBuilder), exactly the
// path kynema-fmb's own verification test uses:
//   tests/regression_tests/regression/verification/dynamic_composite_beam_bending.cpp:13-93
// The only difference from that test is the output: the full 200-step tip trajectory instead of
// 20 sampled times. Never through internal headers, so the reference is the API a user gets.
//
// Build + run through xval/kynema/regenerate.sh dynamic_composite (do not run this file directly
// unless KYNEMA_FMB_PREFIX is set up; see xval/README.md).
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

#include <Kokkos_Core.hpp>

#include "interfaces/blade/blade_interface.hpp"
#include "interfaces/blade/blade_interface_builder.hpp"
#include "interfaces/components/beam_builder.hpp"

int main() {
    Kokkos::initialize();
    {
        auto builder = kynema_fmb::interfaces::BladeInterfaceBuilder{};
        const double time_step{0.005};
        const double simulation_time{1.};
        builder.Solution()
            .EnableDynamicSolve()
            .SetTimeStep(time_step)
            .SetDampingFactor(0.)
            .SetMaximumNonlinearIterations(15)
            .SetAbsoluteErrorTolerance(1e-7)
            .SetRelativeErrorTolerance(1e-5);

        const int num_nodes{5};
        builder.Blade()
            .SetElementOrder(num_nodes - 1)
            .SetSectionRefinement(num_nodes - 1)
            .SetQuadratureRule(
                kynema_fmb::interfaces::components::BeamInput::QuadratureRule::GaussLegendre)
            .SetQuadratureStyle(
                kynema_fmb::interfaces::components::BeamInput::QuadratureStyle::WholeBeam)
            .PrescribedRootMotion(true);
        builder.Blade().AddRefAxisTwist(0., 0.).AddRefAxisTwist(1., 0.);
        for (const double s : {0., 1.}) {
            builder.Blade().AddRefAxisPoint(
                s, {s * 10., 0., 0.},
                kynema_fmb::interfaces::components::ReferenceAxisOrientation::X);
        }
        constexpr auto mass_matrix = std::array{
            std::array{8.538e-2, 0., 0., 0., 0., 0.},
            std::array{0., 8.538e-2, 0., 0., 0., 0.},
            std::array{0., 0., 8.538e-2, 0., 0., 0.},
            std::array{0., 0., 0., 1.4433e-2, 0., 0.},
            std::array{0., 0., 0., 0., 0.4097e-2, 0.},
            std::array{0., 0., 0., 0., 0., 1.0336e-2},
        };
        constexpr auto stiffness_matrix = std::array{
            std::array{1368.17e3, 0., 0., 0., 0., 0.},
            std::array{0., 88.56e3, 0., 0., 0., 0.},
            std::array{0., 0., 38.78e3, 0., 0., 0.},
            std::array{0., 0., 0., 16.9600e3, 17.6100e3, -0.3510e3},
            std::array{0., 0., 0., 17.6100e3, 59.1200e3, -0.3700e3},
            std::array{0., 0., 0., -0.3510e3, -0.3700e3, 141.470e3},
        };
        for (const double s : {0., 1.}) {
            builder.Blade().AddSection(
                s, mass_matrix, stiffness_matrix,
                kynema_fmb::interfaces::components::ReferenceAxisOrientation::X);
        }

        auto interface = builder.Build();
        auto& tip_node = interface.Blade().nodes.back();
        tip_node.loads[2] = 150.;
        const auto num_steps = static_cast<std::size_t>(std::round(simulation_time / time_step));

        std::printf("# backend: %s\n", Kokkos::DefaultExecutionSpace::name());
        std::printf("# columns: ux uy uz qw qx qy qz\n");
        for (std::size_t step = 1; step <= num_steps; ++step) {
            if (!interface.Step()) {
                std::fprintf(stderr, "gen_dynamic_composite: not converged at step %zu\n", step);
                Kokkos::finalize();
                return 1;
            }
            std::printf("%zu %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", step,
                        tip_node.displacement[0], tip_node.displacement[1],
                        tip_node.displacement[2], tip_node.displacement[3],
                        tip_node.displacement[4], tip_node.displacement[5],
                        tip_node.displacement[6]);
        }
    }
    Kokkos::finalize();
    return 0;
}
