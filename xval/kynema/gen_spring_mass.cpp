// Golden generator for SpringMassSystemTest
// (kynema-fmb tests/regression_tests/regression/test_spring_mass_system.cpp:24-94).
//
// Two nodes: one fixed at the origin, one mass (m = 1, J = I) at (2,0,0), joined by a linear
// spring with k = 10 and zero undeformed length. The mass oscillates with period T = 2*pi*sqrt(m/k);
// the run covers exactly one period in 1000 steps with rho_inf = 0 (no numerical damping).
// Sampled every 10 steps. This is the only case that exercises the spring element.
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>

#include <Kokkos_Core.hpp>

#include "model/model.hpp"
#include "model/node.hpp"
#include "step/step.hpp"
#include "step/step_parameters.hpp"

int main() {
    Kokkos::initialize();
    {
        kynema_fmb::Model model;
        const auto fixed_node_id =
            model.AddNode().SetPosition(0., 0., 0., 1., 0., 0., 0.).Build();
        const auto mass_node_id = model.AddNode().SetPosition(2., 0., 0., 1., 0., 0., 0.).Build();

        constexpr double m = 1.;
        constexpr double j = 1.;
        model.AddMassElement(mass_node_id, std::array<std::array<double, 6>, 6>{{
                                               {m, 0., 0., 0., 0., 0.},
                                               {0., m, 0., 0., 0., 0.},
                                               {0., 0., m, 0., 0., 0.},
                                               {0., 0., 0., j, 0., 0.},
                                               {0., 0., 0., 0., j, 0.},
                                               {0., 0., 0., 0., 0., j},
                                           }});
        model.AddFixedBC(fixed_node_id);
        constexpr double k = 10.;
        constexpr double l0 = 0.;
        model.AddSpringElement(fixed_node_id, mass_node_id, k, l0);

        const double period = 2. * std::numbers::pi * std::sqrt(m / k);
        constexpr int num_steps = 1000;
        const double step_size = period / static_cast<double>(num_steps);

        auto [state, elements, constraints] = model.CreateSystem();
        auto solver = CreateSolver<>(state, elements, constraints);
        kynema_fmb::StepParameters parameters(true, 6, step_size, 0.);

        std::printf("# backend: %s\n", Kokkos::DefaultExecutionSpace::name());
        std::printf("# columns:");
        for (int n = 0; n < 2; ++n) {
            for (const char* c : {"ux", "uy", "uz", "qw", "qx", "qy", "qz"}) {
                std::printf(" %s%d", c, n);
            }
        }
        std::printf("\n");

        for (int i = 1; i <= num_steps; ++i) {
            if (!kynema_fmb::Step(parameters, solver, elements, state, constraints)) {
                std::fprintf(stderr, "gen_spring_mass: step %d diverged\n", i);
                Kokkos::finalize();
                return 1;
            }
            if (i % 10 == 0) {
                auto q_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), state.q);
                std::printf("%d", i);
                for (int n = 0; n < 2; ++n) {
                    for (int c = 0; c < 7; ++c) std::printf(" %.17g", q_host(n, c));
                }
                std::printf("\n");
            }
        }
    }
    Kokkos::finalize();
    return 0;
}
