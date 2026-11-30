// Golden generator for PrecessionTest.FinalRotation
// (kynema-fmb tests/regression_tests/regression/test_precession.cpp:8-48).
//
// A single free rigid body: one node at the origin carrying a 6x6 mass matrix (m = 1,
// J = diag(1,1,0.5)), initial angular velocity (0.5, 0.5, 1.0) rad/s, no gravity and no
// constraints. Dynamic generalized-alpha, dt = 0.01 s, rho_inf = 1.0 (no numerical damping),
// max 6 iterations, 500 steps. This is the minimal mass-element case: any error in the
// gyroscopic/inertia terms or in how Muu is rotated shows up as a wrong precession cone.
#include <array>
#include <cstdio>
#include <vector>

#include <Kokkos_Core.hpp>

#include "model/model.hpp"
#include "model/node.hpp"
#include "step/step.hpp"
#include "step/step_parameters.hpp"

int main() {
    Kokkos::initialize();
    {
        kynema_fmb::Model model;
        const auto node_id = model.AddNode().SetVelocity(0., 0., 0., 0.5, 0.5, 1.0).Build();
        constexpr double m = 1.0;
        model.AddMassElement(node_id, std::array<std::array<double, 6>, 6>{{
                                        {m, 0., 0., 0., 0., 0.},
                                        {0., m, 0., 0., 0., 0.},
                                        {0., 0., m, 0., 0., 0.},
                                        {0., 0., 0., 1., 0., 0.},
                                        {0., 0., 0., 0., 1., 0.},
                                        {0., 0., 0., 0., 0., 0.5},
                                    }});

        auto [state, elements, constraints] = model.CreateSystem();
        auto solver = CreateSolver<>(state, elements, constraints);
        kynema_fmb::StepParameters parameters(true, 6, 0.01, 1.0);

        std::printf("# backend: %s\n", Kokkos::DefaultExecutionSpace::name());
        std::printf("# columns: ux uy uz qw qx qy qz\n");
        for (int i = 0; i < 500; ++i) {
            if (!kynema_fmb::Step(parameters, solver, elements, state, constraints)) {
                std::fprintf(stderr, "gen_precession: step %d diverged\n", i + 1);
                Kokkos::finalize();
                return 1;
            }
            auto q_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), state.q);
            std::printf("%d", i + 1);
            for (int c = 0; c < 7; ++c) std::printf(" %.17g", q_host(static_cast<int>(node_id), c));
            std::printf("\n");
        }
    }
    Kokkos::finalize();
    return 0;
}
