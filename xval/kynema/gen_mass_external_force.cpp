// Golden generator for MassesTest.ExternalForce
// (kynema-fmb tests/regression_tests/regression/test_masses.cpp:77-142).
//
// Single free mass (m = 1, J = diag(1,1,1)), no gravity, no constraints, constant nodal force
// fx = 5 and torque wy = 3 applied through state.f. Dynamic generalized-alpha, dt = 0.001 s,
// rho_inf = 0 (maximum damping), max 5 iterations, 1000 steps. Checks that an external nodal
// load on a mass element produces the right rigid-body velocity (v = F t / m).
#include <array>
#include <cstdio>

#include <Kokkos_Core.hpp>

#include "model/model.hpp"
#include "model/node.hpp"
#include "step/step.hpp"
#include "step/step_parameters.hpp"

int main() {
    Kokkos::initialize();
    {
        kynema_fmb::Model model;
        model.SetGravity(0., 0., 0.);
        const auto node_id = model.AddNode().SetPosition(0, 0, 0, 1., 0, 0, 0).Build();
        constexpr double m = 1.;
        constexpr double j = 1.;
        model.AddMassElement(node_id, std::array<std::array<double, 6>, 6>{{
                                        {m, 0., 0., 0., 0., 0.},
                                        {0., m, 0., 0., 0., 0.},
                                        {0., 0., m, 0., 0., 0.},
                                        {0., 0., 0., j, 0., 0.},
                                        {0., 0., 0., 0., j, 0.},
                                        {0., 0., 0., 0., 0., j},
                                    }});

        auto [state, elements, constraints] = model.CreateSystem();
        auto solver = CreateSolver<>(state, elements, constraints);
        kynema_fmb::StepParameters parameters(true, 5, 0.001, 0.);

        auto f_host = Kokkos::create_mirror_view(state.f);
        f_host(static_cast<int>(node_id), 0) = 5.;
        f_host(static_cast<int>(node_id), 4) = 3.;
        Kokkos::deep_copy(state.f, f_host);

        std::printf("# backend: %s\n", Kokkos::DefaultExecutionSpace::name());
        std::printf("# columns: vx vy vz wx wy wz\n");
        for (int i = 0; i < 1000; ++i) {
            if (!kynema_fmb::Step(parameters, solver, elements, state, constraints)) {
                std::fprintf(stderr, "gen_mass_external_force: step %d diverged\n", i + 1);
                Kokkos::finalize();
                return 1;
            }
            auto v_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), state.v);
            std::printf("%d", i + 1);
            for (int k = 0; k < 6; ++k) std::printf(" %.17g", v_host(static_cast<int>(node_id), k));
            std::printf("\n");
        }
    }
    Kokkos::finalize();
    return 0;
}
