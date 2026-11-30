// Golden generator for VerificationTest.Dynamic_HeavyTopSpinningUnderGravity
// (kynema-fmb tests/regression_tests/regression/verification/dynamic_heavy_top.cpp:9-121).
//
// Classic heavy top: a rigid body (m = 15, J = diag(0.234375, 0.46875, 0.234375)) held by a
// spherical joint at the origin, spinning fast under gravity. 2 s of simulation with
// dt = 2e-4 s, rho_inf = 0.9, atol = 1e-7, rtol = 1e-6, max 15 iterations. The upstream test
// compares the final pose against a Bruls/Cardona/Arnold benchmark with an absolute tolerance of
// 5e-4; this generator emits the whole trajectory so the port can be compared step by step.
#include <array>
#include <cmath>
#include <cstdio>

#include <Eigen/Core>
#include <Kokkos_Core.hpp>

#include "model/model.hpp"
#include "model/node.hpp"
#include "step/step.hpp"
#include "step/step_parameters.hpp"

int main() {
    Kokkos::initialize();
    {
        constexpr double mass = 15.;
        constexpr double inertia[3] = {0.234375, 0.46875, 0.234375};
        const Eigen::Vector3d x(0., 1., 0.);
        const Eigen::Vector3d omega(0., 150., -4.61538);
        const Eigen::Vector3d x_dot = omega.cross(x);

        kynema_fmb::Model model;
        model.SetGravity(0., 0., -9.81);

        const auto mass_node_id = model.AddNode()
                                      .SetPosition(x[0], x[1], x[2], 1., 0., 0., 0.)
                                      .SetVelocity(x_dot[0], x_dot[1], x_dot[2], omega[0], omega[1],
                                                   omega[2])
                                      .SetAcceleration(0., 0., -0.654, -692.307, 0., 0.)
                                      .Build();
        model.AddMassElement(mass_node_id, std::array<std::array<double, 6>, 6>{{
                                               {mass, 0., 0., 0., 0., 0.},
                                               {0., mass, 0., 0., 0., 0.},
                                               {0., 0., mass, 0., 0., 0.},
                                               {0., 0., 0., inertia[0], 0., 0.},
                                               {0., 0., 0., 0., inertia[1], 0.},
                                               {0., 0., 0., 0., 0., inertia[2]},
                                           }});

        const auto ground_node_id = model.AddNode().SetPosition(0., 0., 0., 1., 0., 0., 0.).Build();
        const std::array<size_t, 2> joint_nodes{mass_node_id, ground_node_id};
        model.AddRigidJoint6DOFsTo3DOFs(joint_nodes);
        model.AddPrescribedBC3DOFs(ground_node_id);

        auto [state, elements, constraints] = model.CreateSystem();
        auto solver = CreateSolver<>(state, elements, constraints);
        kynema_fmb::StepParameters parameters(true, 15, 2e-4, 0.9, 1e-7, 1e-6);

        std::printf("# backend: %s\n", Kokkos::DefaultExecutionSpace::name());
        std::printf("# columns: ux uy uz qw qx qy qz\n");
        constexpr int num_steps = 10000;
        for (int i = 1; i <= num_steps; ++i) {
            if (!kynema_fmb::Step(parameters, solver, elements, state, constraints)) {
                std::fprintf(stderr, "gen_heavy_top: step %d diverged\n", i);
                Kokkos::finalize();
                return 1;
            }
            if (i % 100 == 0) {
                auto q_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), state.q);
                std::printf("%d", i);
                for (int c = 0; c < 7; ++c)
                    std::printf(" %.17g", q_host(static_cast<int>(mass_node_id), c));
                std::printf("\n");
            }
        }
    }
    Kokkos::finalize();
    return 0;
}
