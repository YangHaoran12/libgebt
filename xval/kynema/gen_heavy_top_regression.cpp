// Golden generator for HeavyTopTest.FinalState
// (kynema-fmb tests/regression_tests/regression/test_heavy_top.cpp:8-83).
//
// Classic heavy top: a rigid body (m = 15, J = diag(0.234375, 0.46875, 0.234375)) held by a
// spherical joint at the origin, spinning fast under gravity. This regression variant uses
// different initial accelerations, dt = 2e-3 s, rho_inf = 0.9, atol = 1e-5, rtol = 1e-3, max 10
// iterations and 0.8 s (400 steps); it is the short/fast counterpart of the verification case.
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
                                      .SetAcceleration(0., -21.3017325444, -30.9608307692, 661.3461692307691919, 0., 0.)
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
        kynema_fmb::StepParameters parameters(true, 10, 2e-3, 0.9, 1e-5, 1e-3);

        std::printf("# backend: %s\n", Kokkos::DefaultExecutionSpace::name());
        std::printf("# columns: ux uy uz qw qx qy qz\n");
        constexpr int num_steps = 400;
        for (int i = 1; i <= num_steps; ++i) {
            if (!kynema_fmb::Step(parameters, solver, elements, state, constraints)) {
                std::fprintf(stderr, "gen_heavy_top_regression: step %d diverged\n", i);
                Kokkos::finalize();
                return 1;
            }
            if (i % 10 == 0) {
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
