// Golden generator for RotatingBeamTest.GeneratorTorque_Tilt0
// (kynema-fmb tests/regression_tests/regression/test_rotating_beam.cpp:711-716, setup at
// :190-250).
//
// Rotor train of massless nodes: fixed shaft base -> revolute joint (axis z, generator torque
// 100) -> azimuth node -> rigid joint -> hub at (0,0,1) -> rigid joint -> beam root. This is the
// case that exercises the applied revolute-joint torque; rho_inf = 0 (maximum numerical damping),
// 10 steps of dt = 0.01 s, max 5 iterations.
//
// Columns: 9 nodes x 7 (u, r) + azimuth node velocity (6) + revolute joint output (3).
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

#include <Eigen/Geometry>
#include <Kokkos_Core.hpp>

#include "model/model.hpp"
#include "model/node.hpp"
#include "step/step.hpp"
#include "step/step_parameters.hpp"

namespace {

constexpr auto kNodeS = std::array{
    0., 0.11747233803526763, 0.35738424175967748, 0.64261575824032247, 0.88252766196473242, 1.};

const std::vector<std::array<double, 2>>& Quadrature() {
    static const std::vector<std::array<double, 2>> q{
        {-0.9491079123427585, 0.1294849661688697},  {-0.7415311855993943, 0.27970539148927664},
        {-0.40584515137739696, 0.3818300505051189}, {6.123233995736766e-17, 0.4179591836734694},
        {0.4058451513773971, 0.3818300505051189},   {0.7415311855993945, 0.27970539148927664},
        {0.9491079123427585, 0.1294849661688697}};
    return q;
}

const auto& MassMatrix() {
    static const std::array<std::array<double, 6>, 6> m{{
        {8.538e-2, 0., 0., 0., 0., 0.},   {0., 8.538e-2, 0., 0., 0., 0.},
        {0., 0., 8.538e-2, 0., 0., 0.},   {0., 0., 0., 1.4433e-2, 0., 0.},
        {0., 0., 0., 0., 0.40972e-2, 0.}, {0., 0., 0., 0., 0., 1.0336e-2}}};
    return m;
}

const auto& StiffnessMatrix() {
    static const std::array<std::array<double, 6>, 6> c{{
        {1368.17e3, 0., 0., 0., 0., 0.},
        {0., 88.56e3, 0., 0., 0., 0.},
        {0., 0., 38.78e3, 0., 0., 0.},
        {0., 0., 0., 16.9600e3, 17.6100e3, -0.3510e3},
        {0., 0., 0., 17.6100e3, 59.1200e3, -0.3700e3},
        {0., 0., 0., -0.3510e3, -0.3700e3, 141.470e3}}};
    return c;
}

}  // namespace




int main() {
    Kokkos::initialize();
    {
        kynema_fmb::Model model;
        model.SetGravity(0., 0., 0.);

        constexpr double hub_size = 2.;
        constexpr int num_steps = 10;
        constexpr double step_size = 0.01;
        constexpr double tilt = 0.;

        std::vector<size_t> node_ids;
        for (const double s : kNodeS) {
            node_ids.push_back(model.AddNode()
                                   .SetElemLocation(s)
                                   .SetPosition(10. * s, 0., 0., 1., 0., 0., 0.)
                                   .Build());
        }
        std::vector<kynema_fmb::BeamSection> sections;
        sections.emplace_back(0., MassMatrix(), StiffnessMatrix());
        sections.emplace_back(1., MassMatrix(), StiffnessMatrix());
        model.AddBeamElement(node_ids, sections, Quadrature());
        model.TranslateBeam(0, std::array{hub_size, 0., 0.});

        const auto shaft_base_node_id =
            model.AddNode().SetPosition(0., 0., 0., 1., 0., 0., 0.).Build();
        const auto azimuth_node_id = model.AddNode().SetPosition(0., 0., 0., 1., 0., 0., 0.).Build();
        const auto hub_node_id =
            model.AddNode().SetPosition(0., std::sin(tilt), std::cos(tilt), 1., 0., 0., 0.).Build();

        model.AddFixedBC(shaft_base_node_id);
        double torque = 100.;
        const std::array<size_t, 2> revolute_nodes{shaft_base_node_id, azimuth_node_id};
        const std::array<double, 3> shaft_axis{0., std::sin(tilt), std::cos(tilt)};
        const auto shaft_rj_id = model.AddRevoluteJointConstraint(revolute_nodes, shaft_axis, &torque);
        const std::array<size_t, 2> azimuth_hub{azimuth_node_id, hub_node_id};
        model.AddRigidJointConstraint(azimuth_hub);
        const std::array<size_t, 2> hub_root{hub_node_id, node_ids.front()};
        model.AddRigidJointConstraint(hub_root);

        auto [state, elements, constraints] = model.CreateSystem();
        auto solver = CreateSolver<>(state, elements, constraints);
        kynema_fmb::StepParameters parameters(true, 5, step_size, 0.);

        const int num_all_nodes = static_cast<int>(kNodeS.size()) + 3;
        std::printf("# backend: %s\n", Kokkos::DefaultExecutionSpace::name());
        std::printf("# columns:");
        for (int n = 0; n < num_all_nodes; ++n) {
            for (const char* c : {"ux", "uy", "uz", "qw", "qx", "qy", "qz"}) {
                std::printf(" %s%d", c, n);
            }
        }
        for (int k = 0; k < 6; ++k) std::printf(" vaz%d", k);
        for (int k = 0; k < 3; ++k) std::printf(" out%d", k);
        std::printf("\n");

        for (int i = 0; i < num_steps; ++i) {
            if (!kynema_fmb::Step(parameters, solver, elements, state, constraints)) {
                std::fprintf(stderr, "gen_rotating_beam_generator_torque: step %d diverged\n",
                             i + 1);
                Kokkos::finalize();
                return 1;
            }
            auto q_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), state.q);
            auto v_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), state.v);
            auto out_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), constraints.output);
            std::printf("%d", i + 1);
            for (int n = 0; n < num_all_nodes; ++n) {
                for (int c = 0; c < 7; ++c) std::printf(" %.17g", q_host(n, c));
            }
            for (int k = 0; k < 6; ++k) {
                std::printf(" %.17g", v_host(static_cast<int>(azimuth_node_id), k));
            }
            for (int k = 0; k < 3; ++k) {
                std::printf(" %.17g", out_host(static_cast<int>(shaft_rj_id), k));
            }
            std::printf("\n");
        }
    }
    Kokkos::finalize();
    return 0;
}
