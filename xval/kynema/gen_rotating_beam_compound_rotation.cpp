// Golden generator for RotatingBeamTest.CompoundRotationControlConstraint
// (kynema-fmb tests/regression_tests/regression/test_rotating_beam.cpp:569-629).
//
// This is the case that pins the RotationControl composition order: the hub is prescribed to
// rotate about z (azimuth) while the RotationControl prescribes the pitch about x, so the
// commanded rotation R_c and the base rotation R_b do NOT commute. kynema's residual is
// axial(R_t R_c^-1 R_b^-1); computing R_t R_b^-1 R_c^-1 instead only agrees when they commute,
// which is why this case is the end-to-end check of that fix.
//
// 6-node beam translated to (2,0,0), hub node at the origin, RotationControl(hub -> beam root,
// axis x, pitch = t*pi/2), PrescribedBC(hub) carrying azimuth = 0.5*t*pi/2, dynamic
// generalized-alpha dt = 0.01 s, rho_inf = 0.9, max 5 iterations, 100 steps.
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
        constexpr int num_steps = 100;
        constexpr double step_size = 0.01;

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

        double pitch = 0.;
        const auto hub_node_id =
            model.AddNode().SetPosition(0., 0., 0., 1., 0., 0., 0.).Build();
        const std::array<size_t, 2> control_nodes{hub_node_id, node_ids[0]};
        const std::array<double, 3> pitch_axis{1., 0., 0.};
        model.AddRotationControl(control_nodes, pitch_axis, &pitch);
        const auto hub_bc_id = model.AddPrescribedBC(hub_node_id);

        auto [state, elements, constraints] = model.CreateSystem();
        auto solver = CreateSolver<>(state, elements, constraints);
        kynema_fmb::StepParameters parameters(true, 5, step_size, 0.9);

        std::printf("# backend: %s\n", Kokkos::DefaultExecutionSpace::name());
        std::printf("# columns:");
        for (int n = 0; n < static_cast<int>(kNodeS.size()) + 1; ++n) {
            for (const char* c : {"ux", "uy", "uz", "qw", "qx", "qy", "qz"}) {
                std::printf(" %s%d", c, n);
            }
        }
        std::printf("\n");

        for (int i = 0; i < num_steps; ++i) {
            const double t = step_size * static_cast<double>(i + 1);
            pitch = t * std::numbers::pi / 2.;
            const double azimuth = 0.5 * t * std::numbers::pi / 2.;
            const Eigen::Quaternion<double> q{
                Eigen::AngleAxis<double>(azimuth, Eigen::Matrix<double, 3, 1>::Unit(2))};
            const std::array<double, 7> displacement{0., 0., 0., q.w(), q.x(), q.y(), q.z()};
            constraints.UpdateDisplacement(hub_bc_id, displacement);
            if (!kynema_fmb::Step(parameters, solver, elements, state, constraints)) {
                std::fprintf(stderr, "gen_rotating_beam_compound_rotation: step %d diverged\n",
                             i + 1);
                Kokkos::finalize();
                return 1;
            }
            auto q_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), state.q);
            std::printf("%d", i + 1);
            for (int n = 0; n < static_cast<int>(kNodeS.size()) + 1; ++n) {
                for (int c = 0; c < 7; ++c) std::printf(" %.17g", q_host(n, c));
            }
            std::printf("\n");
        }
    }
    Kokkos::finalize();
    return 0;
}
