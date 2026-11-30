// Golden + geometry generator for VerificationTest.Dynamic_Iea15MwBladeBending
// (kynema-fmb tests/regression_tests/regression/verification/dynamic_IEA15MW_blade_bending.cpp:12-196).
//
// 11-node IEA-15-240-RWT blade, geometry/twist/sections from the windIO YAML the upstream test
// reads, 2-point Gauss-Legendre quadrature per section segment, clamped root, -200 kN tip load in
// z, dt = 1 ms, rho_inf = 0.4, 1000 steps.
//
// The case is built through kynema's public component builder (BeamBuilder), exactly like the
// upstream test, and the built geometry is written out so a libgebt run can build the identical
// model without re-implementing kynema's windIO pipeline (reference-axis least-squares fit,
// tangent/twist orientation, segmented quadrature construction). The trajectory is the golden.
//
// Inputs (set by xval/kynema/regenerate.sh):
//   GEBT_XVAL_IEA15MW_YAML : path to interfaces_test_files/IEA-15-240-RWT.yaml
//   GEBT_XVAL_DATA_DIR     : directory for the geometry file (iea15mw_beam.tsv)
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

#include <Kokkos_Core.hpp>
#include <yaml-cpp/yaml.h>

#include "interfaces/components/beam.hpp"
#include "interfaces/components/beam_builder.hpp"
#include "model/model.hpp"
#include "model/node.hpp"
#include "step/step.hpp"
#include "step/step_parameters.hpp"

namespace components = kynema_fmb::interfaces::components;

namespace {

constexpr int kNumNodes = 11;
constexpr int kNumSteps = 1000;
constexpr int kSample = 10;
constexpr double kTimeStep = 1e-3;

// Symmetric 21-value tensor (Voigt, upper triangle incl. diagonal) -> 6x6 (upstream :78-105).
void FillSymmetric(const std::array<double, 21>& v, std::array<std::array<double, 6>, 6>& out) {
    const int idx[6][6] = {{0, 1, 2, 3, 4, 5},    {1, 6, 7, 8, 9, 10},   {2, 7, 11, 12, 13, 14},
                           {3, 8, 12, 15, 16, 17}, {4, 9, 13, 16, 18, 19}, {5, 10, 14, 17, 19, 20}};
    for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b) out[a][b] = v[idx[a][b]];
}

}  // namespace

int main() {
    const char* yaml_path = std::getenv("GEBT_XVAL_IEA15MW_YAML");
    const char* data_dir = std::getenv("GEBT_XVAL_DATA_DIR");
    if (yaml_path == nullptr || data_dir == nullptr) {
        std::fprintf(stderr, "gen_iea15mw: GEBT_XVAL_IEA15MW_YAML / GEBT_XVAL_DATA_DIR not set\n");
        return 1;
    }

    Kokkos::initialize();
    {
        components::BeamBuilder builder;
        builder.SetElementOrder(kNumNodes - 1)
            .SetSectionRefinement(1)
            .SetQuadratureRule(components::BeamInput::QuadratureRule::GaussLegendre)
            .SetQuadratureStyle(components::BeamInput::QuadratureStyle::Segmented)
            .PrescribedRootMotion(true);

        const YAML::Node wio = YAML::LoadFile(yaml_path);
        const auto& wio_blade = wio["components"]["blade"];

        const auto& ref_axis = wio_blade["outer_shape_bem"]["reference_axis"];
        const auto axis_grid = ref_axis["x"]["grid"].as<std::vector<double>>();
        const auto x_values = ref_axis["x"]["values"].as<std::vector<double>>();
        const auto y_values = ref_axis["y"]["values"].as<std::vector<double>>();
        const auto z_values = ref_axis["z"]["values"].as<std::vector<double>>();
        for (std::size_t i = 0; i < axis_grid.size(); ++i) {
            builder.AddRefAxisPoint(
                axis_grid[i], {x_values[i], y_values[i], z_values[i]},
                components::ReferenceAxisOrientation::Z);
        }

        const auto& twist = wio_blade["outer_shape_bem"]["twist"];
        const auto twist_grid = twist["grid"].as<std::vector<double>>();
        const auto twist_values = twist["values"].as<std::vector<double>>();
        for (std::size_t i = 0; i < twist_grid.size(); ++i) {
            builder.AddRefAxisTwist(twist_grid[i], -twist_values[i]);
        }

        const auto& six = wio_blade["elastic_properties_mb"]["six_x_six"];
        const auto& stiff = six["stiff_matrix"];
        const auto& inertia = six["inertia_matrix"];
        const auto k_grid = stiff["grid"].as<std::vector<double>>();
        const auto m_grid = inertia["grid"].as<std::vector<double>>();
        const auto n_sections = k_grid.size();
        if (m_grid.size() != k_grid.size()) {
            std::fprintf(stderr, "gen_iea15mw: stiffness and mass grids differ\n");
            return 1;
        }
        for (std::size_t i = 0; i < n_sections; ++i) {
            if (std::abs(m_grid[i] - k_grid[i]) > 1e-8) {
                std::fprintf(stderr, "gen_iea15mw: stiffness and mass grids differ\n");
                return 1;
            }
            std::array<double, 21> m{};
            std::array<double, 21> k{};
            for (int j = 0; j < 21; ++j) {
                m[static_cast<std::size_t>(j)] =
                    inertia["values"][i].as<std::vector<double>>()[static_cast<std::size_t>(j)];
                k[static_cast<std::size_t>(j)] =
                    stiff["values"][i].as<std::vector<double>>()[static_cast<std::size_t>(j)];
            }
            std::array<std::array<double, 6>, 6> mass{};
            std::array<std::array<double, 6>, 6> stiffness{};
            FillSymmetric(m, mass);
            FillSymmetric(k, stiffness);
            builder.AddSection(m_grid[i], mass, stiffness,
                               components::ReferenceAxisOrientation::Z);
        }

        kynema_fmb::Model model;
        const auto blade = builder.Build(model);
        const auto& element = model.GetBeamElement(blade.beam_element_id);
        const auto tip_id = element.node_ids.back();

        // ---- geometry dump: everything a libgebt model needs, nothing about the run ----
        {
            const std::string path = std::string{data_dir} + "/iea15mw_beam.tsv";
            std::ofstream out(path);
            out << std::setprecision(17);  // geometry must round-trip exactly
            if (!out) {
                std::fprintf(stderr, "gen_iea15mw: cannot write %s\n", path.c_str());
                return 1;
            }
            out << "# IEA-15-240-RWT blade geometry, dumped from kynema-fmb's own builder.\n";
            out << "# upstream: tests/regression_tests/regression/verification/"
                   "dynamic_IEA15MW_blade_bending.cpp:30-106 (BeamBuilder + windIO YAML)\n";
            out << "# n_nodes " << element.node_ids.size() << "\n";
            for (const auto id : element.node_ids) {
                const auto& node = model.GetNode(id);
                out << "node " << node.s;
                for (int k = 0; k < 7; ++k) out << " " << node.x0[static_cast<std::size_t>(k)];
                out << "\n";
            }
            out << "# n_sections " << element.sections.size() << "\n";
            for (const auto& section : element.sections) {
                out << "section " << section.position;
                for (int a = 0; a < 6; ++a)
                    for (int b = 0; b < 6; ++b)
                        out << " " << section.M_star[static_cast<std::size_t>(a)]
                                                 [static_cast<std::size_t>(b)];
                for (int a = 0; a < 6; ++a)
                    for (int b = 0; b < 6; ++b)
                        out << " " << section.C_star[static_cast<std::size_t>(a)]
                                                 [static_cast<std::size_t>(b)];
                out << "\n";
            }
            out << "# n_quad " << element.quadrature.size() << "\n";
            for (const auto& q : element.quadrature) out << "quad " << q[0] << " " << q[1] << "\n";
            out << "# mu";
            for (const double m : element.mu) out << " " << m;
            out << "\n";
        }

        // ---- run the case ----
        auto [state, elements, constraints] = model.CreateSystem();
        auto solver = CreateSolver<>(state, elements, constraints);
        kynema_fmb::StepParameters parameters(true, 20, kTimeStep, 0.4, 1e-10, 1e-8);

        auto host_f = Kokkos::create_mirror_view(state.f);
        host_f(static_cast<int>(tip_id), 2) = -200.e3;
        Kokkos::deep_copy(state.f, host_f);

        std::printf("# backend: %s\n", Kokkos::DefaultExecutionSpace::name());
        std::printf("# columns:");
        for (int n = 0; n < kNumNodes; ++n) {
            for (const char* c : {"ux", "uy", "uz", "qw", "qx", "qy", "qz"}) {
                std::printf(" %s%d", c, n);
            }
        }
        std::printf("\n");

        for (int step = 1; step <= kNumSteps; ++step) {
            if (!kynema_fmb::Step(parameters, solver, elements, state, constraints)) {
                std::fprintf(stderr, "gen_iea15mw: step %d diverged\n", step);
                Kokkos::finalize();
                return 1;
            }
            if (step % kSample == 0) {
                auto q_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), state.q);
                std::printf("%d", step);
                for (int n = 0; n < kNumNodes; ++n)
                    for (int c = 0; c < 7; ++c)
                        std::printf(" %.17g", q_host(static_cast<int>(element.node_ids[static_cast<std::size_t>(n)]),
                                                     c));
                std::printf("\n");
            }
        }
    }
    Kokkos::finalize();
    return 0;
}
