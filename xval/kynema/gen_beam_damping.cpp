// Golden generator for DynamicBeamTest.Damping, mode 0
// (kynema-fmb tests/regression_tests/regression/test_beam_damping.cpp:21-249, TEST_P over mode
// indices; this generator covers mode 0).
//
// Clamped 5-node composite beam with stiffness-proportional damping mu = {1e-4,4e-4,2e-4,3e-4,
// 2e-4,4e-4}. The upstream test solves the generalized eigenproblem K v = lambda M v at the
// undeformed state, uses the selected mode shape as the initial velocity (scaled so the tip
// amplitude is 1e-3), integrates 1.5 periods at 256 steps/cycle, and checks the numerically
// measured log decrement and frequency against the eigensolution.
//
// The eigen-derived initial velocity cannot be reconstructed from the trajectory, so it is emitted
// as "# vector initial_velocity:" metadata together with the time step that follows from it.
// A libgebt-side run can then (a) compute the same eigenproblem from its own matrices and compare,
// and (b) start from the identical velocity for a trajectory comparison.
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Kokkos_Core.hpp>

#include "model/model.hpp"
#include "model/node.hpp"
#include "step/extract_system_matrices.hpp"
#include "step/step.hpp"
#include "step/step_parameters.hpp"

namespace {

// The installed kynema-fmb header tree does not carry math/gl_quadrature.hpp / gll_quadrature.hpp,
// so the two tables the case needs are generated here with the same Newton iterations. Values are
// identical to kynema's (it generates them the same way); this affects only how the generator is
// compiled, not the reference physics.
std::vector<double> GllLocations(int order) {
    const int n = order;
    std::vector<double> xi(static_cast<std::size_t>(n + 1));
    xi.front() = -1.;
    xi.back() = 1.;
    for (int i = 1; i < n; ++i) {
        double t = std::cos(std::numbers::pi * i / n);
        for (int it = 0; it < 200; ++it) {
            double p0 = 1., p1 = t;
            for (int j = 2; j <= n; ++j) {
                const double p2 = ((2. * j - 1.) * t * p1 - (j - 1.) * p0) / double(j);
                p0 = p1;
                p1 = p2;
            }
            const double dp = n * (t * p1 - p0) / (t * t - 1.);
            const double ddp = (2. * t * dp - n * (n + 1.) * p1) / (1. - t * t);
            const double dt = dp / ddp;
            t -= dt;
            if (std::abs(dt) < 1e-16) break;
        }
        xi[static_cast<std::size_t>(i)] = -t;
    }
    return xi;
}

std::vector<std::array<double, 2>> GaussTable(int order) {
    const int n = order;
    std::vector<std::array<double, 2>> out(static_cast<std::size_t>(n));
    for (int k = 0; k < n; ++k) {
        double t = std::cos(std::numbers::pi * (k + 0.75) / (n + 0.5));
        for (int it = 0; it < 100; ++it) {
            double p0 = 1., p1 = t;
            for (int j = 2; j <= n; ++j) {
                const double p2 = ((2. * j - 1.) * t * p1 - (j - 1.) * p0) / double(j);
                p0 = p1;
                p1 = p2;
            }
            const double dp = n * (t * p1 - p0) / (t * t - 1.);
            const double dt = p1 / dp;
            t -= dt;
            if (std::abs(dt) < 1e-15) break;
        }
        double p0 = 1., p1 = t;
        for (int j = 2; j <= n; ++j) {
            const double p2 = ((2. * j - 1.) * t * p1 - (j - 1.) * p0) / double(j);
            p0 = p1;
            p1 = p2;
        }
        const double dp = n * (t * p1 - p0) / (t * t - 1.);
        out[static_cast<std::size_t>(k)] = {t, 2. / ((1. - t * t) * dp * dp)};
    }
    return out;
}

constexpr std::size_t kNodes = 5;
constexpr std::size_t kStepsPerCycle = 256;
constexpr int kNumSteps = static_cast<int>(kStepsPerCycle * 1.5);

const auto& MassMatrix() {
    static const std::array<std::array<double, 6>, 6> m{{
        {8.538e-2, 0., 0., 0., 0., 0.},   {0., 8.538e-2, 0., 0., 0., 0.},
        {0., 0., 8.538e-2, 0., 0., 0.},   {0., 0., 0., 1.4433e-2, 0., 0.},
        {0., 0., 0., 0., 0.40972e-2, 0.}, {0., 0., 0., 0., 0., 1.0336e-2}}};
    return m;
}

// Diagonal on purpose (kynema test_beam_damping.cpp:31-35) so mu can be tested per direction.
const auto& StiffnessMatrix() {
    static const std::array<std::array<double, 6>, 6> c{{
        {1368.17e3, 0., 0., 0., 0., 0.}, {0., 88.56e3, 0., 0., 0., 0.},
        {0., 0., 38.78e3, 0., 0., 0.},   {0., 0., 0., 16.9600e3, 0., 0.},
        {0., 0., 0., 0., 59.1200e3, 0.}, {0., 0., 0., 0., 0., 141.470e3}}};
    return c;
}

}  // namespace

int main() {
    Kokkos::initialize();
    {
        constexpr std::array<double, 6> mu{0.0001, 0.0004, 0.0002, 0.0003, 0.0002, 0.0004};

        kynema_fmb::Model model;
        const auto gll = GllLocations(static_cast<int>(kNodes) - 1);
        std::vector<size_t> node_ids;
        for (const double xi : gll) {
            const double s = 0.5 * (xi + 1.0);
            node_ids.push_back(model.AddNode()
                                   .SetElemLocation(s)
                                   .SetPosition(10. * s, 0., 0., 1., 0., 0., 0.)
                                   .Build());
        }

        const auto quad = GaussTable(7);

        model.AddBeamElement(
            node_ids,
            std::array{kynema_fmb::BeamSection(0., MassMatrix(), StiffnessMatrix()),
                       kynema_fmb::BeamSection(1., MassMatrix(), StiffnessMatrix())},
            quad, mu);
        model.AddFixedBC(node_ids[0]);

        auto [state, elements, constraints] = model.CreateSystem();
        auto solver = CreateSolver<>(state, elements, constraints);

        auto parameters = kynema_fmb::StepParameters(true, 5, 1e-4, 1.0);

        // ---- generalized eigenproblem at the undeformed state (upstream :105-167) ----
        auto matrices =
            kynema_fmb::step::ExtractSystemMatrices(parameters, solver, elements, state, constraints);
        auto row_map = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, matrices.row_map);
        auto col_ind = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, matrices.col_indices);
        auto m_vals =
            Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, matrices.mass_matrix_values);
        auto k_vals =
            Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, matrices.stiffness_matrix_values);

        const auto n_reduced = static_cast<Eigen::Index>(6 * (kNodes - 1));
        Eigen::MatrixXd M = Eigen::MatrixXd::Zero(n_reduced, n_reduced);
        Eigen::MatrixXd K = Eigen::MatrixXd::Zero(n_reduced, n_reduced);
        for (Eigen::Index row = 6; row < n_reduced + 6; ++row) {
            for (auto j = row_map(row); j < row_map(row + 1); ++j) {
                const auto col = col_ind(j);
                if (col >= 6 && col < n_reduced + 6) {
                    M(row - 6, col - 6) = m_vals(j);
                    K(row - 6, col - 6) = k_vals(j);
                }
            }
        }

        Eigen::GeneralizedEigenSolver<Eigen::MatrixXd> eig(K, M);
        const auto values = eig.eigenvalues();
        const auto vectors = eig.eigenvectors();
        std::vector<Eigen::Index> order(static_cast<std::size_t>(values.size()));
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = static_cast<Eigen::Index>(i);
        std::stable_sort(order.begin(), order.end(), [&](Eigen::Index i, Eigen::Index j) {
            return values(i).real() < values(j).real();
        });

        constexpr std::size_t mode = 0;
        const auto col = order[mode];
        const double eigenvalue = values(col).real();
        const double omega = std::sqrt(eigenvalue);
        Eigen::VectorXd v = vectors.col(col).real();
        // Dominant tip direction among translation + torsion (upstream :152-158).
        Eigen::Index dir = 0;
        v.tail(6).head(4).cwiseAbs().maxCoeff(&dir);
        const double zeta = mu[static_cast<std::size_t>(dir)] * omega / 2.0;
        const double tip_amplitude = v.tail(6)(dir);
        v *= (1.0e-3 * omega / tip_amplitude);

        // ---- initial velocity = scaled mode shape; dt from the damped period ----
        const double step_size =
            (2. * std::numbers::pi) /
            (omega * std::sqrt(1. - zeta * zeta) * static_cast<double>(kStepsPerCycle));
        parameters = kynema_fmb::StepParameters(true, 5, step_size, 1.0);

        auto host_v = Kokkos::create_mirror_view(state.v);
        for (std::size_t i = 1; i < node_ids.size(); ++i) {
            for (std::size_t j = 0; j < 6; ++j) {
                host_v(static_cast<int>(node_ids[i]), static_cast<int>(j)) =
                    v(static_cast<Eigen::Index>((i - 1) * 6 + j));
            }
        }
        Kokkos::deep_copy(state.v, host_v);

        const auto tip_dof = static_cast<std::size_t>(dir) + (dir >= 3 ? 1 : 0);

        std::printf("# backend: %s\n", Kokkos::DefaultExecutionSpace::name());
        std::printf("# columns: tip\n");
        std::printf("# vector initial_velocity:");
        for (Eigen::Index k = 0; k < n_reduced; ++k) std::printf(" %.17g", v(k));
        std::printf("\n");
        std::printf("# vector step_size: %.17g\n", step_size);
        std::printf("# vector eigen: %.17g %.17g\n", omega, zeta);

        for (int step = 1; step <= kNumSteps; ++step) {
            if (!kynema_fmb::Step(parameters, solver, elements, state, constraints)) {
                std::fprintf(stderr, "gen_beam_damping: step %d diverged\n", step);
                Kokkos::finalize();
                return 1;
            }
            auto q_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), state.q);
            std::printf("%d %.17g\n", step, q_host(static_cast<int>(node_ids.back()),
                                                   static_cast<int>(tip_dof)));
        }
    }
    Kokkos::finalize();
    return 0;
}
