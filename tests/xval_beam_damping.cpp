// Cross-validation: DynamicBeamTest.Damping, mode 0
// (kynema-fmb tests/regression_tests/regression/test_beam_damping.cpp:21-249, TEST_P).
//
// Clamped 5-node composite beam with stiffness-proportional damping (mu = 1e-4.. from the upstream
// test). The initial velocity is the first mode shape of the generalized eigenproblem K v = lambda M v
// at the undeformed state, scaled to a 1e-3 tip amplitude; the run covers 1.5 periods at 256
// steps/cycle with rho_inf = 1 (no numerical damping).
//
// What this test pins:
//   1. `ExtractSystemMatrices` (mass/stiffness passes) reproduces kynema's export: the port's own
//      eigen-solve must give the same initial velocity kynema got, which the golden stores as
//      "# vector initial_velocity:".
//   2. The damping path (`mu`, i.e. Dstar = diag(mu) Cstar) reproduces kynema's trajectory: the
//      golden's "# columns: tip" history is compared step by step.
//   3. The physics matches the eigensolution: the log decrement gives zeta = mu_d*omega/2 and the
//      peak spacing gives omega, with the same tolerances the upstream test asserts (4e-4 relative
//      on zeta, 1e-6 on omega).
#include <cmath>
#include <cstdio>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <string>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include "../xval/golden.hpp"

#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/model/model.hpp"
#include "gebt/state/state.hpp"
#include "gebt/step/step.hpp"

#ifndef GEBT_XVAL_GOLDEN_DIR
#define GEBT_XVAL_GOLDEN_DIR "xval/golden"
#endif

namespace {

using namespace gebt;

constexpr std::size_t kNodes = 5;
constexpr std::size_t kStepsPerCycle = 256;
constexpr int kNumSteps = static_cast<int>(kStepsPerCycle * 1.5);

Mat6 MassMatrix() {
    Mat6 M = Mat6::Zero();
    M(0, 0) = M(1, 1) = M(2, 2) = 8.538e-2;
    M(3, 3) = 1.4433e-2;
    M(4, 4) = 0.40972e-2;
    M(5, 5) = 1.0336e-2;
    return M;
}

// Diagonal on purpose (kynema test_beam_damping.cpp:31-35) so mu is exercised per direction.
Mat6 StiffnessMatrix() {
    Mat6 C = Mat6::Zero();
    C(0, 0) = 1368.17e3;
    C(1, 1) = 88.56e3;
    C(2, 2) = 38.78e3;
    C(3, 3) = 16.9600e3;
    C(4, 4) = 59.1200e3;
    C(5, 5) = 141.470e3;
    return C;
}

struct Case {
    Case() {
        model.gravity = {0., 0., 0.};
        const auto gll = math::GetGllLocations(static_cast<int>(kNodes) - 1);
        for (std::size_t i = 0; i < kNodes; ++i) {
            Node node;
            node.s = 0.5 * (gll[i] + 1.);
            node.x0 = Vec3{10. * node.s, 0., 0.};
            ids.push_back(model.AddNode(node));
        }
        BeamElement beam;
        beam.node_ids = ids;
        beam.sections.push_back(BeamSection{0., MassMatrix(), StiffnessMatrix()});
        beam.sections.push_back(BeamSection{1., MassMatrix(), StiffnessMatrix()});
        beam.mu = {0.0001, 0.0004, 0.0002, 0.0003, 0.0002, 0.0004};
        const auto wx = math::GetGlWeights(7);
        const auto xx = math::GetGlLocations(7);
        for (int k = 0; k < 7; ++k) beam.quadrature.push_back({xx[static_cast<std::size_t>(k)],
                                                              wx[static_cast<std::size_t>(k)]});
        model.AddBeamElement(beam);
        model.AddFixedBC(ids.front());
        model.Finalize();
        beams.Build(model);   // without this the element list is empty and the export is all zeros
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
    }

    bool Step() {
        return step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params)
            .converged;
    }

    double TipValue(std::size_t dir) const {
        const auto id = ids.back();
        return dir < 3 ? state.u[id](static_cast<int>(dir))
                       : state.r[id](static_cast<int>(dir) - 2);
    }

    Model model;
    std::vector<std::uint32_t> ids;
    elements::Beams beams;
    State state;
    std::vector<double> lambda;
    StepParameters params{StepParameters::FromRhoInf(true, 5, 1e-4, 1.0)};
};

// Reduced (fixed root removed) dense mass/stiffness blocks from the exported sparse matrices.
void DenseBlocks(const Model& model, const elements::Beams& beams, const State& s,
                 const StepParameters& base, Eigen::MatrixXd& M, Eigen::MatrixXd& K) {
    const auto mats = step::ExtractSystemMatrices(model, beams, s, base);
    const int n_sys = model.Layout().n_system_dofs;
    const Eigen::Index n = 6 * static_cast<Eigen::Index>(kNodes - 1);
    M = Eigen::MatrixXd::Zero(n, n);
    K = Eigen::MatrixXd::Zero(n, n);
    const auto copy = [&](const solver::SparseMat& A, Eigen::MatrixXd& out) {
        for (int row = 6; row < n_sys; ++row) {
            for (solver::SparseMat::InnerIterator it(A, row); it; ++it) {
                const int col = it.col();
                if (col >= 6 && col < n_sys) out(row - 6, col - 6) = it.value();
            }
        }
    };
    copy(mats.mass, M);
    copy(mats.stiffness, K);
}

}  // namespace

int main() {
    const std::string golden_path = std::string{GEBT_XVAL_GOLDEN_DIR} + "/beam_damping.tsv";
    xval::Golden golden;
    std::string error;
    if (!xval::LoadGolden(golden_path, golden, error)) {
        std::printf("xval beam_damping: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    const auto velocity_it = golden.vectors.find("initial_velocity");
    if (velocity_it == golden.vectors.end() || velocity_it->second.size() != 6 * (kNodes - 1)) {
        std::printf("xval beam_damping: golden has no usable # vector initial_velocity\n");
        return EXIT_FAILURE;
    }
    const std::vector<double>& reference_velocity = velocity_it->second;

    Case beam;
    Eigen::MatrixXd M;
    Eigen::MatrixXd K;
    DenseBlocks(beam.model, beam.beams, beam.state, beam.params, M, K);


    // Same generalized eigenproblem and mode selection as the upstream test.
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
    const double omega = std::sqrt(values(col).real());
    Eigen::VectorXd v = vectors.col(col).real();
    Eigen::Index dir = 0;
    v.tail(6).head(4).cwiseAbs().maxCoeff(&dir);
    const double zeta = beam.beams.elems.front().mu[static_cast<std::size_t>(dir)] * omega / 2.;
    v *= (1.0e-3 * omega / v.tail(6)(dir));

    // Sign of an eigenvector is arbitrary: align it with the reference before comparing, then
    // verify the port's eigen-solve reproduces kynema's initial velocity.
    double dot = 0.;
    for (Eigen::Index k = 0; k < v.size(); ++k)
        dot += v(k) * reference_velocity[static_cast<std::size_t>(k)];
    const double sign = dot < 0. ? -1. : 1.;
    double worst_v = 0.;
    for (Eigen::Index k = 0; k < v.size(); ++k)
        worst_v = std::max(worst_v, std::abs(sign * v(k) - reference_velocity[static_cast<std::size_t>(k)]));
    if (worst_v > 1e-8) {
        std::printf("xval beam_damping: initial velocity from ExtractSystemMatrices differs from "
                    "kynema's by %.3e\n",
                    worst_v);
        return EXIT_FAILURE;
    }

    // Start from the reference velocity (identical to ours within round-off) and integrate.
    for (std::size_t i = 1; i < kNodes; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            beam.state.v[beam.ids[i]](static_cast<int>(j)) =
                reference_velocity[(i - 1) * 6 + j];
        }
    }
    const double step_size = (2. * std::numbers::pi) /
                             (omega * std::sqrt(1. - zeta * zeta) * static_cast<double>(kStepsPerCycle));
    beam.params = StepParameters::FromRhoInf(true, 5, step_size, 1.0);

    std::vector<std::vector<double>> actual;
    std::vector<std::pair<int, double>> history;
    history.reserve(static_cast<std::size_t>(kNumSteps));
    for (int i = 1; i <= kNumSteps; ++i) {
        if (!beam.Step()) {
            std::printf("xval beam_damping: not converged at step %d\n", i);
            return EXIT_FAILURE;
        }
        const double tip = beam.TipValue(static_cast<std::size_t>(dir));
        history.emplace_back(i, tip);
        actual.push_back({tip});
    }
    const auto comparison = xval::Compare(golden, actual);

    // Physics check mirroring the upstream assertions (test_beam_damping.cpp:207-230).
    std::vector<std::pair<int, double>> peaks;
    for (std::size_t i = 1; i + 1 < history.size(); ++i) {
        if (history[i].second > 0. && history[i].second > history[i - 1].second &&
            history[i].second > history[i + 1].second)
            peaks.push_back(history[i]);
    }
    if (peaks.size() != 2) {
        std::printf("xval beam_damping: expected 2 positive peaks, found %zu\n", peaks.size());
        return EXIT_FAILURE;
    }
    const double delta = std::log(peaks[0].second / peaks[1].second);
    const double zeta_num = delta / std::sqrt(4. * std::numbers::pi * std::numbers::pi + delta * delta);
    const double omega_num =
        (2. * std::numbers::pi / ((peaks[1].first - peaks[0].first) * step_size)) /
        std::sqrt(1. - zeta_num * zeta_num);
    std::printf("  zeta_num=%.6e zeta_eig=%.6e (rel %.2e, tol 4e-4)\n", zeta_num, zeta,
                std::abs(zeta_num - zeta) / zeta);
    std::printf("  omega_num=%.9f omega_eig=%.9f (rel %.2e, tol 1e-6)\n", omega_num, omega,
                std::abs(omega_num - omega) / omega);
    if (std::abs(zeta_num - zeta) > 4e-4 * zeta) {
        std::printf("xval beam_damping: FAIL log-decrement damping outside 4e-4\n");
        return EXIT_FAILURE;
    }
    if (std::abs(omega_num - omega) > 1e-6 * omega) {
        std::printf("xval beam_damping: FAIL frequency outside 1e-6\n");
        return EXIT_FAILURE;
    }
    return xval::Report("xval beam_damping", golden, comparison);
}
