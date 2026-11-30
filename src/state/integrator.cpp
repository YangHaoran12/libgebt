// Lie-group generalized-alpha predictor/corrector (Bruls, Cardona & Arnold 2012), index-3 DAE.
// Every function below is a line-by-line transcription of its kynema-fmb counterpart; the
// source lines are cited per function so the two can be diffed by eye.
#include "gebt/state/integrator.hpp"

#include <cmath>

#include "gebt/math/quaternion.hpp"

namespace gebt {

// kynema-fmb src/step/step_parameters.hpp:41-57.
// Member formula order matches kynema's initializer list: alpha_m/alpha_f feed gamma, gamma
// feeds beta, beta feeds gamma_prime/beta_prime/conditioner.
StepParameters StepParameters::FromRhoInf(bool dynamic, std::size_t max_iter, double h,
                                          double rho_inf, double atol, double rtol,
                                          std::size_t num_retries) {
    return StepParameters(dynamic, max_iter, h, rho_inf, atol, rtol, num_retries);
}

namespace state {

namespace {

// kynema does this per node as
//   const auto num_dof = count_active_dofs(node_freedom_allocation_table(node));
//   const auto first_dof = node_freedom_map_table(node);
// The layout here is filled by Model::Finalize() and normally has one entry per node. The
// 6*i / 6-dof fallback keeps the kernels total for a not-yet-finalized layout instead of
// reading past the end of the vectors; it is never taken once Finalize() has run.
struct NodeDofRange {
    int first{0};
    int count{kDofsPerNode};
};

NodeDofRange GetNodeDofRange(const DofLayout& layout, int node, int n_nodes) {
    const int n_map = static_cast<int>(layout.node_freedom_map.size());
    const int n_active = static_cast<int>(layout.active_dofs.size());
    NodeDofRange r;
    r.first = (n_map >= n_nodes) ? layout.node_freedom_map[node] : kDofsPerNode * node;
    r.count = (n_active >= n_nodes) ? layout.active_dofs[node] : kDofsPerNode;
    return r;
}

}  // namespace

// kynema-fmb step/predict_next_state.hpp:19 + state/calculate_next_state.hpp:28-36.
// Level n values are snapshotted first (q_prev <- q), then a/v/vd/q_delta are advanced.
void CalculateNextState(State& s, const StepParameters& p) {
    for (int i = 0; i < s.n_nodes; ++i) {
        s.u_prev[i] = s.u[i];
        s.r_prev[i] = s.r[i];

        const Vec6 v_p = s.v[i];
        const Vec6 vd_p = s.vd[i];
        const Vec6 a_p = s.a[i];

        s.vd[i].setZero();
        s.a[i] = (p.alpha_f * vd_p - p.alpha_m * a_p) / (1. - p.alpha_m);
        s.v[i] = v_p + p.h * (1. - p.gamma) * a_p + p.gamma * p.h * s.a[i];
        s.q_delta[i] =
            v_p + (0.5 - p.beta) * p.h * a_p + p.beta * p.h * s.a[i];
    }
}

// kynema-fmb state/calculate_displacement.hpp:29-49.
// Translation is additive; rotation is r <- exp(psi) (x) r_prev with psi = h * q_delta(3:6),
// i.e. the increment is applied in the SPATIAL (left) frame, matching the composition law
// (u1,R1) o (u2,R2) = (u1 + u2, R1 R2) for dofs expressed in the inertial frame.
void CalculateDisplacement(State& s, const StepParameters& p) {
    for (int i = 0; i < s.n_nodes; ++i) {
        s.u[i] = s.u_prev[i] + p.h * s.q_delta[i].head<3>();

        const Vec3 psi = p.h * s.q_delta[i].tail<3>();
        const Quat r_delta = math::RotationVectorToQuaternion(psi);
        s.r[i] = math::QuaternionCompose(r_delta, s.r_prev[i]);
    }
}

// kynema-fmb state/update_dynamic_prediction.hpp:35-43.
// dx is indexed by global system dof; node i owns layout.node_freedom_map[i] .. +6.
void UpdateDynamicPrediction(State& s, const DofLayout& layout, const double* dx,
                             const StepParameters& p) {
    for (int i = 0; i < s.n_nodes; ++i) {
        const auto [first_dof, num_dof] = GetNodeDofRange(layout, i, s.n_nodes);
        for (int c = 0; c < num_dof; ++c) {
            const double delta = dx[first_dof + c];
            s.q_delta[i](c) += delta / p.h;
            s.v[i](c) += p.gamma_prime * delta;
            s.vd[i](c) += p.beta_prime * delta;
        }
    }
    // kynema's UpdateStatePrediction recomputes q from q_delta straight after the update
    // (step/update_state_prediction.hpp:61-70). Without it the residual is evaluated against
    // a stale configuration and the Newton iteration cannot converge.
    CalculateDisplacement(s, p);
}

// kynema-fmb state/update_static_prediction.hpp:31-36.
void UpdateStaticPrediction(State& s, const DofLayout& layout, const double* dx,
                            const StepParameters& p) {
    for (int i = 0; i < s.n_nodes; ++i) {
        const auto [first_dof, num_dof] = GetNodeDofRange(layout, i, s.n_nodes);
        for (int c = 0; c < num_dof; ++c) {
            const double delta = dx[first_dof + c];
            s.q_delta[i](c) += delta / p.h;
        }
    }
    // kynema's UpdateStatePrediction recomputes q from q_delta after either branch
    // (step/update_state_prediction.hpp:61-70). Doing it in only one branch would leave a
    // static solve iterating against a stale configuration.
    CalculateDisplacement(s, p);
}

// kynema-fmb system/calculate_tangent_operator.hpp:49-64.
//   T            = I6;  T(3:6,3:6) = I3 + tmp1 * psi~ + tmp2 * psi~ * psi~
//   psi = h * q_delta(3:6), phi = |psi|,
//   tmp1 = (cos phi - 1)/phi^2, tmp2 = (1 - sin phi/phi)/phi^2, both 0 for phi <= 1e-16.
// Line 64 writes T_gbl = T^T, so the transpose is what is stored here:
//   T^T(3:6,3:6) = I3 + (1 - cos phi)/phi^2 * psi~ + tmp2 * psi~^2 = J_l(psi),
// the LEFT Jacobian of the exponential map -- exactly the operator in delta_theta =
// T^T delta_psi (report S3.3, docs/sphinx/theory/gen-alpha.rst:183-201).
void UpdateTangentOperator(State& s, const StepParameters& p) {
    for (int i = 0; i < s.n_nodes; ++i) {
        Mat6 T = Mat6::Identity();

        const Vec3 rv = p.h * s.q_delta[i].tail<3>();
        const double phi = rv.norm();
        const double tmp1 = (phi > 1.e-16) ? (std::cos(phi) - 1.) / (phi * phi) : 0.;
        const double tmp2 =
            (phi > 1.e-16) ? (1. - std::sin(phi) / phi) / (phi * phi) : 0.;

        const Mat3 psi_tilde = tilde(rv);
        T.block<3, 3>(3, 3) = Mat3::Identity() + tmp1 * psi_tilde +
                                      tmp2 * (psi_tilde * psi_tilde);

        s.tangent[i] = T.transpose();
    }
}

// kynema-fmb state/update_algorithmic_acceleration.hpp:20-22.
void UpdateAlgorithmicAcceleration(State& s, const StepParameters& p) {
    const double factor = (1. - p.alpha_f) / (1. - p.alpha_m);
    for (int i = 0; i < s.n_nodes; ++i) {
        s.a[i] += factor * s.vd[i];
    }
}

// kynema-fmb state/update_global_position.hpp:30-44.
// x = x0 + u and q_total = r (x) q0.
void UpdateGlobalPosition(State& s) {
    for (int i = 0; i < s.n_nodes; ++i) {
        s.x[i] = s.x0[i] + s.u[i];
        s.q_total[i] = math::QuaternionCompose(s.r[i], s.q0[i]);
    }
}

}  // namespace state
}  // namespace gebt
