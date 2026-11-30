#pragma once
// Lie-group generalized-alpha predictor/corrector, index-3 DAE formulation
// (Bruls, Cardona & Arnold 2012). kynema-fmb counterparts:
//   src/step/step_parameters.hpp, src/state/{calculate_next_state,
//   calculate_displacement, update_dynamic_prediction, update_static_prediction,
//   update_algorithmic_acceleration, update_global_position}.hpp
#include "gebt/math/types.hpp"
#include "gebt/model/model.hpp"
#include "gebt/state/state.hpp"

namespace gebt {

struct StepParameters {
    bool is_dynamic_solve;
    std::size_t max_iter;
    double h;
    double alpha_m;
    double alpha_f;
    double gamma;
    double beta;
    double gamma_prime;
    double beta_prime;
    double conditioner;  // beta * h^2
    double absolute_convergence_tol;
    double relative_convergence_tol;
    // Static solves only: maximum number of load-reduction attempts (kynema step_parameters.hpp:25).
    // 0 makes Step() return "not converged" without solving, exactly as kynema's loop does.
    std::size_t static_load_retries;
    bool include_stiffness{true};  // gate the beam stiffness block, as kynema does
    bool include_tangent{true};    // gate the beam blocks' tangent post-multiplication

    // Same signature, argument order, defaults and derived coefficients as kynema-fmb's
    // StepParameters constructor (step/step_parameters.hpp:41-57). There is deliberately no
    // default constructor: a partially filled StepParameters has gamma_prime = beta_prime = 0,
    // so a dynamic solve built that way would never update v/vd. kynema has the same property
    // because its only constructor takes rho_inf.
    StepParameters(bool is_dynamic_solve_, std::size_t max_iter_, double h_, double rho_inf,
                   double a_tol = 1e-5, double r_tol = 1e-3, std::size_t num_retries = 20)
        : is_dynamic_solve(is_dynamic_solve_),
          max_iter(max_iter_),
          h(h_),
          alpha_m((2. * rho_inf - 1.) / (rho_inf + 1.)),
          alpha_f(rho_inf / (rho_inf + 1.)),
          gamma(0.5 + alpha_f - alpha_m),
          beta(0.25 * (gamma + 0.5) * (gamma + 0.5)),
          gamma_prime(is_dynamic_solve ? gamma / (h * beta) : 0.),
          beta_prime(is_dynamic_solve ? (1. - alpha_m) / (h * h * beta * (1. - alpha_f)) : 0.),
          conditioner(beta * h * h),
          absolute_convergence_tol(a_tol),
          relative_convergence_tol(r_tol),
          static_load_retries(num_retries) {}

    // Kept as a named alias because the call sites and tests already speak in terms of rho_inf.
    static StepParameters FromRhoInf(bool dynamic, std::size_t max_iter, double h, double rho_inf,
                                     double atol = 1e-5, double rtol = 1e-3,
                                     std::size_t num_retries = 20);
};

namespace state {

// One-shot predictor at the start of a step: fills a, v, vd, q_delta from level n.
void CalculateNextState(State& s, const StepParameters& p);

// q <- q_prev composed with the accumulated increment (exponential map on rotations).
void CalculateDisplacement(State& s, const StepParameters& p);

// Newton corrector: accumulates the solved dof increment into q_delta, v, vd.
// `dx` is indexed by global system dof (length >= layout.n_dofs).
void UpdateDynamicPrediction(State& s, const DofLayout& layout, const double* dx,
                             const StepParameters& p);
void UpdateStaticPrediction(State& s, const DofLayout& layout, const double* dx,
                            const StepParameters& p);

// Per-node tangent operator; stores T^T in s.tangent (kynema-fmb stores the transpose).
void UpdateTangentOperator(State& s, const StepParameters& p);

// End of step.
void UpdateAlgorithmicAcceleration(State& s, const StepParameters& p);
void UpdateGlobalPosition(State& s);

}  // namespace state
}  // namespace gebt
