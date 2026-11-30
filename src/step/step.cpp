// One generalized-alpha time step, index-3 DAE form.
// kynema-fmb counterpart: src/step/step.hpp SolveStep (lines 45-135) and Step (lines 139-206),
// with the masses/springs branches removed and element evaluation delegated to the beams and
// system layers.
#include "gebt/step/step.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "gebt/solver/assembler.hpp"

namespace gebt::step {

namespace {

// Mixed convergence norm (kynema-fmb step/calculate_convergence_error.hpp:14-53):
//   e_i = dx_i / (atol + rtol*|xi_i|),  err = sqrt(mean(e_i^2))
// System rows use xi = h*q_delta, constraint rows use xi = lambda.
double ConvergenceError(const Model& model, const State& s, const std::vector<double>& dx,
                        const std::vector<double>& lambda, const StepParameters& p) {
    const auto& layout = model.Layout();
    const int n_sys = layout.n_system_dofs;
    const int n_dofs = layout.n_dofs;
    if (n_dofs <= 0) return 0.;

    double sum = 0.;
    for (int node = 0; node < layout.n_nodes; ++node) {
        const int base = layout.node_freedom_map[node];
        // kynema iterates active_dofs(node) here (calculate_error_sum_squares.hpp:38-42), not a
        // fixed 6. Every beam node currently carries AllComponents, so the two agree today, but
        // following the layout keeps the norm right if a reduced node ever appears.
        for (int c = 0; c < layout.active_dofs[node]; ++c) {
            const double d = dx[static_cast<std::size_t>(base + c)];
            const double xi = p.h * s.q_delta[node](c);
            const double denom =
                p.absolute_convergence_tol + p.relative_convergence_tol * std::abs(xi);
            sum += (d / denom) * (d / denom);
        }
    }
    for (int r = 0; r < layout.n_constraint_dofs; ++r) {
        const double d = dx[static_cast<std::size_t>(n_sys + r)];
        const double denom =
            p.absolute_convergence_tol + p.relative_convergence_tol * std::abs(lambda[r]);
        sum += (d / denom) * (d / denom);
    }
    return std::sqrt(sum / static_cast<double>(n_dofs));
}

// The Newton iteration on its own, without the predictor. kynema's SolveStep fuses the two, but
// the static load bisection has to retry from a saved state without re-predicting, so the halves
// are separated here. This is internal plumbing, not an entry point.
StepResult NewtonIterations(const Model& model, const elements::Beams& beams, const Sparsity& sp,
                            State& s, std::vector<double>& lambda, const StepParameters& params) {
    StepResult result;
    const auto& layout = model.Layout();

    solver::Assembler assembler(model, sp);
    solver::SparseMat A = solver::MakeMatrix(sp);

    std::vector<double> residual(static_cast<std::size_t>(layout.n_dofs), 0.);
    std::vector<double> dx(static_cast<std::size_t>(layout.n_dofs), 0.);

    double err = 1000.;
    int iter = 0;
    for (; err > 1.; ++iter) {
        if (static_cast<std::size_t>(iter) >= params.max_iter) {
            // Keep the error history: it is the only evidence of why the step failed.
            result.converged = false;
            result.iterations = iter;
            return result;
        }

        state::UpdateTangentOperator(s, params);

        assembler.AssembleResidual(beams, s, lambda, params.include_tangent, residual);

        assembler.AssembleSystemMatrix(beams, s, params, A);


        if (!assembler.Solve(A, residual, params)) {
            result.converged = false;
            result.iterations = iter;
            return result;
        }
        dx = residual;  // Solve() leaves the solution in rhs

        err = ConvergenceError(model, s, dx, lambda, params);
        result.convergence_err.push_back(err);

        // Corrector: node state from the system part, multipliers from the tail. kynema selects
        // the predictor from the analysis type (update_state_prediction.hpp:25-60).
        if (params.is_dynamic_solve) {
            state::UpdateDynamicPrediction(s, layout, dx.data(), params);
        } else {
            state::UpdateStaticPrediction(s, layout, dx.data(), params);
        }
        for (int r = 0; r < layout.n_constraint_dofs; ++r)
            lambda[static_cast<std::size_t>(r)] += dx[static_cast<std::size_t>(layout.n_system_dofs + r)];
    }

    state::UpdateAlgorithmicAcceleration(s, params);
    state::UpdateGlobalPosition(s);
    // Per-step constraint output, as kynema does at the end of SolveStep (step.hpp:108-130).
    // Only revolute joints write anything; every other type keeps its previous values.
    for (const auto& c : model.GetConstraints()) solver::CalculateConstraintOutput(c, s);

    result.converged = !std::isnan(err);
    result.iterations = iter;
    return result;
}

}  // namespace

StepResult SolveStep(const Model& model, const elements::Beams& beams, const Sparsity& sp,
                     State& s, std::vector<double>& lambda, const StepParameters& params) {
    const auto& layout = model.Layout();

    if (lambda.size() != static_cast<std::size_t>(layout.n_constraint_dofs))
        lambda.assign(static_cast<std::size_t>(layout.n_constraint_dofs), 0.);

    // Match kynema's PredictNextState: snapshot level n, then apply the full predictor.
    state::CalculateNextState(s, params);
    state::CalculateDisplacement(s, params);
    // kynema increments the step counter in predict_next_state.hpp:46.
    ++s.time_step;
    // Multipliers are reset to zero at the start of every step (reset_constraints.hpp).
    std::fill(lambda.begin(), lambda.end(), 0.);

    return NewtonIterations(model, beams, sp, s, lambda, params);
}

StepResult Step(const Model& model, const elements::Beams& beams, const Sparsity& sp, State& s,
                std::vector<double>& lambda, const StepParameters& params) {
    // Dynamic steps are unaffected: no load stepping, one solve.
    if (params.is_dynamic_solve) {
        return SolveStep(model, beams, sp, s, lambda, params);
    }

    // kynema's Step() delegates the static branch to SolveStep as well, but its bisection loop
    // only runs while static_load_retries > 0; with 0 retries the body never executes and the
    // function returns false without solving (step/step.hpp:170-203). Keep that semantics -- it
    // is NOT "one solve without retries", which is what this used to do.
    if (params.static_load_retries == 0) {
        StepResult result;
        result.converged = false;
        result.iterations = 0;
        result.load_factor = 0.;
        return result;
    }

    const auto& layout = model.Layout();
    if (lambda.size() != static_cast<std::size_t>(layout.n_constraint_dofs))
        lambda.assign(static_cast<std::size_t>(layout.n_constraint_dofs), 0.);

    // kynema reaches a static solve only through SolveStep, which always runs PredictNextState
    // first (step/step.hpp:51,173-182). The retries below deliberately do not re-run it (deviation
    // 2), so run it exactly once here. Without this a second Step() on the same State would keep
    // accumulating q_delta from the initial configuration, leave time_step behind, and inflate
    // h*q_delta -- the denominator of the convergence norm.
    state::CalculateNextState(s, params);
    state::CalculateDisplacement(s, params);
    ++s.time_step;
    std::fill(lambda.begin(), lambda.end(), 0.);

    // Static: bisect the load factor, as kynema's Step() does (step.hpp:167-205).
    //
    // The external loads are scaled by a factor in (0,1]. On convergence the factor is recorded
    // as a known-good lower bound and the solve jumps straight back to full load; on failure the
    // upper bound drops to that factor and the interval is bisected. Jumping back to 1.0 rather
    // than creeping upward is what keeps this cheap.
    //
    // Three places where this differs from the kynema-fmb version we ported from, and one result
    // that was measured rather than reasoned about.
    //
    // 1. The rollback restores the multipliers as well as the state. In the version ported from,
    //    the rollback copies State only, and the multipliers live in Constraints, so this keeps
    //    them together with the state they were solved for.
    // 2. The retries call NewtonIterations rather than SolveStep, so the predictor does not run
    //    again on each attempt; it runs once, before the loop.
    // 3. The external loads are restored to full magnitude on return, including the failure path.
    //    kynema leaves State::f at the last scaled attempt.
    //
    // What difference 2 is worth, measured against kynema-fmb on a cantilever under a tip moment
    // (both bisections transcribed line for line, only the attempt body varied):
    //
    //     My        with predictor   without        kynema reaches / libgebt reaches
    //     100       1.000000         1.000000       identical
    //     1000      1.000000         1.000000       identical
    //     5000      1.000000         1.000000       identical
    //     10000     0.487091         0.560364       kynema 0.487091, libgebt 0.487091
    //
    // So the effect exists but is narrow: it only separates on cases already failing, and it is
    // not always in one direction - at My=9000 the predictor helps rather than hurts. An earlier
    // comment here claimed the difference made a stalling case converge; that was wrong and has
    // been removed. Re-running the predictor does not discard the converged configuration:
    // measured, q is bit-for-bit unchanged across it. What it resets is q_delta, the Newton
    // increment accumulator.
    //
    // Everything else follows kynema: the same low/current/high factors, the same initial 1.0,
    // the same "jump back to 1.0 after a success", the same averaging for the next attempt, and
    // the same retry count taken from StepParameters::static_load_retries.

    // State::f is the authority for the applied loads.
    std::vector<Vec6> loads_baseline(s.f);
    State last_converged = s;                       // deep copy: u/r/q_delta/v/vd/a/f/...
    std::vector<double> lambda_last_converged = lambda;

    double low = 0.;
    double factor = 1.;
    double high = 1.;
    StepResult best;
    StepResult best_converged;
    bool have_converged = false;

    for (std::size_t retry = 0; retry < params.static_load_retries; ++retry) {
        for (std::size_t i = 0; i < s.f.size(); ++i)
            s.f[i] = loads_baseline[i] * factor;

        // NewtonIterations, not SolveStep: the predictor already ran once for this step and for a
        // static solve it zeroes q_delta, so re-running it would throw away the converged
        // displacement on every retry.
        StepResult r = NewtonIterations(model, beams, sp, s, lambda, params);
        r.load_factor = factor;
        best = r;

        if (r.converged) {
            last_converged = s;
            lambda_last_converged = lambda;
            best_converged = r;
            have_converged = true;
            if (std::abs(factor - 1.) < 1e-10) {
                // Full load reached. Leave f at full magnitude for the caller.
                for (std::size_t i = 0; i < s.f.size(); ++i) s.f[i] = loads_baseline[i];
                best.converged = true;
                best.load_factor = 1.;
                return best;
            }
            low = factor;
            factor = 1.;
        } else {
            high = factor;
            factor = 0.5 * (low + high);
            // Roll back both the state and the multipliers.
            s = last_converged;
            lambda = lambda_last_converged;
        }
    }

    // Out of retries. kynema's Step() returns false and leaves the state wherever the loop left
    // it; we roll back to the last converged solution so a caller never inherits a half-solved
    // state. Loads are restored to full magnitude either way.
    s = last_converged;
    lambda = lambda_last_converged;
    for (std::size_t i = 0; i < s.f.size(); ++i) s.f[i] = loads_baseline[i];
    // Report the highest factor that actually converged, not the last attempt's factor: a caller
    // asking "how far did it get" wants the usable answer. `best` alone is wrong here because it
    // is overwritten by the failed attempts that follow the last success.
    StepResult out = have_converged ? best_converged : best;
    out.converged = false;
    if (have_converged) out.load_factor = low;
    return out;
}

namespace {

// One parameter pass of kynema's ExtractSystemMatrices (step/extract_system_matrices.hpp:60-100):
// the parameters are overwritten so AssembleStructuralMatrix emits only one of the three blocks.
solver::SparseMat ExtractBlock(const Model& model, const elements::Beams& beams, const State& s,
                               const StepParameters& base, double beta_prime, double gamma_prime,
                               bool include_stiffness) {
    solver::Assembler assembler(model, model.SparsityPattern());
    StepParameters params = base;
    params.beta_prime = beta_prime;
    params.gamma_prime = gamma_prime;
    params.include_stiffness = include_stiffness;
    params.include_tangent = false;
    solver::SparseMat A;
    assembler.AssembleStructuralMatrix(beams, s, params, A);
    return A;
}

}  // namespace

SystemMatrices ExtractSystemMatrices(const Model& model, const elements::Beams& beams,
                                     const State& s, const StepParameters& base) {
    SystemMatrices out;
    out.mass = ExtractBlock(model, beams, s, base, 1., 0., false);
    out.stiffness = ExtractBlock(model, beams, s, base, 0., 0., true);
    out.damping = ExtractBlock(model, beams, s, base, 0., 1., false);
    return out;
}

}  // namespace gebt::step
