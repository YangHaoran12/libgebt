#pragma once
// One time step: generalized-alpha Newton loop, DAE form.
// kynema-fmb counterpart: src/step/step.hpp (SolveStep / Step).
#include "gebt/elements/beams.hpp"
#include "gebt/model/model.hpp"
#include "gebt/model/sparsity.hpp"
#include "gebt/solver/assembler.hpp"
#include "gebt/state/integrator.hpp"
#include "gebt/state/state.hpp"

namespace gebt::step {

struct StepResult {
    bool converged{false};
    int iterations{0};
    std::vector<double> convergence_err;
    // Static load stepping: the load factor actually reached (1.0 when fully solved). Only
    // Step() sets this; SolveStep leaves it at 1.
    double load_factor{1.};
};

// Mass, stiffness and damping blocks of the structural system at the current state, as three
// separate sparse matrices. kynema-fmb counterpart: src/step/extract_system_matrices.hpp:36-136,
// which runs the same three parameter passes through AssembleSystemMatrix:
//   mass       : beta_prime = 1, gamma_prime = 0, include_stiffness = false
//   stiffness  : beta_prime = 0, gamma_prime = 0, include_stiffness = true, include_tangent = false
//   damping    : beta_prime = 0, gamma_prime = 1, include_stiffness = false
// Constraint blocks are NOT included (kynema assembles them in a separate pass too). The matrices
// are n_dofs x n_dofs so they share the system pattern; the structural operator is the top-left
// n_system_dofs block.
struct SystemMatrices {
    solver::SparseMat mass;
    solver::SparseMat stiffness;
    solver::SparseMat damping;
};

SystemMatrices ExtractSystemMatrices(const Model& model, const elements::Beams& beams,
                                     const State& s, const StepParameters& base);

// Advances the state by one step. `lambda` holds m multipliers, updated in place.
// One nonlinear solve at the currently applied loads; no load stepping.
StepResult SolveStep(const Model& model, const elements::Beams& beams, const Sparsity& sp,
                     State& s, std::vector<double>& lambda, const StepParameters& params);

// Advances one step the way kynema's Step() does: a static solve is retried with the external
// loads scaled down and bisected until it converges, then driven back to full load. The state
// and the multipliers are rolled back on every failed attempt, so a failure leaves the last
// converged solution in place. Dynamic solves delegate straight to SolveStep.
//
// Loads are taken from State::f at entry and restored to full magnitude on return, so a caller
// does not have to rescale them.
StepResult Step(const Model& model, const elements::Beams& beams, const Sparsity& sp, State& s,
                std::vector<double>& lambda, const StepParameters& params);

}  // namespace gebt::step
