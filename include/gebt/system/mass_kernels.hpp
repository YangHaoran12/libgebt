#pragma once
// Point-mass / rigid-body element kernels.
//
// kynema-fmb counterparts: src/system/masses/calculate_quadrature_point_values.hpp computes the
// element's residual (Fi - Fg) and its iteration-matrix block
//   beta' * Muu + gamma' * Guu + (include_stiffness ? Kuu * T : 0)
// where Muu is the material mass matrix rotated by the total rotation xr = r (x) q0, and
// mass/eta/rho are read out of Muu exactly as the beam kernels do. Guu is
// system/masses/calculate_gyroscopic_matrix.hpp, Kuu is calculate_inertia_stiffness_matrix.hpp.
//
// A mass element has a single node and no quadrature points, so these replace the per-QP beam
// loops with one block per element.
#include "gebt/math/types.hpp"
#include "gebt/model/model.hpp"
#include "gebt/state/state.hpp"

namespace gebt {

struct StepParameters;

namespace system {

// Residual contribution Fi - Fg of one mass element (6 components at its node).
Vec6 MassResidual(const MassElement& element, const Vec3& gravity, const State& state);

// Iteration-matrix block of one mass element. Includes the tangent post-multiplication when
// StepParameters::include_tangent is set, matching how the beam blocks are built.
Mat6 MassTangent(const MassElement& element, const State& state, const StepParameters& params);

}  // namespace system
}  // namespace gebt
