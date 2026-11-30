#pragma once
// Axial spring element kernels.
//
// kynema-fmb counterparts: src/system/springs/calculate_quadrature_point_values.hpp plus the five
// helpers it composes (calculate_{distance_components,length,force_coefficients,force_vectors,
// stiffness_matrix}.hpp). A spring is two translational dofs and one scalar stiffness, so unlike
// the beam there is no quadrature, no rotation and no tangent operator.
#include "gebt/model/model.hpp"
#include "gebt/state/state.hpp"

namespace gebt::system {

// Force on node0 of the spring; node1 carries the opposite force.
//   r = (x0_1 - x0_0) + u1 - u0,  l = |r|,  c1 = k (l0/l - 1),  f = c1 r
Vec3 SpringForce(const SpringElement& element, const State& state);

// 3x3 translational stiffness block A with
//   A = (c1 - c2 l^2) I - c2 [r]x^2,   c2 = k l0 / l^3
// The element contributes [[A, -A], [-A, A]] to the global matrix.
Mat3 SpringStiffness(const SpringElement& element, const State& state);

}  // namespace gebt::system
