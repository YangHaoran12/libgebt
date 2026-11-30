#pragma once
// Gauss-Legendre and Gauss-Legendre-Lobatto node/weight tables and interpolation weights.
// Ported from kynema-fmb src/math/{gl,gll}_quadrature.hpp and interpolation.hpp.
//
// Signatures intentionally mirror kynema-fmb: one evaluation point per call, weights
// appended into a caller-owned vector. That keeps the QP loops identical to the original
// and avoids the transposed-index mistakes a batched API invites.
#include <vector>

#include "gebt/math/types.hpp"

namespace gebt::math {

// order >= 1 -> order+1 points in [-1, 1] including both ends.
std::vector<double> GetGllLocations(int order);
// order >= 1 -> order+1 weights; sum == 2.
std::vector<double> GetGllWeights(int order);

// order >= 1 -> order points strictly inside (-1, 1).
std::vector<double> GetGlLocations(int order);
std::vector<double> GetGlWeights(int order);

// weights[j] = phi_j(x), Lagrange interpolants through the (ascending) nodes xs.
void LagrangeInterpWeights(double x, const std::vector<double>& xs, std::vector<double>& weights);
// weights[j] = dphi_j/dxi at x.
void LagrangeDerivWeights(double x, const std::vector<double>& xs, std::vector<double>& weights);
// Piecewise-linear weights at x; clamps to the end nodes outside the range.
void LinearInterpWeights(double x, const std::vector<double>& xs, std::vector<double>& weights);

}  // namespace gebt::math
