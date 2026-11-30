// Transcribed from kynema-fmb src/math/interpolation.hpp (lines cited per function).
// GLL/GL nodes and weights are computed by Newton iteration instead of the hard-coded
// 1..20 tables in kynema's {gl,gll}_quadrature.hpp; the values agree to ~1e-16 relative.
#include "gebt/math/quadrature.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace gebt::math {
namespace {

// interpolation.hpp:136-156. Same recurrence and evaluation order as the reference:
// P_n(x) = ((2n-1) x P_{n-1}(x) - (n-1) P_{n-2}(x)) / n
double LegendrePolynomial(int n, double x) {
    if (n == 0) return 1.;
    if (n == 1) return x;
    double p_n_minus_2 = 1.;  // P_{n-2}(x)
    double p_n_minus_1 = x;   // P_{n-1}(x)
    double p_n = 0.;          // P_n(x)
    for (int i = 2; i <= n; ++i) {
        const double i_double = static_cast<double>(i);
        p_n = ((2. * i_double - 1.) * x * p_n_minus_1 - (i_double - 1.) * p_n_minus_2) / i_double;
        p_n_minus_2 = p_n_minus_1;
        p_n_minus_1 = p_n;
    }
    return p_n;
}

// Newton-Raphson root of f(x) = P'_n(x) (equivalently of (1-x^2) P'_n, which has the same
// interior roots) starting from the Chebyshev-Gauss-Lobatto guess. The step
// (x P_n - P_{n-1}) / ((n+1) P_n) is interpolation.hpp:202-204, derived from the Legendre ODE.
double GllInteriorNode(int order, int i) {
    constexpr int max_iterations = 1000;
    constexpr double convergence_tolerance = std::numeric_limits<double>::epsilon();
    double x = -std::cos(static_cast<double>(i) * std::numbers::pi / static_cast<double>(order));
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        const double x_old = x;
        const double p_n = LegendrePolynomial(order, x);
        const double p_n_minus_1 = LegendrePolynomial(order - 1, x);
        x -= (x * p_n - p_n_minus_1) / (static_cast<double>(order + 1) * p_n);
        if (std::abs(x - x_old) <= convergence_tolerance) break;
    }
    return x;
}

// Newton-Raphson root of P_order, i.e. one Gauss-Legendre node, from a Chebyshev root guess.
// Step uses P'_n(x) = n (x P_n - P_{n-1}) / (x^2 - 1), the same identity as the GLL weights.
double GlNode(int order, double x) {
    constexpr int max_iterations = 1000;
    constexpr double convergence_tolerance = std::numeric_limits<double>::epsilon();
    const double n = static_cast<double>(order);
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        const double x_old = x;
        const double p_n = LegendrePolynomial(order, x);
        const double p_n_minus_1 = LegendrePolynomial(order - 1, x);
        const double dp = n * (x * p_n - p_n_minus_1) / (x * x - 1.);
        x -= p_n / dp;
        if (std::abs(x - x_old) <= convergence_tolerance) break;
    }
    return x;
}

}  // namespace

// interpolation.hpp:169-224. Endpoints are pinned at -1 and 1; the order-1 interior range is
// empty, so that case returns exactly {-1, 1}.
std::vector<double> GetGllLocations(int order) {
    if (order < 1) {
        throw std::invalid_argument("Polynomial order must be >= 1");
    }
    std::vector<double> gll_points(static_cast<std::size_t>(order) + 1, 0.);
    gll_points.front() = -1.;
    gll_points.back() = 1.;
    for (int i = 1; i < order; ++i) {
        gll_points[static_cast<std::size_t>(i)] = GllInteriorNode(order, i);
    }
    return gll_points;
}

// w_i = 2 / (n (n+1) [P_n(x_i)]^2), valid at the endpoints too since P_n(+-1) = (+-1)^n.
// Reproduces the closed forms in kynema gll_quadrature.hpp:382+ (e.g. order 4 -> 1/10,
// 49/90, 32/45, 49/90, 1/10).
std::vector<double> GetGllWeights(int order) {
    const auto gll_points = GetGllLocations(order);
    const auto n = static_cast<double>(order);
    std::vector<double> weights(gll_points.size(), 0.);
    for (std::size_t i = 0; i < gll_points.size(); ++i) {
        const double p_n = LegendrePolynomial(order, gll_points[i]);
        weights[i] = 2. / (n * (n + 1.) * p_n * p_n);
    }
    return weights;
}

// Roots of P_order. Computed for the non-negative half and mirrored, as the tables are.
std::vector<double> GetGlLocations(int order) {
    if (order < 1) {
        throw std::invalid_argument("Polynomial order must be >= 1");
    }
    std::vector<double> gl_points(static_cast<std::size_t>(order), 0.);
    if (order == 1) {
        return gl_points;  // single node at 0; Newton would divide by P'_1 = 1 -> fine, this is clearer
    }
    const int n_half = (order + 1) / 2;
    for (int i = 0; i < n_half; ++i) {
        const double guess = std::cos(std::numbers::pi * (static_cast<double>(i) + 0.75) /
                                     (static_cast<double>(order) + 0.5));
        const double node = GlNode(order, guess);
        gl_points[static_cast<std::size_t>(i)] = -node;
        gl_points[static_cast<std::size_t>(order - 1 - i)] = node;
    }
    return gl_points;
}

// w_i = 2 / ((1 - x_i^2) [P'_n(x_i)]^2), reproducing the closed forms in kynema
// gl_quadrature.hpp:185+ (e.g. order 3 -> 5/9, 8/9, 5/9).
std::vector<double> GetGlWeights(int order) {
    const auto gl_points = GetGlLocations(order);
    const double n = static_cast<double>(order);
    std::vector<double> weights(gl_points.size(), 0.);
    for (std::size_t i = 0; i < gl_points.size(); ++i) {
        const double x = gl_points[i];
        const double p_n = LegendrePolynomial(order, x);
        const double p_n_minus_1 = LegendrePolynomial(order - 1, x);
        const double dp = n * (x * p_n - p_n_minus_1) / (x * x - 1.);
        weights[i] = 2. / ((1. - x * x) * dp * dp);
    }
    return weights;
}

// interpolation.hpp:70-89
void LagrangeInterpWeights(double x, const std::vector<double>& xs, std::vector<double>& weights) {
    const auto n = xs.size();
    weights.assign(n, 1.);

    // Pre-compute (x - xs[m]) terms to avoid repeated calculations
    std::vector<double> x_minus_xm(n);
    for (std::size_t m = 0; m < n; ++m) {
        x_minus_xm[m] = x - xs[m];
    }

    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t m = 0; m < n; ++m) {
            if (j != m) {
                weights[j] *= x_minus_xm[m] / (xs[j] - xs[m]);
            }
        }
    }
}

// interpolation.hpp:98-123
void LagrangeDerivWeights(double x, const std::vector<double>& xs, std::vector<double>& weights) {
    const auto n = xs.size();
    weights.assign(n, 0.);

    for (std::size_t i = 0; i < n; ++i) {
        const double xi = xs[i];
        double weight = 0.;
        for (std::size_t j = 0; j < n; ++j) {
            if (j == i) continue;
            double prod = 1.;
            for (std::size_t k = 0; k < n; ++k) {
                if (k == i || k == j) continue;
                prod *= (x - xs[k]) / (xi - xs[k]);
            }
            weight += prod / (xi - xs[j]);
        }
        weights[i] = weight;
    }
}

// interpolation.hpp:22-44. lower_bound semantics give the reference's clamping behaviour:
// x below the first node -> first weight 1, x at or above the last node -> last weight 1.
void LinearInterpWeights(double x, const std::vector<double>& xs, std::vector<double>& weights) {
    const auto n = xs.size();
    weights.assign(n, 0.);

    const auto lower = std::lower_bound(xs.begin(), xs.end(), x);
    // If x is less than the first node, first weight -> 1 and our work is done
    if (lower == xs.begin()) {
        weights.front() = 1.;
        return;
    }
    // If x is greater than the last node, last weight -> 1 and our work is done
    if (lower == xs.end()) {
        weights.back() = 1.;
        return;
    }
    // x is between two nodes, so compute weights for closest nodes
    const auto index = static_cast<std::size_t>(std::distance(xs.begin(), lower));
    const auto lower_loc = xs[index - 1];
    const auto upper_loc = xs[index];
    const auto weight_upper = (x - lower_loc) / (upper_loc - lower_loc);
    weights[index - 1] = 1. - weight_upper;
    weights[index] = weight_upper;
}

}  // namespace gebt::math
