// Axial spring element kernels. See spring_kernels.hpp for the kynema-fmb mapping.
#include "gebt/system/spring_kernels.hpp"

#include <cmath>

namespace gebt::system {

namespace {

// r = reference offset + relative displacement (calculate_distance_components.hpp:30-35).
Vec3 SpringVector(const SpringElement& e, const State& s) {
    const auto a = static_cast<std::size_t>(e.node0);
    const auto b = static_cast<std::size_t>(e.node1);
    return (s.x0[b] - s.x0[a]) + (s.u[b] - s.u[a]);
}

// Both coefficients share the same (k, l0, l); degenerate zero length is reported by returning a
// null spring rather than dividing by zero. kynema would produce inf/NaN here, so any model that
// hits it is invalid input rather than a divergence worth reproducing.
struct Coefficients {
    bool valid{false};
    double c1{0.};
    double c2{0.};
    double length{0.};
};

Coefficients MakeCoefficients(const SpringElement& e, const Vec3& r) {
    Coefficients c;
    c.length = r.norm();
    if (c.length < 1.e-12) return c;
    c.c1 = e.stiffness * (e.undeformed_length / c.length - 1.);
    c.c2 = e.stiffness * e.undeformed_length / (c.length * c.length * c.length);
    c.valid = true;
    return c;
}

}  // namespace

Vec3 SpringForce(const SpringElement& element, const State& state) {
    const Vec3 r = SpringVector(element, state);
    const Coefficients c = MakeCoefficients(element, r);
    return c.valid ? Vec3{c.c1 * r} : Vec3::Zero();
}

Mat3 SpringStiffness(const SpringElement& element, const State& state) {
    const Vec3 r = SpringVector(element, state);
    const Coefficients c = MakeCoefficients(element, r);
    if (!c.valid) return Mat3::Zero();
    const Mat3 r_tilde = tilde(r);
    const double diag = c.c1 - c.c2 * c.length * c.length;
    return diag * Mat3::Identity() - c.c2 * r_tilde * r_tilde;
}

}  // namespace gebt::system
