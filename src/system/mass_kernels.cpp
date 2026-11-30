// Point-mass / rigid-body element kernels. See mass_kernels.hpp for the kynema-fmb mapping.
#include "gebt/system/mass_kernels.hpp"

#include <cmath>

#include "gebt/math/quaternion.hpp"
#include "gebt/step/step.hpp"

namespace gebt::system {

namespace {

// Muu = R(xr) M* R(xr)^T with xr = r (x) q0, i.e. the material mass matrix carried into the
// inertial frame by the TOTAL rotation. Same operation as the beam's RotateSectionMatrix, and the
// same reason: the element stores M* in the material frame.
Mat6 RotateMassMatrix(const State& s, int node, const Mat6& M_star) {
    const Quat xr = math::QuaternionCompose(s.r[static_cast<std::size_t>(node)],
                                            s.q0[static_cast<std::size_t>(node)]);
    const Mat3 R3 = math::QuaternionToRotationMatrix(xr);
    Mat6 R6 = Mat6::Zero();
    R6.block<3, 3>(0, 0) = R3;
    R6.block<3, 3>(3, 3) = R3;
    return R6 * M_star * R6.transpose();
}

// First mass moment of a 6x6 mass matrix, identical to the beam's MassFirstMoment.
Vec3 MassFirstMoment(const Mat6& M) { return Vec3{M(5, 1), -M(5, 0), M(4, 0)}; }

// system/masses/calculate_gyroscopic_matrix.hpp:45-59
Mat6 GyroscopicMatrix(double mass, const Vec3& omega, const Vec3& eta, const Mat3& rho,
                      const Mat3& omega_tilde) {
    Mat6 Guu = Mat6::Zero();
    const Vec3 v1 = mass * eta;
    const Vec3 v2 = omega_tilde * v1;
    // Guu_12 = tilde(omega~ (m eta))^T + omega~ * tilde(m eta)^T
    Guu.block<3, 3>(0, 3) = tilde(v2).transpose();
    Guu.block<3, 3>(0, 3) += omega_tilde * tilde(v1).transpose();
    // Guu_22 = omega~ rho - tilde(rho omega)
    Guu.block<3, 3>(3, 3) = omega_tilde * rho - tilde(rho * omega);
    return Guu;
}

// system/masses/calculate_inertia_stiffness_matrix.hpp:43-59
Mat6 InertiaStiffnessMatrix(double mass, const Vec3& u_ddot, const Vec3& omega,
                            const Vec3& omega_dot, const Vec3& eta, const Mat3& rho,
                            const Mat3& omega_tilde, const Mat3& omega_dot_tilde) {
    Mat6 Kuu = Mat6::Zero();
    const Mat3 m1 = omega_dot_tilde + omega_tilde * omega_tilde;
    const Mat3 m2 = tilde(mass * eta);
    Kuu.block<3, 3>(0, 3) = m1 * m2.transpose();
    Kuu.block<3, 3>(3, 3) = rho * omega_dot_tilde;
    Kuu.block<3, 3>(3, 3) += tilde(u_ddot) * m2;
    Kuu.block<3, 3>(3, 3) -= tilde(rho * omega_dot);
    const Mat3 m1c = rho * omega_tilde - tilde(rho * omega);
    Kuu.block<3, 3>(3, 3) += omega_tilde * m1c;
    return Kuu;
}

// Everything read out of Muu that both kernels need.
struct BodyTerms {
    Mat6 Muu = Mat6::Zero();
    double mass = 0.;
    Vec3 eta = Vec3::Zero();
    Mat3 rho = Mat3::Zero();
};

BodyTerms MakeBodyTerms(const MassElement& element, const State& s) {
    BodyTerms t;
    t.Muu = RotateMassMatrix(s, static_cast<int>(element.node), element.M_star);
    t.mass = t.Muu(0, 0);
    // Same singularity guard as the beam: a zero section mass would turn eta into NaN.
    if (std::abs(t.mass) > 1e-12) t.eta = MassFirstMoment(t.Muu) / t.mass;
    t.rho = t.Muu.block<3, 3>(3, 3);
    return t;
}

}  // namespace

Vec6 MassResidual(const MassElement& element, const Vec3& gravity, const State& s) {
    const auto idx = static_cast<std::size_t>(element.node);
    const BodyTerms body = MakeBodyTerms(element, s);
    const Vec3 u_ddot = s.vd[idx].head<3>();
    const Vec3 omega = s.v[idx].tail<3>();
    const Vec3 omega_dot = s.vd[idx].tail<3>();
    const Mat3 omega_tilde = tilde(omega);
    const Mat3 omega_dot_tilde = tilde(omega_dot);
    const Mat3 eta_tilde = tilde(body.eta);

    // Fi: same expressions as the beam's inertial force (system/masses/calculate_inertial_force.hpp:38-52)
    Vec6 fi;
    fi.head<3>() = body.mass * (omega_tilde * omega_tilde + omega_dot_tilde) * body.eta +
                   body.mass * u_ddot;
    fi.tail<3>() = eta_tilde * (body.mass * u_ddot) + body.rho * omega_dot +
                   (omega_tilde * body.rho) * omega;

    // Fg: weight plus the eccentric gravity couple (calculate_gravity_force.hpp:25-27)
    Vec6 fg;
    fg.head<3>() = body.mass * gravity;
    fg.tail<3>() = eta_tilde * fg.head<3>();

    return fi - fg;
}

Mat6 MassTangent(const MassElement& element, const State& s, const StepParameters& params) {
    const auto idx = static_cast<std::size_t>(element.node);
    const BodyTerms body = MakeBodyTerms(element, s);
    const Vec3 u_ddot = s.vd[idx].head<3>();
    const Vec3 omega = s.v[idx].tail<3>();
    const Vec3 omega_dot = s.vd[idx].tail<3>();
    const Mat3 omega_tilde = tilde(omega);
    const Mat3 omega_dot_tilde = tilde(omega_dot);

    const Mat6 guu = GyroscopicMatrix(body.mass, omega, body.eta, body.rho, omega_tilde);
    Mat6 block = params.beta_prime * body.Muu + params.gamma_prime * guu;

    if (params.include_stiffness) {
        const Mat6 kuu = InertiaStiffnessMatrix(body.mass, u_ddot, omega, omega_dot, body.eta,
                                                body.rho, omega_tilde, omega_dot_tilde);
        // Same tangent convention as the beam blocks: State::tangent already stores the operator
        // the block has to be post-multiplied by.
        block += params.include_tangent ? kuu * s.tangent[idx] : kuu;
    }
    return block;
}

}  // namespace gebt::system
