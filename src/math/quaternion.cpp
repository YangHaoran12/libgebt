// Transcribed from kynema-fmb src/math/quaternion_operations.hpp (lines cited per function).
// Quaternion layout is [w, x, y, z], scalar first.
#include "gebt/math/quaternion.hpp"

#include <cmath>

#include <Eigen/Geometry>

namespace gebt::math {

// kynema quaternion_operations.hpp:15-28
Mat3 QuaternionToRotationMatrix(const Quat& q) {
    Mat3 R;
    R(0, 0) = q(0) * q(0) + q(1) * q(1) - q(2) * q(2) - q(3) * q(3);
    R(0, 1) = 2. * (q(1) * q(2) - q(0) * q(3));
    R(0, 2) = 2. * (q(1) * q(3) + q(0) * q(2));
    R(1, 0) = 2. * (q(1) * q(2) + q(0) * q(3));
    R(1, 1) = q(0) * q(0) - q(1) * q(1) + q(2) * q(2) - q(3) * q(3);
    R(1, 2) = 2. * (q(2) * q(3) - q(0) * q(1));
    R(2, 0) = 2. * (q(1) * q(3) - q(0) * q(2));
    R(2, 1) = 2. * (q(2) * q(3) + q(0) * q(1));
    R(2, 2) = q(0) * q(0) - q(1) * q(1) - q(2) * q(2) + q(3) * q(3);
    return R;
}

// kynema quaternion_operations.hpp:33-44. Note: same expanded entries as R(q) v, not a
// q (x) [0,v] (x) q^-1 product, so it matches the reference bit-for-bit.
Vec3 RotateVectorByQuaternion(const Quat& q, const Vec3& v) {
    Vec3 v_rot;
    v_rot(0) = (q(0) * q(0) + q(1) * q(1) - q(2) * q(2) - q(3) * q(3)) * v(0) +
               2. * (q(1) * q(2) - q(0) * q(3)) * v(1) + 2. * (q(1) * q(3) + q(0) * q(2)) * v(2);
    v_rot(1) = 2. * (q(1) * q(2) + q(0) * q(3)) * v(0) +
               (q(0) * q(0) - q(1) * q(1) + q(2) * q(2) - q(3) * q(3)) * v(1) +
               2. * (q(2) * q(3) - q(0) * q(1)) * v(2);
    v_rot(2) = 2. * (q(1) * q(3) - q(0) * q(2)) * v(0) + 2. * (q(2) * q(3) + q(0) * q(1)) * v(1) +
               (q(0) * q(0) - q(1) * q(1) - q(2) * q(2) + q(3) * q(3)) * v(2);
    return v_rot;
}

// kynema quaternion_operations.hpp:49-63. Satisfies E(q) q = 0 identically.
Mat34 QuaternionDerivative(const Quat& q) {
    Mat34 m;
    m(0, 0) = -q(1);
    m(0, 1) = q(0);
    m(0, 2) = -q(3);
    m(0, 3) = q(2);
    m(1, 0) = -q(2);
    m(1, 1) = q(3);
    m(1, 2) = q(0);
    m(1, 3) = -q(1);
    m(2, 0) = -q(3);
    m(2, 1) = -q(2);
    m(2, 2) = q(1);
    m(2, 3) = q(0);
    return m;
}

// kynema quaternion_operations.hpp:68-81. Conjugate divided by the norm (not by norm^2),
// exactly as the reference: for the unit quaternions this solver carries it is the inverse.
Quat QuaternionInverse(const Quat& q) {
    const double length = std::sqrt(q(0) * q(0) + q(1) * q(1) + q(2) * q(2) + q(3) * q(3));
    Quat q_out;
    q_out(0) = q(0) / length;
    for (int i = 1; i < 4; ++i) {
        q_out(i) = -q(i) / length;
    }
    return q_out;
}

// kynema quaternion_operations.hpp:86-94
Quat QuaternionCompose(const Quat& q1, const Quat& q2) {
    Quat qn;
    qn(0) = q1(0) * q2(0) - q1(1) * q2(1) - q1(2) * q2(2) - q1(3) * q2(3);
    qn(1) = q1(0) * q2(1) + q1(1) * q2(0) + q1(2) * q2(3) - q1(3) * q2(2);
    qn(2) = q1(0) * q2(2) - q1(1) * q2(3) + q1(2) * q2(0) + q1(3) * q2(1);
    qn(3) = q1(0) * q2(3) + q1(1) * q2(2) - q1(2) * q2(1) + q1(3) * q2(0);
    return qn;
}

// kynema quaternion_operations.hpp:99-111. Small-angle guard pinned at 1e-12 -> factor 0,
// which leaves the identity quaternion (cos(angle/2) is 1 to machine precision there).
Quat RotationVectorToQuaternion(const Vec3& phi) {
    const double angle = std::sqrt(phi(0) * phi(0) + phi(1) * phi(1) + phi(2) * phi(2));
    const double cos_angle = std::cos(angle / 2.);
    const double factor = (std::abs(angle) < 1.e-12) ? 0. : std::sin(angle / 2.) / angle;

    Quat quaternion;
    quaternion(0) = cos_angle;
    for (int i = 1; i < 4; ++i) {
        quaternion(i) = phi(i - 1) * factor;
    }
    return quaternion;
}

// kynema quaternion_operations.hpp:116-131
Vec3 QuaternionToRotationVector(const Quat& quaternion) {
    const double theta = 2. * std::acos(quaternion(0));
    const double sin_half_theta = std::sqrt(1. - (quaternion(0) * quaternion(0)));
    Vec3 phi;
    if (sin_half_theta > 1e-12) {
        phi(0) = theta * quaternion(1) / sin_half_theta;
        phi(1) = theta * quaternion(2) / sin_half_theta;
        phi(2) = theta * quaternion(3) / sin_half_theta;
    } else {
        phi(0) = 0.;
        phi(1) = 0.;
        phi(2) = 0.;
    }
    return phi;
}

// kynema quaternion_operations.hpp:142-163
Quat NormalizeQuaternion(const Quat& q) {
    const double length_squared = q(0) * q(0) + q(1) * q(1) + q(2) * q(2) + q(3) * q(3);

    // If the length is 1, our work is done
    if (std::abs(length_squared - 1.) < 1.e-16) {
        return q;
    }

    // If the length of the quaternion is zero, return a default unit quaternion
    if (std::abs(length_squared) < 1.e-16) {
        return Quat{1., 0., 0., 0.};
    }

    const double length = std::sqrt(length_squared);
    Quat normalized_quaternion;
    for (int k = 0; k < 4; ++k) {
        normalized_quaternion(k) = q(k) / length;
    }
    return normalized_quaternion;
}

// kynema quaternion_operations.hpp:168-188. e1 is the beam tangent; e2/e3 complete the
// frame, then the twist is applied about e1. The rotation-matrix -> quaternion conversion
// is spelled with a comma initializer (same matrix, kynema uses nested initializer lists).
Quat TangentTwistToQuaternion(const Vec3& tangent, double twist) {
    const Vec3 e1 = tangent.normalized();

    const Vec3 temp = Vec3::Unit(1);
    const Vec3 plane_axis = (std::abs(e1.dot(temp)) > .9) ? Vec3::Unit(0) : Vec3::Unit(1);
    const double a = e1.dot(plane_axis);

    const Vec3 e2 = (plane_axis - a * e1).normalized();
    const Vec3 e3 = e1.cross(e2);

    Mat3 tan_frame;
    tan_frame << e1(0), e2(0), e3(0), e1(1), e2(1), e3(1), e1(2), e2(2), e3(2);
    const Eigen::Quaternion<double> q_tan(tan_frame);
    const Eigen::Quaternion<double> q_twist(Eigen::AngleAxis<double>(twist, e1));
    const Eigen::Quaternion<double> q_final = q_twist * q_tan;
    return Quat{q_final.w(), q_final.x(), q_final.y(), q_final.z()};
}

}  // namespace gebt::math
