#pragma once
// Eigen aliases + the three small helpers kynema-fmb keeps in src/math.
#include <Eigen/Dense>

namespace gebt {

using Vec3 = Eigen::Matrix<double, 3, 1>;
using Vec4 = Eigen::Matrix<double, 4, 1>;
using Vec6 = Eigen::Matrix<double, 6, 1>;
using Mat3 = Eigen::Matrix<double, 3, 3>;
using Mat36 = Eigen::Matrix<double, 3, 6>;
using Mat34 = Eigen::Matrix<double, 3, 4>;
using Mat6 = Eigen::Matrix<double, 6, 6>;
using Quat = Eigen::Matrix<double, 4, 1>;  // [w, x, y, z], scalar first

constexpr int kDofsPerNode = 6;

// Section 6-vector / 6x6 ordering, pinned once (see report 5.2):
//   0 = axial, 1..2 = shear, 3..4 = bending, 5 = torsion
// i.e. the beam tangent is local i1, as GEBT requires (eps1 = axial strain).
enum SectionComponent : int { kAxial = 0, kShear1 = 1, kShear2 = 2, kBend1 = 3, kBend2 = 4, kTorsion = 5 };

// skew(a): a^ x
inline Mat3 tilde(const Vec3& a) {
    Mat3 m;
    m << 0., -a(2), a(1), a(2), 0., -a(0), -a(1), a(0), 0.;
    return m;
}

// Axial vector of a rotation matrix, WITH the 1/2 (kynema-fmb
// math/matrix_operations.hpp:44-49 AxialVectorOfMatrix):
//   axial(A) = 1/2 * [A21-A12 ; A02-A20 ; A10-A01]
// Identities: axial(tilde(a)) == a, and axial(R' R^T) == 2 E(q) q'.
inline Vec3 axial(const Mat3& a) {
    return 0.5 * Vec3{a(2, 1) - a(1, 2), a(0, 2) - a(2, 0), a(1, 0) - a(0, 1)};
}

// AX(A) = tr(A)/2 * I - A/2  (kynema-fmb math/matrix_operations.hpp:17-31)
inline Mat3 AX(const Mat3& a) { return 0.5 * a.trace() * Mat3::Identity() - 0.5 * a; }

}  // namespace gebt
