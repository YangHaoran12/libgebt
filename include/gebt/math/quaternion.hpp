#pragma once
// Quaternion helpers. Names match kynema-fmb src/math/quaternion_operations.hpp so the
// port stays line-by-line comparable. All quaternions are [w,x,y,z].
#include "gebt/math/types.hpp"

namespace gebt::math {

// R(q) = I + 2 w [v]x + 2 [v]x[v]x   (unit q)
Mat3 QuaternionToRotationMatrix(const Quat& q);

// R(q) * v
Vec3 RotateVectorByQuaternion(const Quat& q, const Vec3& v);

// 3x4 matrix E(q) with axial(R'R^T) = 2 E(q) q'  and E(q) q = 0
Mat34 QuaternionDerivative(const Quat& q);

Quat QuaternionInverse(const Quat& q);

// Hamilton product q1 (x) q2
Quat QuaternionCompose(const Quat& q1, const Quat& q2);

// exp map: rotation vector -> unit quaternion (small-angle guarded at 1e-12)
Quat RotationVectorToQuaternion(const Vec3& phi);

// log map
Vec3 QuaternionToRotationVector(const Quat& q);

// normalized; zero-length -> identity
Quat NormalizeQuaternion(const Quat& q);

// t: unit tangent, twist: rotation about t (rad) -> initial node orientation
Quat TangentTwistToQuaternion(const Vec3& t, double twist);

}  // namespace gebt::math
