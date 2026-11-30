// Constraint residuals and gradients.
// kynema-fmb counterparts: src/constraints/calculate_{rigid_joint,revolute_joint,
// fixed_bc,prescribed_bc}_constraint.hpp.
//
// Convention (verified): the rotations entering Phi are the node's RELATIVE rotation
// State::r, not the total orientation. Rotations are unit quaternions [w,x,y,z].
#include <cmath>
#include <cstdlib>
#include <stdexcept>

#include "gebt/math/quaternion.hpp"
#include "gebt/solver/assembler.hpp"

namespace gebt::solver {

namespace {

// Phi(0:3) = u_t + X0 - u_b - R_b X0   (kynema calculate_rigid_joint_constraint.hpp:63-69)
Vec3 PositionResidual(const Vec3& u_b, const Quat& r_b, const Vec3& u_t, const Vec3& X0) {
    const Vec3 R_b_X0 = math::RotateVectorByQuaternion(r_b, X0);
    return u_t + X0 - u_b - R_b_X0;
}

// Principal rotation vector of a relative rotation quaternion (the log map).
Vec3 RotationVectorOf(const Quat& rel) {
    const Vec3 v = rel.tail<3>();
    Eigen::Index axis = 0;
    v.cwiseAbs().maxCoeff(&axis);
    const double sign = (rel(0) < 0. || (rel(0) == 0. && v(axis) < 0.)) ? -1. : 1.;
    const double length = v.norm();
    const double w = std::abs(rel(0));
    const double scale = length < 1.e-8 ? 2. / w : 2. * std::atan2(length, w) / length;
    return (sign * scale) * v;
}

// Log(R_t R_b^-1), the relative rotation of target with respect to base.
Vec3 RotationResidual(const Quat& r_b, const Quat& r_t) {
    return RotationVectorOf(math::QuaternionCompose(r_t, math::QuaternionInverse(r_b)));
}

Mat3 RotationGradient(const Vec3& phi) {
    const double theta2 = phi.squaredNorm();
    const double half = .5 * std::sqrt(theta2);
    const double c = theta2 < 1.e-6 ? 1. / 12. + theta2 / 720.
                                   : (1. - half * std::cos(half) / std::sin(half)) / theta2;
    const Mat3 cross = tilde(phi);
    return Mat3::Identity() - .5 * cross + c * cross * cross;
}

// Unit hinge axis of a revolute joint, with kynema's zero-axis fallback.
// kynema normalizes the input axis but, when it is exactly zero, falls back to the normalized
// initial offset X0 (constraints/constraints.hpp:301-303; test_rotating_beam.cpp:678 relies on
// it). Eigen's normalized() returns all zeros for a zero vector, so without this fallback the port
// silently produced a hinge whose two rotation rows are identically zero: it constrained nothing
// and threw nothing.


}  // namespace

Vec3 RevoluteJointAxis(const Constraint& c) {
    if (c.axis.norm() > 0.) return c.axis.normalized();
    if (c.offset.norm() > 0.) return c.offset.normalized();
    throw std::invalid_argument(
        "RevoluteJoint has a zero axis and a zero offset; there is no hinge direction");
}

void ConstraintResidualAndGradient(const Constraint& c, const State& s, Vec6& phi, Mat6& B_base,
                                   Mat6& B_target) {
    phi = Vec6::Zero();
    B_base = Mat6::Zero();
    B_target = Mat6::Zero();

    switch (c.type) {
        case ConstraintType::FixedBC:
        case ConstraintType::PrescribedBC: {
            // Virtual base: u_b, R_b are the prescribed values (zero/identity for FixedBC).
            const Vec3 u_b = (c.type == ConstraintType::FixedBC) ? Vec3::Zero() : c.prescribed_u;
            const Quat r_b = (c.type == ConstraintType::FixedBC) ? Quat{1., 0., 0., 0.}
                                                                : c.prescribed_q;
            const auto node = c.base;
            phi.head<3>() = PositionResidual(u_b, r_b, s.u[node], c.offset);
            phi.tail<3>() = RotationResidual(r_b, s.r[node]);

            B_target.block<3, 3>(0, 0).setIdentity();
            B_target.block<3, 3>(3, 3) = RotationGradient(phi.tail<3>());
            B_base = B_target;
            break;
        }

        case ConstraintType::RotationControl: {
            // kynema calculate_rotation_control_constraint.hpp:90-104.
            // Same as a rigid joint, except the relative rotation is measured against
            // Rc = RotationVectorToQuaternion(axis * *control):
            //   Phi(0:3) = u_t + X0 - u_b - R_b X0
            //   Phi(3:6) = axial(R_t Rc^-1 R_b^-1)
            const auto b = c.base;
            const auto t = c.target;
            const double angle = (c.control != nullptr) ? *c.control : 0.;
            // The commanded rotation is about the UNIT axis: kynema stores the normalized axis in
            // axes(constraint, 0) (constraints.hpp:299-303), so a non-unit axis must not scale the
            // commanded angle here.
            const Quat Rc = math::RotationVectorToQuaternion(c.axis.normalized() * angle);

            const Vec3 R_b_X0 = math::RotateVectorByQuaternion(s.r[b], c.offset);
            phi.head<3>() = s.u[t] + c.offset - s.u[b] - R_b_X0;

            // Phi(3:6) = Log(R_t Rc^-1 R_b^-1), exactly kynema's
            // axial(Rt*inv(Rc)*inv(Rb)) (calculate_rotation_control_constraint.hpp:95-100).
            // The command goes between target and base, NOT next to the base: R_t R_b^-1 Rc^-1
            // would only agree when Rc commutes with R_b, i.e. never once the base carries an
            // azimuth, which is exactly the compound-rotation case this constraint exists for.
            const Quat rel = math::QuaternionCompose(
                math::QuaternionCompose(s.r[t], math::QuaternionInverse(Rc)),
                math::QuaternionInverse(s.r[b]));
            phi.tail<3>() = RotationVectorOf(rel);

            const Mat3 J = RotationGradient(phi.tail<3>());
            B_target.block<3, 3>(0, 0) = Mat3::Identity();
            B_target.block<3, 3>(3, 3) = J;
            B_base.block<3, 3>(0, 0) = -Mat3::Identity();
            B_base.block<3, 3>(0, 3) = tilde(R_b_X0);
            B_base.block<3, 3>(3, 3) = -J.transpose();
            break;
        }

        case ConstraintType::RigidJoint: {
            const auto b = c.base;
            const auto t = c.target;
            const Vec3 R_b_X0 = math::RotateVectorByQuaternion(s.r[b], c.offset);
            phi.head<3>() = s.u[t] + c.offset - s.u[b] - R_b_X0;
            phi.tail<3>() = RotationResidual(s.r[b], s.r[t]);

            const Mat3 J = RotationGradient(phi.tail<3>());
            // In the relative rotation, target increments act on the left and inverse base increments on the right.
            B_target.block<3, 3>(0, 0) = Mat3::Identity();
            B_target.block<3, 3>(3, 3) = J;
            B_base.block<3, 3>(0, 0) = -Mat3::Identity();
            B_base.block<3, 3>(0, 3) = tilde(R_b_X0);
            B_base.block<3, 3>(3, 3) = -J.transpose();
            break;
        }

        case ConstraintType::RigidJoint6DOFsTo3DOFs: {
            // Spherical joint: the rigid joint's position rows without its rotation rows.
            // Phi(0:3) = u_t + X0 - u_b - R_b X0 (kynema calculate_rigid_joint_3DOF_constraint.hpp:50-59)
            const auto b = c.base;
            const auto t = c.target;
            const Vec3 R_b_X0 = math::RotateVectorByQuaternion(s.r[b], c.offset);
            phi.head<3>() = s.u[t] + c.offset - s.u[b] - R_b_X0;

            // B(0:3,0:3) = I on the target, -I and tilde(R_b X0) on the base; no rotation rows.
            B_target.block<3, 3>(0, 0) = Mat3::Identity();
            B_base.block<3, 3>(0, 0) = -Mat3::Identity();
            B_base.block<3, 3>(0, 3) = tilde(R_b_X0);
            break;
        }

        case ConstraintType::RevoluteJoint: {
            // 5 rows. Rows 0:3 are the rigid-joint position block. Rows 3,4 keep the hinge
            // about `c.axis` free: with x0 the unit hinge axis and y0,z0 two vectors
            // orthogonal to it, the joint requires the target's z0,y0 to stay orthogonal
            // to the base's x0 (calculate_revolute_joint_constraint.hpp:76-84):
            //     Phi(3) = dot(R_t z0, R_b x0),  Phi(4) = dot(R_t y0, R_b x0)
            const auto b = c.base;
            const auto t = c.target;
            const Vec3 R_b_X0 = math::RotateVectorByQuaternion(s.r[b], c.offset);
            phi.head<3>() = s.u[t] + c.offset - s.u[b] - R_b_X0;

            const Vec3 x0 = RevoluteJointAxis(c);
            // Pick the reference direction LEAST parallel to the axis. Choosing on |x0(0)|
            // alone degenerates for axis = +/-e_y (the projection then vanishes, y0/z0 come
            // out zero and both constraint rows are identically zero, silently freeing the
            // hinge). Verified: axis = e_y used to give |row3| = |row4| = 0.
            Vec3 seed = Vec3::UnitX();
            if (std::abs(x0(0)) > std::abs(x0(1))) seed = Vec3::UnitY();
            if (std::abs(seed.dot(x0)) > std::abs(seed.dot(Vec3::UnitZ()))) seed = Vec3::UnitZ();
            Vec3 y0 = seed - seed.dot(x0) * x0;
            if (y0.norm() < 1e-12) {
                // Cannot happen after the selection above, but a degenerate axis must fail
                // loudly rather than produce a hinge that constrains nothing.
                throw std::invalid_argument("revolute joint axis is degenerate");
            }
            y0.normalize();
            const Vec3 z0 = x0.cross(y0);

            const Vec3 xb = math::RotateVectorByQuaternion(s.r[b], x0);
            const Vec3 zt = math::RotateVectorByQuaternion(s.r[t], z0);
            const Vec3 yt = math::RotateVectorByQuaternion(s.r[t], y0);

            phi(3) = zt.dot(xb);
            phi(4) = yt.dot(xb);

            // Gradients under the LEFT (spatial) increment, verified by finite differences
            // (tests/constraint_jacobian.cpp): target = -cross(xb, zt/yt), base = +cross(...).
            B_target.block<3, 3>(0, 0) = Mat3::Identity();
            B_base.block<3, 3>(0, 0) = -Mat3::Identity();
            B_base.block<3, 3>(0, 3) = tilde(R_b_X0);

            const Vec3 cz = xb.cross(zt);
            const Vec3 cy = xb.cross(yt);
            for (int k = 0; k < 3; ++k) {
                B_target(3, 3 + k) = -cz(k);
                B_target(4, 3 + k) = -cy(k);
                B_base(3, 3 + k) = cz(k);
                B_base(4, 3 + k) = cy(k);
            }
            break;
        }
    }

}

void ApplyNodeTangent(const State& s, std::uint32_t node, Mat6& B) {
    B = B * s.tangent[static_cast<std::size_t>(node)];
}

// kynema constraints/calculate_revolute_joint_output.hpp:30-90, transcribed to the Eigen types.
// The axis is the joint's own axis expressed in the reference frame; rotating it by the target
// node's current rotation puts it in the current configuration before projecting.
void CalculateConstraintOutput(const Constraint& c, const State& s) {
    if (c.type != ConstraintType::RevoluteJoint) return;

    const auto t = c.target;
    const Quat& R = s.r[t];                       // current relative rotation (kynema node_u)
    const Vec3 rotation_vector = math::QuaternionToRotationVector(R);
    // kynema projects onto the NORMALIZED axis stored in its axes table (constraints.hpp:299-303);
    // using the raw input axis would scale the output by |axis|.
    const Vec3 axis = math::RotateVectorByQuaternion(R, RevoluteJointAxis(c));

    c.output[0] = axis.dot(rotation_vector);
    c.output[1] = axis.dot(Vec3{s.v[t](3), s.v[t](4), s.v[t](5)});
    c.output[2] = axis.dot(Vec3{s.vd[t](3), s.vd[t](4), s.vd[t](5)});
}

}  // namespace gebt::solver
