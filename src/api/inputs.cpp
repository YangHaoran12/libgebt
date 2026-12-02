// ConstraintInput convenience factories.
//
// They keep a constraint call site to one readable line and keep ConstraintInput an aggregate
// (the header declares them inside the struct without adding a constructor). Every factory leaves
// `derive_offset` at its default `true`, so a joint's X0 is derived from the reference geometry by
// BeamInterface::AddConstraint unless the caller deliberately pins it. (SphericalJoint ignores the
// flag entirely: its core counterpart has no offset argument to override.)
#include <cstddef>
#include <utility>

#include "gebt/api/inputs.hpp"
#include "gebt/math/quaternion.hpp"

namespace gebt::api {

// Clamp one node. node_b is mirrored onto node_a so the "one node" form is explicit: the builder
// uses it to reject a Fixed/Prescribed constraint that really was given a second node.
ConstraintInput ConstraintInput::Fixed(std::size_t node) noexcept {
    ConstraintInput constraint;
    constraint.kind = ConstraintKind::Fixed;
    constraint.node_a = node;
    constraint.node_b = node;
    return constraint;
}

// Drive one node to the given RELATIVE displacement (kynema's SetRootDisplacement values): the
// translation is stored as-is and the rotation is normalised, because the solver treats the last
// four entries as a unit quaternion.
ConstraintInput ConstraintInput::Prescribed(std::size_t node, const Pose& u) noexcept {
    ConstraintInput constraint;
    constraint.kind = ConstraintKind::Prescribed;
    constraint.node_a = node;
    constraint.node_b = node;
    constraint.prescribed_u = Vector3{u[0], u[1], u[2]};
    const Quat q = math::NormalizeQuaternion(Quat{u[3], u[4], u[5], u[6]});
    constraint.prescribed_q = Quaternion{q(0), q(1), q(2), q(3)};
    return constraint;
}

// Weld the target node to the base node.
ConstraintInput ConstraintInput::RigidJoint(std::size_t base, std::size_t target) noexcept {
    ConstraintInput constraint;
    constraint.kind = ConstraintKind::RigidJoint;
    constraint.node_a = base;
    constraint.node_b = target;
    return constraint;
}

// Hinge the target node to the base node about `axis` (in the base node's reference frame).
ConstraintInput ConstraintInput::RevoluteJoint(std::size_t base, std::size_t target,
                                               const Vector3& axis) noexcept {
    ConstraintInput constraint;
    constraint.kind = ConstraintKind::RevoluteJoint;
    constraint.node_a = base;
    constraint.node_b = target;
    constraint.axis = axis;
    return constraint;
}

// Pin the relative rotation about `axis` to `control` radians. Unlike the revolute joint this is
// a 6-row constraint (the low-level RotationControl is "RigidJoint with the axial rotation driven"),
// and the axis is deliberately passed through untouched: the core normalises it at evaluation and,
// like Model::AddRotationControl, does not reject a zero axis at build time.
ConstraintInput ConstraintInput::RotationControl(std::size_t base, std::size_t target,
                                                 const Vector3& axis,
                                                 double control) noexcept {
    ConstraintInput constraint;
    constraint.kind = ConstraintKind::RotationControl;
    constraint.node_a = base;
    constraint.node_b = target;
    constraint.axis = axis;
    constraint.control = control;
    return constraint;
}

// Ball joint. `derive_offset` is left at its default (true) like every other factory, but the kind
// ignores it: the low-level Model::AddRigidJoint6DOFsTo3DOFs always derives X0 from the reference
// geometry, and there is no offset argument to honour. Keeping the default true makes the stored
// input describe what actually happens.
ConstraintInput ConstraintInput::SphericalJoint(std::size_t base, std::size_t target) noexcept {
    ConstraintInput constraint;
    constraint.kind = ConstraintKind::SphericalJoint;
    constraint.node_a = base;
    constraint.node_b = target;
    return constraint;
}

// Hinge with an applied torque. The axis is passed through untouched -- exactly like
// Model::AddRevoluteJoint(..., double* torque), which neither normalises nor rejects it at build
// time (the core normalises at evaluation and falls back to the normalised reference offset for a
// zero axis). The torque is the initial value of `control`; BeamInterface::SetConstraintControl
// updates the stable slot the core reads through its pointer.
ConstraintInput ConstraintInput::RevoluteJointTorque(std::size_t base, std::size_t target,
                                                     const Vector3& axis,
                                                     double torque) noexcept {
    ConstraintInput constraint;
    constraint.kind = ConstraintKind::RevoluteJointTorque;
    constraint.node_a = base;
    constraint.node_b = target;
    constraint.axis = axis;
    constraint.control = torque;
    return constraint;
}

}  // namespace gebt::api
