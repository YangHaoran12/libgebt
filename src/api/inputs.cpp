// ConstraintInput convenience factories.
//
// They keep a constraint call site to one readable line and keep ConstraintInput an aggregate
// (the header declares them inside the struct without adding a constructor). Every factory leaves
// `derive_offset` at its default `true`, so a joint's X0 is derived from the reference geometry by
// BeamInterface::AddConstraint unless the caller deliberately pins it.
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

}  // namespace gebt::api
