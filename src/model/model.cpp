// Model layer: node/element/constraint bookkeeping and the one-shot Finalize() that numbers
// dofs and rows. kynema-fmb counterpart: src/model/model.hpp (Add* at 481-615),
// src/dof_management/{assemble_node_freedom_allocation_table, compute_node_freedom_map_table}
// and src/constraints/constraints.hpp:175-228 (row_range assignment).
#include "gebt/model/model.hpp"
#include <cstdio>
#include <algorithm>

#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "gebt/math/types.hpp"
#include "gebt/model/sparsity.hpp"

namespace gebt {

namespace detail {

// Defined in src/model/sparsity.cpp. Fills `sparsity` with the block CSR pattern implied by
// `layout`. Precondition: every constraint already carries its final `row_begin`
// (= what Finalize() assigns just before calling this).
void BuildBlockSparsity(const std::vector<BeamElement>& beams,
                        const std::vector<Constraint>& constraints, const DofLayout& layout,
                        Sparsity& sparsity);

}  // namespace detail

namespace {

// Joints tie two nodes together; FixedBC/PrescribedBC constrain exactly one node.
// Mirrors kynema-fmb constraints/constraint_type.hpp:28-37 (GetNumberOfNodes).
bool HasSecondNode(ConstraintType type) {
    return type == ConstraintType::RigidJoint || type == ConstraintType::RevoluteJoint;
}

void RequireNode(std::uint32_t node, std::size_t num_nodes, const char* what) {
    if (static_cast<std::size_t>(node) >= num_nodes) {
        throw std::out_of_range(
            std::string{"gebt::Model: "} + what + " node index " + std::to_string(node) +
            " is out of range (model has " + std::to_string(num_nodes) + " nodes)"
        );
    }
}

}  // namespace

// Row counts per constraint type; mirrors kynema-fmb constraints/constraint_type.hpp:63-83.
int NumRowsForConstraint(ConstraintType t) {
    switch (t) {
        case ConstraintType::RevoluteJoint:
            return 5;  // all but the spin axis is fixed
        case ConstraintType::RigidJoint6DOFsTo3DOFs:
            return 3;  // spherical joint: position only (kynema constraint_type.hpp:63-83)
        case ConstraintType::RigidJoint:
        case ConstraintType::FixedBC:
        case ConstraintType::PrescribedBC:
        case ConstraintType::RotationControl:
            return 6;
    }
    return 0;
}

//--------------------------------------------------------------------------
// Nodes and elements
//--------------------------------------------------------------------------

std::uint32_t Model::AddNode(const Node& node) {
    nodes_.push_back(node);
    return static_cast<std::uint32_t>(nodes_.size() - 1);
}

void Model::AddBeamElement(const BeamElement& element) {
    for (const auto node_id : element.node_ids) {
        RequireNode(node_id, nodes_.size(), "BeamElement");
    }
    beams_.push_back(element);
}

//--------------------------------------------------------------------------
// Constraints
//--------------------------------------------------------------------------

int Model::AddConstraint(const Constraint& constraint) {
    RequireNode(constraint.base, nodes_.size(), "Constraint base");
    if (HasSecondNode(constraint.type)) {
        RequireNode(constraint.target, nodes_.size(), "Constraint target");
    }
    constraints_.push_back(constraint);
    return static_cast<int>(constraints_.size() - 1);
}

std::uint32_t Model::AddFixedBC(std::uint32_t node) {
    Constraint c;
    c.type = ConstraintType::FixedBC;
    // The constrained node goes into `base` (see include/gebt/model/model.hpp:52); `target` is
    // mirrored so kernels written against either field see the same node for 1-node constraints.
    c.base = node;
    c.target = node;
    return static_cast<std::uint32_t>(AddConstraint(c));
}

std::uint32_t Model::AddMassElement(const MassElement& element) {
    RequireNode(element.node, nodes_.size(), "MassElement");
    mass_elements_.push_back(element);
    return static_cast<std::uint32_t>(mass_elements_.size() - 1);
}

std::uint32_t Model::AddSpringElement(const SpringElement& element) {
    RequireNode(element.node0, nodes_.size(), "SpringElement node0");
    RequireNode(element.node1, nodes_.size(), "SpringElement node1");
    spring_elements_.push_back(element);
    return static_cast<std::uint32_t>(spring_elements_.size() - 1);
}

std::uint32_t Model::AddSpringElement(std::uint32_t node0, std::uint32_t node1, double stiffness,
                                      double undeformed_length) {
    SpringElement e;
    e.node0 = node0;
    e.node1 = node1;
    e.stiffness = stiffness;
    e.undeformed_length = undeformed_length;
    return AddSpringElement(e);
}

std::uint32_t Model::AddPrescribedBC(std::uint32_t node, const Vec3& u, const Quat& q) {
    Constraint c;
    c.type = ConstraintType::PrescribedBC;
    c.base = node;
    c.target = node;
    c.prescribed_u = u;
    c.prescribed_q = q;
    return static_cast<std::uint32_t>(AddConstraint(c));
}

std::uint32_t Model::AddRigidJoint6DOFsTo3DOFs(std::uint32_t base, std::uint32_t target) {
    RequireNode(base, nodes_.size(), "RigidJoint6DOFsTo3DOFs base");
    RequireNode(target, nodes_.size(), "RigidJoint6DOFsTo3DOFs target");
    Constraint c;
    c.type = ConstraintType::RigidJoint6DOFsTo3DOFs;
    c.base = base;
    c.target = target;
    // Same X0 convention as the other joints: target reference position minus base's.
    c.offset = nodes_[target].x0 - nodes_[base].x0;
    return static_cast<std::uint32_t>(AddConstraint(c));
}

std::uint32_t Model::AddRigidJoint(std::uint32_t base, std::uint32_t target, const Vec3& offset) {
    Constraint c;
    c.type = ConstraintType::RigidJoint;
    c.base = base;
    c.target = target;
    c.offset = offset;
    return static_cast<std::uint32_t>(AddConstraint(c));
}

std::uint32_t Model::AddRevoluteJoint(std::uint32_t base, std::uint32_t target, const Vec3& axis,
                                      double* torque) {
    // Derive X0 from the reference configuration, like kynema constraints.hpp:286-289.
    // Leaving it zero (the previous behaviour) silently required the two nodes to be
    // coincident and made the hinge wrong for any other arrangement.
    RequireNode(base, nodes_.size(), "RevoluteJoint base");
    RequireNode(target, nodes_.size(), "RevoluteJoint target");
    return AddRevoluteJoint(base, target, axis, nodes_[target].x0 - nodes_[base].x0, torque);
}

std::uint32_t Model::AddRevoluteJoint(std::uint32_t base, std::uint32_t target, const Vec3& axis,
                                      const Vec3& offset, double* torque) {
    Constraint c;
    c.type = ConstraintType::RevoluteJoint;
    c.base = base;
    c.target = target;
    c.axis = axis;
    c.offset = offset;
    c.control = torque;
    return static_cast<std::uint32_t>(AddConstraint(c));
}

std::uint32_t Model::AddRotationControl(std::uint32_t base, std::uint32_t target,
                                        const Vec3& axis, const double* control) {
    // Same as a rigid joint except that the rotation about `axis` is pinned to *control rather
    // than being free (kynema constraints/calculate_rotation_control_constraint.hpp:97-104).
    RequireNode(base, nodes_.size(), "RotationControl base");
    RequireNode(target, nodes_.size(), "RotationControl target");
    Constraint c;
    c.type = ConstraintType::RotationControl;
    c.base = base;
    c.target = target;
    c.axis = axis;
    c.offset = nodes_[target].x0 - nodes_[base].x0;
    c.control = const_cast<double*>(control);
    return static_cast<std::uint32_t>(AddConstraint(c));
}

std::uint32_t Model::AddRigidJoint(std::uint32_t base, std::uint32_t target) {
    RequireNode(base, nodes_.size(), "RigidJoint base");
    RequireNode(target, nodes_.size(), "RigidJoint target");
    return AddRigidJoint(base, target, nodes_[target].x0 - nodes_[base].x0);
}

//--------------------------------------------------------------------------
// Finalize
//--------------------------------------------------------------------------

const DofLayout& Model::Finalize() {
    if (finalized_) {
        return layout_;
    }

    // 1) Node dofs: one contiguous 6-dof block per node (kynema-fmb
    //    compute_node_freedom_map_table.hpp is the exclusive scan this reproduces; every beam
    //    node carries AllComponents so active_dofs is 6 across the board).
    layout_.n_nodes = static_cast<int>(nodes_.size());
    layout_.node_freedom_map.assign(static_cast<std::size_t>(layout_.n_nodes), 0);
    layout_.active_dofs.assign(static_cast<std::size_t>(layout_.n_nodes), kDofsPerNode);
    int next_dof = 0;
    for (int node = 0; node < layout_.n_nodes; ++node) {
        layout_.node_freedom_map[node] = next_dof;
        next_dof += kDofsPerNode;
    }
    layout_.n_system_dofs = next_dof;

    // 2) Constraint rows follow the system dofs, in model order. Mirrors kynema-fmb
    //    constraints.hpp:224-228 (row_range + NumRowsForConstraint).
    int next_row = layout_.n_system_dofs;
    for (auto& constraint : constraints_) {
        constraint.row_begin = next_row;
        next_row += NumRowsForConstraint(constraint.type);
    }
    layout_.n_constraint_dofs = next_row - layout_.n_system_dofs;
    layout_.n_dofs = next_row;

    // 3) Block CSR pattern.
    detail::BuildBlockSparsity(beams_, constraints_, layout_, sparsity_);

    // 4) Idempotent: further calls return the layout built above.
    // Structural warning, not an error: a revolute joint whose spin angle nothing determines
    // leaves the stiffness matrix singular, so a static solve has no unique answer. kynema
    // exposes AddRotationControl for exactly this. Report it here, once, at model build time,
    // rather than trying to guess from the factorisation later: the numerical test is unreliable
    // because LU happily returns a solution for a rank-deficient matrix.
    for (const auto& c : constraints_) {
        if (c.type != ConstraintType::RevoluteJoint) continue;
        const bool pinned = std::any_of(
            constraints_.begin(), constraints_.end(), [&](const Constraint& o) {
                return o.type == ConstraintType::RotationControl && o.base == c.base &&
                       o.target == c.target;
            });
        if (!pinned) {
            std::fprintf(stderr,
                         "libgebt: warning: revolute joint between nodes %u and %u has no "
                         "RotationControl, so the rotation about its axis is undetermined. A "
                         "dynamic solve still works because inertia supplies the missing "
                         "stiffness; a static solve of this model has no unique solution. Add "
                         "Model::AddRotationControl(base=%u, target=%u, axis, &angle) to pin it.\n",
                         c.base, c.target, c.base, c.target);
        }
    }

    finalized_ = true;
    return layout_;
}

}  // namespace gebt
