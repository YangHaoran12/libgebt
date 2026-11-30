#pragma once
// Model layer: nodes, beam elements, constraints, and the finalize step that assigns
// global dofs and builds the CSR sparsity pattern. kynema-fmb counterpart: src/model/*,
// src/dof_management/*. Everything here is host-side, plain std::vector.
#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "gebt/math/types.hpp"
#include "gebt/model/sparsity.hpp"

namespace gebt {

// Node as it appears in the model: reference pose plus initial state.
// kynema-fmb src/model/node.hpp:20-32. `s` is the parametric position in [0,1].
struct Node {
    Vec3 x0 = Vec3::Zero();       // reference position
    Quat q0{1., 0., 0., 0.};      // reference orientation (w,x,y,z)
    Vec3 u0 = Vec3::Zero();       // initial displacement
    Quat qu0{1., 0., 0., 0.};     // initial rotational displacement
    Vec6 v0 = Vec6::Zero();       // initial velocity (u_dot, omega)
    Vec6 vd0 = Vec6::Zero();      // initial acceleration
    double s{0.};                 // parametric position inside its element
};

// Axial spring between two nodes: linear stiffness plus an undeformed length.
// kynema-fmb counterpart: elements/springs/spring_element.hpp:12-20.
struct SpringElement {
    std::uint32_t node0{0};
    std::uint32_t node1{0};
    double stiffness{0.};           // k
    double undeformed_length{0.};   // l0
};

// Point mass / rigid body: one node carrying a 6x6 mass matrix in the material frame.
// kynema-fmb counterpart: elements/masses/mass_element.hpp:11-18 (MassElement). Unlike a beam it
// has no quadrature and no section interpolation; the whole element is this matrix, so the mass,
// the centre-of-mass offset (first moment) and the inertia are read out of it at eval time
// (Muu(0,0), eta from Muu(5,1)/Muu(5,0)/Muu(4,0), rho = Muu(3:6,3:6)).
struct MassElement {
    std::uint32_t node{0};       // the single node this body is attached to
    Mat6 M_star = Mat6::Zero();  // mass matrix in the material frame
};

// Section property at a quadrature point (material frame, per unit length).
struct BeamSection {
    double s{0.};                 // location in [0,1] where the user supplied it
    Mat6 M_star = Mat6::Zero();   // mass per unit length  (Zero() is required:
    Mat6 C_star = Mat6::Zero();   // stiffness
};

struct BeamElement {
    std::vector<std::uint32_t> node_ids;              // global node indices
    std::vector<BeamSection> sections;                // user sections, linearly interp'd to qps
    std::vector<std::array<double, 2>> quadrature;    // {xi, weight} on [-1,1]
    std::array<double, 6> mu{0., 0., 0., 0., 0., 0.}; // stiffness-proportional damping
};

enum class ConstraintType : std::uint8_t {
    RigidJoint = 0,   // 6 rows: Phi(0:3) position, Phi(3:6) rotation
    RevoluteJoint,    // 5 rows
    FixedBC,          // 6 rows
    PrescribedBC,     // 6 rows
    RigidJoint6DOFsTo3DOFs,  // 3 rows: spherical joint, position residual only. kynema name is
                              // constraints::ConstraintType::RigidJoint6DOFsTo3DOFs; the 3-DOF
                              // target there only means its rotational dofs do not exist, which a
                              // 6-row constraint never touches here anyway.
    RotationControl   // 6 rows: as RigidJoint but the relative rotation about `axis` is
                      // prescribed by *control instead of being free. A bare revolute joint
                      // leaves the rotation about its own axis undetermined, which makes a
                      // purely static system singular (measured: n=35, rank=34); pinning that
                      // angle is what makes it well posed. kynema uses this for blade pitch
                      // and the yaw bearing (turbine.cpp:419, :474).
};

// Row counts per type; mirrors kynema-fmb constraints/constraint_type.hpp:63-83.
int NumRowsForConstraint(ConstraintType t);

// Constraint residuals. Log is the principal rotation vector of the relative rotation.
//
//   RigidJoint   Phi(0:3) = u_t + X0 - u_b - R_b X0
//                Phi(3:6) = Log(R_t R_b^-1)            6 rows
//   RevoluteJoint  as RigidJoint for rows 0:3, plus 5 rows total (one rotation free)
//   FixedBC      RigidJoint with a virtual frozen base: u_b = 0, R_b = I
//                i.e. Phi = [u_n ; Log(R_n)]            6 rows
//   PrescribedBC as FixedBC but u_b/R_b come from prescribed_u / prescribed_q
//   RotationControl as RigidJoint, but Phi(3:6) = axial(R_t Rc^-1 R_b^-1) where
//                Rc = RotationVectorToQuaternion(axis * control)              6 rows
//
// NOTE the rotations in Phi are the node's RELATIVE rotation (the quaternion stored in
// State::r, i.e. the rotational displacement w.r.t. the reference orientation), not the
// total orientation. This matches kynema-fmb, where node_u(3:7) is passed straight in.
// The reference orientation q0 is part of the geometry, not of the constraint.
struct Constraint {
    ConstraintType type{ConstraintType::FixedBC};
    std::uint32_t base{0};                 // FixedBC/PrescribedBC: the constrained node
    std::uint32_t target{0};               // joints: the second node
    Vec3 offset = Vec3::Zero();            // X0, joint only: target - base at reference
    Vec3 axis = Vec3::UnitX();             // revolute only
    Vec3 prescribed_u = Vec3::Zero();      // PrescribedBC only (relative displacement)
    Quat prescribed_q{1., 0., 0., 0.};     // PrescribedBC only (relative rotation)
    double* control{nullptr};              // optional external signal (revolute torque / prescribed value)
    int row_begin{0};                      // assigned by Finalize()
    // Per-step output, filled by CalculateConstraintOutput. Only revolute joints write here:
    // [0] rotation about the joint axis, [1] angular velocity, [2] angular acceleration.
    // kynema counterpart: constraints.output (constraints.hpp:72).
    // mutable: filled after the solve from the converged state, so it does not change what the
    // model *is*, and writing it must not require a non-const Model.
    mutable std::array<double, 3> output{0., 0., 0.};
};

// Per-node dof bookkeeping produced by Finalize(). dofs are contiguous per node:
// node_freedom_map[i] .. +6, ordered as [tx,ty,tz,rx,ry,rz].
struct DofLayout {
    int n_nodes{0};
    int n_system_dofs{0};   // 6 * n_active_nodes
    int n_constraint_dofs{0}; // m
    int n_dofs{0};          // n_system_dofs + m
    std::vector<int> node_freedom_map;   // size n_nodes
    std::vector<int> active_dofs;        // size n_nodes, always 6 for beam nodes here
};

class Model {
public:
    // Default is weightless, matching kynema's SolutionInput::gravity and every verification
    // case in the suite. (This field used to default to -9.81, which silently added self-weight
    // to static cases that had not asked for it.)
    std::array<double, 3> gravity{0., 0., 0.};

    std::uint32_t AddNode(const Node& node);
    void AddBeamElement(const BeamElement& element);
    std::uint32_t AddMassElement(const MassElement& element);
    std::uint32_t AddSpringElement(const SpringElement& element);
    std::uint32_t AddSpringElement(std::uint32_t node0, std::uint32_t node1, double stiffness,
                                   double undeformed_length);
    int AddConstraint(const Constraint& constraint);

    std::uint32_t AddFixedBC(std::uint32_t node);
    std::uint32_t AddPrescribedBC(std::uint32_t node, const Vec3& u, const Quat& q);
    std::uint32_t AddRigidJoint(std::uint32_t base, std::uint32_t target, const Vec3& offset);
    // Joint offset X0 is the reference position of the target relative to the base,
    //   X0 = x0_target - x0_base,
    // which is what kynema derives in constraints.hpp:286-289. These overloads do the same, so a
    // joint between non-coincident nodes behaves correctly. Pass an explicit offset only when the
    // joint frame differs from the node frames.
    std::uint32_t AddRevoluteJoint(std::uint32_t base, std::uint32_t target, const Vec3& axis,
                                   double* torque = nullptr);
    std::uint32_t AddRevoluteJoint(std::uint32_t base, std::uint32_t target, const Vec3& axis,
                                   const Vec3& offset, double* torque);
    std::uint32_t AddRigidJoint(std::uint32_t base, std::uint32_t target);
    // Spherical joint (3 rows): keeps the two nodes' reference offset but leaves all three
    // rotations free. kynema-fmb AddRigidJoint6DOFsTo3DOFs (model.hpp:605-615,
    // calculate_rigid_joint_3DOF_constraint.hpp:50-83).
    std::uint32_t AddRigidJoint6DOFsTo3DOFs(std::uint32_t base, std::uint32_t target);

    // Pins the relative rotation about `axis` to `angle` radians (read through the pointer each
    // time the residual is evaluated, so a driver can pitch or yaw a joint between steps).
    std::uint32_t AddRotationControl(std::uint32_t base, std::uint32_t target, const Vec3& axis,
                                     const double* control);

    const std::vector<Node>& GetNodes() const { return nodes_; }
    std::vector<Node>& GetNodes() { return nodes_; }
    const std::vector<BeamElement>& GetBeams() const { return beams_; }
    std::vector<BeamElement>& GetBeams() { return beams_; }
    const std::vector<MassElement>& GetMassElements() const { return mass_elements_; }
    const std::vector<SpringElement>& GetSpringElements() const { return spring_elements_; }
    const std::vector<Constraint>& GetConstraints() const { return constraints_; }
    std::vector<Constraint>& GetConstraints() { return constraints_; }

    // Prescribed motion is time-varying by nature; kynema exposes UpdateDisplacement /
    // UpdateViews for exactly this (constraints.hpp:345-360). Without it a prescribed-BC
    // dynamic case cannot move its root after construction.
    void SetPrescribedDisplacement(std::uint32_t constraint_id, const Vec3& u, const Quat& q) {
        if (constraint_id >= constraints_.size())
            throw std::out_of_range("SetPrescribedDisplacement: bad constraint id");
        auto& c = constraints_[constraint_id];
        if (c.type != ConstraintType::PrescribedBC)
            throw std::invalid_argument("SetPrescribedDisplacement: constraint is not prescribed");
        c.prescribed_u = u;
        c.prescribed_q = q;
    }

    // Assigns node dof numbers, constraint rows, and the CSR sparsity pattern.
    // Counterpart of kynema-fmb CreateSolver (model.hpp:40-64). Call once, after all
    // nodes/elements/constraints are added; the model is read-only afterwards.
    const DofLayout& Finalize();

    const DofLayout& Layout() const { return layout_; }
    // CSR pattern built by Finalize(); empty until then.
    const Sparsity& SparsityPattern() const { return sparsity_; }
    bool IsFinalized() const { return finalized_; }

private:
    std::vector<Node> nodes_;
    std::vector<BeamElement> beams_;
    std::vector<MassElement> mass_elements_;
    std::vector<SpringElement> spring_elements_;
    std::vector<Constraint> constraints_;
    DofLayout layout_{};
    Sparsity sparsity_{};
    bool finalized_{false};
};

}  // namespace gebt
