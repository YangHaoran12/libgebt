#pragma once
// POD input structs: the first tier of the three-tier pattern.
//
// kynema-fmb counterpart: src/interfaces/components/{beam_input.hpp,solution_input.hpp} plus the
// constraint arguments of model/model.hpp:481-560. Every struct here is an AGGREGATE with no
// behaviour, no ownership, no Eigen (see types.hpp for the POD-at-the-boundary rule), so a driver
// can fill it from code, from YAML, or across a C ABI, and hand it to a builder.
//
// Lifecycle: value semantics. Construct -> let a builder fill it -> builder consumes it. The
// struct never outlives the Build() call and holds no reference to anything.
#include <array>
#include <cstddef>
#include <vector>

#include "gebt/api/types.hpp"

namespace gebt::api {

//------------------------------------------------------------------------------
// Beam geometry and cross-section
//------------------------------------------------------------------------------

/// Quadrature rule. GaussLobatto includes the end points, GaussLegendre does not.
/// kynema-fmb counterpart: BeamInput::QuadratureRule (beam_input.hpp:86-89).
enum class QuadratureRule : std::uint8_t {
    GaussLegendre,
    GaussLobatto
};

/// How the quadrature is laid out relative to the user's sections.
/// Segmented puts quadrature points between consecutive user sections, preserving each supplied
/// section location exactly; WholeBeam lays one rule across the whole beam.
/// kynema-fmb counterpart: BeamInput::QuadratureStyle (beam_input.hpp:91-94).
enum class QuadratureStyle : std::uint8_t {
    Segmented,
    WholeBeam
};

/// One reference-axis keypoint. The caller gives sparse keypoints; the BUILDER fits them onto the
/// element's GLL basis and derives each node's reference orientation from the fitted tangent
/// (trap 1 in docs/archive/api_design.md). The caller never places a node.
/// kynema-fmb counterpart: BeamBuilder::AddRefAxisPoint (beam_builder.hpp:96-99).
struct RefAxisPointInput {
    /// Parametric location in [0, 1], non-decreasing across the list, first 0, last 1.
    double s{0.};

    /// Global coordinates (x, y, z) of the reference axis at s. Metres.
    Vector3 position{0., 0., 0.};
};

/// Reference twist about the material 1-axis (the beam tangent) at parametric location s.
/// Radians, right-handed about the tangent.
///
/// WHERE THIS IS APPLIED, and why there is no option for it: the twist rotates the SECTION
/// matrices (M-star, C-star) via R C R^T at EVERY refined section actually used for integration. It is never
/// added to the node reference orientation q0, and the two end sections are never rotated and then
/// interpolated. R(t) C R(t)^T is not linear in t, so interpolating pre-rotated end matrices is
/// wrong by 1e-2 relative at 45 deg (measured on the twisted verification case; see docs). kynema
/// passes twist = 0 to TangentTwistToQuaternion (beam.cpp:119) and rotates the section matrices instead
/// (beam.cpp:254-255, and per refined section at beam.cpp:305,321,379,442).
/// kynema-fmb counterpart: BeamBuilder::AddRefAxisTwist (beam_builder.hpp:111).
struct RefAxisTwistInput {
    /// Parametric location in [0, 1], strictly ascending across the list.
    double s{0.};

    /// Twist about the material 1-axis at s. Radians.
    double twist{0.};
};

/// One user section: material-frame 6x6 mass per unit length (M*) and stiffness (C*) at s, in the
/// [axial, shear1, shear2, bend1, bend2, torsion] ordering (types.hpp).
///
/// Only the end sections are REQUIRED. The builder interpolates linearly between supplied sections
/// and, if the twist varies, re-rotates each interpolated matrix at its own location -- the caller
/// must not pre-rotate.
/// kynema-fmb counterpart: components::Section (beam_input.hpp:34-59).
struct SectionInput {
    /// Parametric location in [0, 1]. Must be within [0, 1]; kynema validates this in the Section
    /// constructor (beam_input.hpp:55-57).
    double s{0.};

    /// Sectional mass matrix M*, 6x6, per unit length.
    Matrix6 mass{};

    /// Sectional stiffness matrix C*, 6x6.
    Matrix6 stiffness{};
};

/// Root boundary condition and initial motion.
///
/// NOTE ON THE DEFAULT, which is easy to get wrong when porting: `prescribe == false` means the
/// root is NOT constrained at all (free-free), matching kynema's `prescribe_root_motion{false}`
/// (beam_input.hpp:68). A clamped root is `prescribe == true` with an identity displacement --
/// which is exactly what kynema's own rollup verification does (`PrescribedRootMotion(true)`, no
/// displacement set). BeamBuilder::FixRoot() is the one-call spelling of that.
/// kynema-fmb counterpart: components::Root (beam_input.hpp:66-78).
struct RootInput {
    /// true  -> add a PrescribedBC at the root node (6 constraint rows, enforced motion)
    /// false -> add no constraint; the beam is free-free
    bool prescribe{false};

    /// Initial/reference position and orientation of the whole beam: translate+rotate the fitted
    /// reference line in space, applied AFTER the fit. [x, y, z, qw, qx, qy, qz].
    ///
    /// IGNORED in explicit geometry mode (BeamInput::nodes non-empty): those nodes are already in
    /// global coordinates, so there is no fitted line to place.
    Pose position{0., 0., 0., 1., 0., 0., 0.};

    /// Initial translational/rotational velocity [vx, vy, vz, wx, wy, wz].
    /// IGNORED in explicit geometry mode: each node carries its own v0.
    Vector6 velocity{0., 0., 0., 0., 0., 0.};

    /// Initial translational/rotational acceleration [ax, ay, az, alpha_x, alpha_y, alpha_z].
    /// IGNORED in explicit geometry mode: each node carries its own vd0.
    Vector6 acceleration{0., 0., 0., 0., 0., 0.};

    /// Prescribed root displacement used when `prescribe` is true. Identity == clamped.
    ///
    /// Still meaningful in explicit geometry mode, where it applies to the FIRST explicit node.
    Pose prescribed_displacement{0., 0., 0., 1., 0., 0., 0.};

    /// WHETHER `velocity` ALSO SETS THE INITIAL ACCELERATION of the rigid-body field.
    ///
    /// Every node of a body placed in space gets the velocity/acceleration of a rigid body turning
    /// about the root, with r = (x0 + u0) - root_location:
    ///
    ///   velocity_sets_acceleration == true  (DEFAULT, unchanged v1.0 behaviour)
    ///       v0  = velocity + omega x r
    ///       vd0 = acceleration + alpha x r + omega x (omega x r)     <- includes the centripetal term
    ///
    ///   velocity_sets_acceleration == false
    ///       v0  = velocity + omega x r                               <- unchanged
    ///       vd0 = acceleration + alpha x r                           <- NO centripetal term
    ///
    /// WHY THIS FLAG EXISTS: the reference implementation's tests sometimes set ONLY a root
    /// velocity (kynema's `SetRootVelocity`) and leave the root acceleration at zero, then expect
    /// every node's initial acceleration to be zero as well. The rigid-body field would otherwise
    /// inject omega x (omega x r), which is a different initial condition and shows up in the first
    /// step's dynamics. `false` reproduces "only the velocity was given"; `SetRootAcceleration`
    /// still adds the tangential alpha x r term, and with the default acceleration == 0 the whole
    /// vd0 is exactly zero.
    bool velocity_sets_acceleration{true};
};

//------------------------------------------------------------------------------
// Nodes: standalone nodes (v1.1) and explicit beam nodes (v1.3)
//------------------------------------------------------------------------------

/// One node: a STANDALONE node (InterfaceBuilder::AddNode) or one node of an explicitly
/// discretised beam (BeamInput::nodes, v1.3).
///
/// AS A STANDALONE NODE it belongs to no beam element. It is the node-side half of the
/// mass/spring/rotation-control features, and it is also useful on its own for a hub node, a
/// support point, or an extra node a constraint is attached to.
///
/// NUMBERING: standalone nodes are numbered FIRST, in the order InterfaceBuilder::AddNode was
/// called, i.e. 0 .. NodeCount()-1; the beam nodes follow in body order. InterfaceBuilder::AddNode
/// returns that final id at call time, so an id can be stored and used before Build() runs.
/// Each standalone node costs a full 6 dofs (all components active), like a beam node.
///
/// The initial motion is given PER NODE, not as a rigid-body field: unlike a beam root there is no
/// implied rotation about a common point, so v0/vd0 are stored verbatim.
///
/// AS AN EXPLICIT BEAM NODE (BeamInput::nodes non-empty) every field is used verbatim, including
/// `s`, and the builder performs no fit: the caller has already decided where the nodes are, how
/// they are oriented, and which parametric location each one carries.
///
/// LAYOUT: this struct is exactly the C ABI's `gebt_node_input` (216 B, offsets x0 0 / u0 56 /
/// v0 112 / vd0 160 / s 208). The `s` field was appended in v1.3 for that reason -- the C record
/// always had it, and a C caller could hand a gebt_node_input straight to the explicit geometry
/// path with no translation of the motion half.
struct NodeInput {
    /// Reference pose [x, y, z, qw, qx, qy, qz]. Default-constructed is all-zero, which the
    /// conversion treats as the identity quaternion (types.hpp: [w, x, y, z], scalar first).
    Pose x0{};

    /// Initial displacement/rotation relative to x0: [ux, uy, uz, qw, qx, qy, qz].
    Pose u0{};

    /// Initial velocity [vx, vy, vz, wx, wy, wz], global frame.
    Vector6 v0{};

    /// Initial acceleration [ax, ay, az, alpha_x, alpha_y, alpha_z], global frame.
    Vector6 vd0{};

    /// Parametric location inside the beam element, in [0, 1] (the element coordinate is
    /// xi = 2 s - 1). This is gebt::Node::s (model/model.hpp:24) and what
    /// elements::Beams::Build turns into the Lagrange basis of the element
    /// (src/elements/beams.cpp: "node_xi[i] = 2. * nodes[...].s - 1.").
    ///
    /// USED ONLY in explicit-geometry mode (BeamInput::nodes): it must be non-decreasing across
    /// that list (equal neighbours are accepted; the usual case is s = 0.5 * (xi + 1) for an
    /// element's own nodes). It also feeds BodyData::node_xi, so BeamInterface::NodeAt and
    /// SetLoad(s) agree with the geometry the caller supplied.
    ///
    /// IGNORED by InterfaceBuilder::AddNode: a standalone node belongs to no element, so it has no
    /// parametric location and is stored with s = 0.
    double s{0.};
};

/// Everything needed to build one beam body. The builder consumes this; the interface keeps a copy
/// for introspection (BeamInterface::GetBeamInput).
/// kynema-fmb counterpart: components::BeamInput (beam_input.hpp:85-119).
struct BeamInput {
    /// Reference-axis keypoints. At least two are required (kynema beam.cpp:66). More than
    /// kMaxGeometryPoints are truncated to that count, as kynema does (beam.cpp:89).
    std::vector<RefAxisPointInput> ref_axis{};

    /// Reference twist distribution. Empty == zero twist everywhere, which is the common case;
    /// there is deliberately no need to add two zero-twist keypoints (kynema's tests do that
    /// redundantly, e.g. static_isotropic_beam_rollup.cpp "No twist along beam reference axis").
    std::vector<RefAxisTwistInput> twist{};

    /// Sectional properties. At least one is required (kynema beam.cpp:72); two (s = 0 and
    /// s = 1) are the usual case and the builder interpolates between them.
    std::vector<SectionInput> sections{};

    /// Spectral element order p -> p + 1 nodes at the GLL points of order p.
    /// kynema beam.cpp:74 requires >= 1.
    std::size_t element_order{10};

    /// Quadrature rule for the element integrals.
    QuadratureRule quadrature_rule{QuadratureRule::GaussLobatto};

    /// Quadrature layout relative to the user sections.
    QuadratureStyle quadrature_style{QuadratureStyle::Segmented};

    /// Extra quadrature points inserted between consecutive user sections.
    /// kynema-fmb counterpart: BeamInput::section_refinement (beam_input.hpp:106).
    std::size_t section_refinement{0};

    /// Stiffness-proportional damping coefficients mu, 6 components.
    /// kynema-fmb counterpart: BeamInput::mu (beam_input.hpp:118).
    Vector6 damping{0., 0., 0., 0., 0., 0.};

    /// Root boundary condition and initial motion.
    RootInput root{};

    //---- explicit geometry (v1.3) ---------------------------------------------------------------
    //
    // THE SECOND ENTRY POINT. By default a beam is described by SPARSE reference-axis keypoints
    // and sections, and the BUILDER discretises it: it fits the line onto the GLL basis, derives
    // q0 from the fitted tangent, refines the sections and generates the quadrature. That is the
    // right contract for a caller who thinks in "a beam from here to there".
    //
    // An upper layer (Python/Julia) that has ALREADY discretised the beam -- typically because it
    // read a YAML deck or an external tool's output and computed the final nodes, sections and
    // quadrature itself -- must be able to hand that discretisation over without the library
    // re-deriving (and thereby changing) it. Setting `nodes` non-empty switches the beam to
    // EXPLICIT GEOMETRY MODE:
    //
    //   * the nodes are used exactly as given (x0/u0/v0/vd0/s); no reference-line fit, no tangent,
    //     no placement in space, and therefore no rigid-body velocity/acceleration field either;
    //   * `quadrature` is used exactly as given; no GL/GLL generator runs;
    //   * `sections` are used as given, with NO refinement and NO interpolation onto a denser
    //     section grid: only the reference twist (if any) still rotates each supplied matrix at
    //     its own s, because that rotation is a property of the section frame, not of the
    //     discretisation;
    //   * `element_order`, `ref_axis`, `quadrature_rule`, `quadrature_style` and
    //     `section_refinement` are IGNORED (they describe the fitted path);
    //   * RootInput::prescribe still applies to the FIRST explicit node (a PrescribedBC with
    //     RootInput::prescribed_displacement), exactly as in fitted mode. RootInput::position,
    //     RootInput::velocity and RootInput::acceleration are IGNORED, because the nodes already
    //     carry global coordinates and their own initial motion.
    //
    // The facade does not parse YAML and has no notion of what a YAML deck is; this is the seam
    // where that translation happens, on the caller's side of the boundary.
    //
    // Validation (std::invalid_argument at Build()): at least two nodes, non-empty quadrature with
    // every xi in [-1, 1], at least one section, node s non-decreasing, and no NaN/Inf anywhere in
    // a node.

    /// Explicit node list. NON-EMPTY => explicit geometry mode (see the block comment above).
    /// Empty (the default) => the fitted path, using `ref_axis`.
    std::vector<NodeInput> nodes{};

    /// Explicit quadrature points {xi in [-1, 1], weight}. Required in explicit geometry mode;
    /// ignored in the default (fitted) mode. The order of the points is preserved verbatim.
    std::vector<std::array<double, 2>> quadrature{};
};

//------------------------------------------------------------------------------
// Solver control
//------------------------------------------------------------------------------

/// Solver configuration. Becomes gebt::StepParameters at Build() time.
/// kynema-fmb counterpart: components::SolutionInput (solution_input.hpp:13-47) PLUS the static
/// load-stepping knobs, which kynema keeps separately in StepParameters (step_parameters.hpp:29).
struct SolutionInput {
    /// true -> generalized-alpha dynamic solve; false -> static (quasi-static) solve.
    bool dynamic{true};

    /// Time step size. Metres... seconds. Must be > 0.
    /// kynema defaults 0.01 (solution_input.hpp:21).
    double time_step{0.01};

    /// Generalized-alpha numerical damping, rho_inf in [0, 1]: 1 = no numerical damping,
    /// 0 = maximum high-frequency dissipation. kynema defaults 0.0 (solution_input.hpp:24).
    /// Irrelevant for a static solve but still validated.
    double rho_inf{0.0};

    /// Maximum number of Newton iterations per step. kynema defaults 5
    /// (solution_input.hpp:27); libgebt's own verification cases use 15, so 10 is the compromise
    /// default here.
    std::size_t max_iter{10};

    /// Absolute convergence tolerance. kynema defaults 1e-5 (solution_input.hpp:30).
    double atol{1e-5};

    /// Relative convergence tolerance. kynema defaults 1e-3 (solution_input.hpp:33).
    double rtol{1e-3};

    /// STATIC SOLVE ONLY. Maximum number of load-factor attempts before giving up.
    ///
    /// This is the knob libgebt is currently missing (README limitation 4). With it, BeamInterface
    /// ::Step() reproduces kynema's rollback-and-bisect (src/step/step.hpp:167-205): keep a baseline
    /// copy of the external loads, start at load factor 1.0, and on non-convergence restore the last
    /// converged state and bisect the factor between the last converged lower bound and the failed
    /// upper bound. On success at a reduced factor it jumps straight back to 1.0 rather than
    /// creeping upward -- that is what makes it cheap (the curved case needs 5 solves, not 20).
    ///
    /// Must be >= 1; 1 means "one attempt at full load, no retries" (the current libgebt
    /// behaviour). kynema's default is 20 (step_parameters.hpp, num_retries = 20).
    std::size_t static_load_retries{20};

    /// Gravity vector, m/s^2. Defaults to weightless, matching kynema's
    /// SolutionInput::gravity (solution_input.hpp:15) and gebt::Model::gravity
    /// (model/model.hpp:92).
    ///
    /// The facade ASSIGNS this into Model::gravity at Build() rather than leaving the core default
    /// in place, so the analysis configuration is described in exactly one place (the SolutionInput)
    /// and a caller cannot end up with gravity coming from a different object than the one they
    /// configured. That matters because self-weight is invisible in a static result unless you think
    /// to look for it.
    Vector3 gravity{0., 0., 0.};
};

//------------------------------------------------------------------------------
// Constraints
//------------------------------------------------------------------------------

/// Which constraint to place. Values 0..4 mirror gebt::ConstraintType (model/model.hpp:41-46)
/// one-for-one; 5 and 6 are facade-level kinds that map onto a core ConstraintType plus an
/// application detail (5 -> RigidJoint6DOFsTo3DOFs, 6 -> RevoluteJoint with a torque signal).
/// Existing values are never renumbered; new kinds are appended so a stored value keeps its
/// meaning (v1.1 callers that stored 0..4 are unaffected).
enum class ConstraintKind : std::uint8_t {
    Fixed,          ///< 0: 6 rows: clamp one node  (ConstraintType::FixedBC)
    Prescribed,     ///< 1: 6 rows: drive one node  (ConstraintType::PrescribedBC)
    RigidJoint,     ///< 2: 6 rows: weld two nodes  (ConstraintType::RigidJoint)
    RevoluteJoint,  ///< 3: 5 rows: hinge two nodes (ConstraintType::RevoluteJoint)
    RotationControl,  ///< 4: 6 rows: as RigidJoint, but the relative rotation about `axis` is
                      ///< driven by ConstraintInput::control (ConstraintType::RotationControl).
                      ///< This is what pins the otherwise-undetermined spin of a revolute joint,
                      ///< and what makes a static revolute model well posed; kynema uses it for
                      ///< blade pitch and the yaw bearing (turbine.cpp:419, :474).
    SphericalJoint,   ///< 5: 3 rows: ball joint -- keep the two node POSITIONS together and leave
                      ///< all three rotations free (ConstraintType::RigidJoint6DOFsTo3DOFs;
                      ///< kynema model.hpp:605-615). X0 is always derived, see
                      ///< ConstraintInput::derive_offset.
    RevoluteJointTorque  ///< 6: 5 rows: a hinge like RevoluteJoint, plus an applied torque read
                          ///< from ConstraintInput::control on every residual evaluation
                          ///< (Model::AddRevoluteJoint's `double* torque` argument). The torque
                          ///< acts about the hinge axis, on the TARGET node
                          ///< (solver/assembler.cpp:146-160, kynema
                          ///< calculate_revolute_joint_force.hpp:40-45). Update it between steps
                          ///< with BeamInterface::SetConstraintControl.
};

/// A constraint, described by NODE INDICES.
///
/// Why node indices and not (body, s): a constraint's two nodes must already exist, and node
/// numbering only exists after the builder has placed and numbered the nodes. Constraints are
/// therefore declared on the BeamInterface after Build() and before the first Step(). To name the
/// nodes without hard-coding the numbering, use BeamInterface::RootNode / TipNode / NodeAt /
/// NodesOfBody.
///
/// THE X0 OFFSET IS DERIVED FOR YOU by default. For a joint, the reference offset X0 entering
/// Phi = u_t + X0 - u_b - R_b X0 is the reference gap between the two nodes, not a number the
/// caller should be computing by hand. kynema derives it automatically
/// (constraints/constraints.hpp:286-289: x0 = target.x0 - base.x0), and the core now does the same
/// (model/model.hpp:101-110). ConstraintInput::derive_offset keeps that the default at the api
/// level too, so the facade's behaviour does not depend on which core overload gets picked. Set
/// `derive_offset = false` only if you deliberately want a different X0. SphericalJoint is the one
/// exception: the core always derives its X0 (there is no offset argument to override), so the
/// flag is ignored for that kind.
struct ConstraintInput {
    /// Which constraint.
    ConstraintKind kind{ConstraintKind::Fixed};

    /// The constrained node (Fixed/Prescribed), or the BASE node of a joint.
    std::size_t node_a{0};

    /// The TARGET node of a joint. Ignored for Fixed/Prescribed.
    std::size_t node_b{0};

    /// Joint reference offset X0, in the global frame. While `derive_offset` is true this field is
    /// ignored and X0 is computed from the reference node positions; set `derive_offset = false`
    /// to pin it by hand.
    Vector3 offset{0., 0., 0.};

    /// true (default) -> derive X0 from the reference geometry, kynema-style
    /// (constraints/constraints.hpp:286-289). false -> use `offset` verbatim.
    bool derive_offset{true};

    /// RevoluteJoint / RevoluteJointTorque only: the hinge axis, in the base node's reference
    /// frame. Need not be normalised. Like the low-level Model::AddRevoluteJoint /
    /// Model::AddRotationControl, a zero axis is not rejected here at build time: the core
    /// normalises it at evaluation and, for a revolute joint, falls back to the normalised
    /// reference offset when the axis is exactly zero (solver/constraints.cpp:60-65). Only a zero
    /// axis AND a zero offset leaves the hinge with no direction, and that throws
    /// std::invalid_argument when the residual is first evaluated.
    Vector3 axis{1., 0., 0.};

    /// Prescribed only: enforced relative displacement at node_a.
    Vector3 prescribed_u{0., 0., 0.};

    /// Prescribed only: enforced relative rotation at node_a, [w, x, y, z].
    Quaternion prescribed_q{1., 0., 0., 0.};

    /// RotationControl / RevoluteJointTorque only: the drive signal.
    ///
    ///   RotationControl     -> the commanded angle, in RADIANS, of the relative rotation about
    ///                          `axis` (base -> target).
    ///   RevoluteJointTorque -> the applied torque, in N m, about `axis`, written into the TARGET
    ///                          node's rotational residual (solver/assembler.cpp:146-160).
    ///
    /// This is the initial value; BeamInterface::SetConstraintControl updates it between steps.
    /// The core reads it through a pointer on every residual evaluation, so changing it does not
    /// require rebuilding the model. `derive_offset` has the same meaning as for the joints
    /// (below). For RotationControl the axis is normalised by the constraint itself, exactly like
    /// the low-level Model::AddRotationControl; for RevoluteJointTorque the axis semantics are the
    /// low-level Model::AddRevoluteJoint's (normalised at evaluation, zero axis falls back to the
    /// normalised reference offset).
    double control{0.};

    // Convenience factories: they keep the constraint call sites to one readable line and keep
    // ConstraintInput an aggregate (no constructors).
    /// Clamp `node`.
    static ConstraintInput Fixed(std::size_t node) noexcept;
    /// Drive `node` to the given relative displacement/rotation.
    static ConstraintInput Prescribed(std::size_t node, const Pose& u) noexcept;
    /// Weld base to target. offset is derived from the reference geometry.
    static ConstraintInput RigidJoint(std::size_t base, std::size_t target) noexcept;
    /// Hinge base to target about `axis` (in the base node's reference frame).
    static ConstraintInput RevoluteJoint(std::size_t base, std::size_t target,
                                         const Vector3& axis) noexcept;
    /// Pin the relative rotation about `axis` to `control` radians. The X0 offset is derived from
    /// the reference geometry unless `derive_offset` is cleared afterwards, like the joints.
    static ConstraintInput RotationControl(std::size_t base, std::size_t target,
                                           const Vector3& axis, double control = 0.) noexcept;
    /// Ball joint base -> target: 3 position rows, all three rotations free.
    ///
    /// The X0 offset is ALWAYS derived (Model::AddRigidJoint6DOFsTo3DOFs has no offset argument and
    /// computes target.x0 - base.x0 itself), so `derive_offset` is ignored for this kind -- there is
    /// no equivalent of a hand-pinned joint frame to expose.
    static ConstraintInput SphericalJoint(std::size_t base, std::size_t target) noexcept;
    /// Hinge base -> target about `axis`, with an applied torque that the solver reads from
    /// `control` on every step (5 constraint rows, torque on the target node).
    ///
    /// Same axis semantics as the low-level Model::AddRevoluteJoint(..., double* torque): the axis
    /// is normalised at evaluation, and a zero axis falls back to the normalised reference offset.
    /// The X0 offset is derived from the reference geometry unless `derive_offset` is cleared, as
    /// with the other joints. Drive the torque between steps with
    /// BeamInterface::SetConstraintControl.
    static ConstraintInput RevoluteJointTorque(std::size_t base, std::size_t target,
                                               const Vector3& axis,
                                               double torque = 0.) noexcept;
};

//------------------------------------------------------------------------------
// Aerodynamics: DELIBERATELY ABSENT
//------------------------------------------------------------------------------
//
// There is no AeroInput in this header, and no AeroBuilder or aero entry point on the interface.
// This is a decision, not an omission.
//
// libgebt has no aerodynamics module: src/aero/ is an empty directory and README lists
// "Aerodynamics module" under "Not yet implemented". kynema's aero layer is not a data struct
// that could be declared cheaply -- it is src/interfaces/components/aerodynamics.hpp (372 lines,
// AerodynamicBody + Aerodynamics) plus aerodynamics.cpp, implementing motion interpolation from
// beam nodes to aerodynamic sections, quaternion interpolation, aerodynamic-centre offsets,
// angle-of-attack and polar interpolation, per-section width (delta_s) computation, and a load
// path that accumulates into the state forces. Declaring an AeroInput with none of that behind it
// would let a caller fill in a chord, a twist, and a polar table, receive no error, and get a
// simulation with no aerodynamic force at all. Silent no-ops are the failure mode this design is
// trying to eliminate, so an AeroInput is not declared until there is an implementation to honour
// it.
//
// When the aero module lands, it attaches exactly where kynema puts it and needs no redesign of
// this layer: an AeroInput struct beside BeamInput, an AeroBuilder with the fluent setters
// (EnableAero / SetAirfoilSections / SetInflow), a reference from SolutionInput or the
// InterfaceBuilder, and a SetInflow()/GetAeroLoads() pair on BeamInterface mirroring kynema's
// Aerodynamics::SetInflowFromVector and AerodynamicBody::AddNodalLoadsToState
// (aerodynamics.hpp:307,326).

}  // namespace gebt::api
