#pragma once
// Builders: the second tier of the three-tier pattern.
//
// kynema-fmb counterparts:
//   src/interfaces/components/beam_builder.hpp       BeamBuilder, 14 fluent setters
//   src/interfaces/components/solution_builder.hpp   SolutionBuilder, 8 fluent setters
//   src/interfaces/blade/blade_interface_builder.hpp BladeInterfaceBuilder: Solution()/Blade()/
//                                                    Outputs() + Build()
//
// Idioms copied verbatim from kynema, because they are what makes the layer pleasant:
//   * every setter returns a reference to the builder, so calls chain in one statement
//     (beam_builder.hpp:36,46,62,72,79,87 "A reference to this BeamBuilder");
//   * [[nodiscard]] on every getter and on Build() (beam_builder.hpp:168,175;
//     blade_interface_builder.hpp:29,36,43,49);
//   * the builder OWNS its *Input by value and exposes it read-only via Input()
//     (beam_builder.hpp:168,178 `BeamInput input;`), so Build() is a pure function of the builder;
//   * Build() is const and returns the interface by value (blade_interface_builder.hpp:49).
//
// WHAT THESE BUILDERS ADD OVER KYNEMA -- the three traps from the design notes
// (docs/archive/api_design.md; current status in docs/abi_overview.md):
//   TRAP 1  reference-line fitting. kynema fits the keypoints onto the GLL basis and derives each
//           node's q0 from the fitted tangent (beam.cpp:86-125). libgebt's Beams::Build takes
//           node positions and orientations as given, so today every caller hand-places 15 nodes
//           and hand-computes 15 tangents (tests/curved_bending.cpp:118-196 is 79 lines of it).
//           AddRefAxisPoint() + Build() do it here.
//   TRAP 2  reference twist. Applied to the SECTION matrices, re-evaluated at every refined
//           section. AddRefAxisTwist() takes the twist; the builder does the rotation. No caller
//           ever writes RotateMatrix6.
//   TRAP 3  static load bisection. Not here -- it lives in BeamInterface::Step(), driven by
//           SolutionInput::static_load_retries.
#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "gebt/api/inputs.hpp"
#include "gebt/api/types.hpp"

namespace gebt::api {

class BeamInterface;

}  // namespace gebt::api

namespace gebt {
struct StepParameters;  // gebt/state/integrator.hpp; forward-declared to keep this header
                        // Eigen-free and free of the solver layer.
}  // namespace gebt

namespace gebt::api {

//------------------------------------------------------------------------------
// BeamBuilder
//------------------------------------------------------------------------------
/**
 * @brief Fluent builder for one beam body's BeamInput.
 *
 * Every setter returns *this so calls chain. The builder owns its BeamInput by value; Input()
 * exposes it read-only and Build() consumes it. Nothing is validated until Build() (except cheap
 * range checks that kynema also does eagerly in its setters, e.g. solution_builder.cpp:38), so
 * partially configured builders are legal to hold.
 *
 * The reference-axis and section lists are independent: supplying two reference-axis keypoints and
 * two sections is the normal case (see all six libgebt verification cases), and the builder
 * interpolates both onto the element's quadrature points.
 */
class BeamBuilder {
public:
    //---- element discretisation ----------------------------------------------------------------

    /**
     * @brief Sets the spectral element order (number of nodes = element_order + 1).
     * @throws std::invalid_argument at Build() if 0 (kynema beam.cpp:74).
     */
    BeamBuilder& SetElementOrder(std::size_t element_order);

    /**
     * @brief Selects the quadrature rule: GaussLobatto (default, includes the ends) or
     * GaussLegendre. kynema-fmb counterpart: BeamBuilder::SetQuadratureRule (beam_builder.hpp:46).
     */
    BeamBuilder& SetQuadratureRule(QuadratureRule rule);

    /**
     * @brief Selects the quadrature layout: Segmented (default) or WholeBeam.
     * Segmented + GLL preserves each user section location exactly, which is what the composite
     * bending and rollup cases want. kynema-fmb counterpart: SetQuadratureStyle
     * (beam_builder.hpp:62).
     */
    BeamBuilder& SetQuadratureStyle(QuadratureStyle style);

    /**
     * @brief Number of extra quadrature points between consecutive user sections.
     *
     * This is how a caller asks for "15-point Gauss-Legendre integration" without writing a
     * quadrature table: SetSectionRefinement(element_order) with a GL rule reproduces exactly the
     * 15-point GL rule that tests/rollup.cpp and tests/composite_bending.cpp build by hand.
     * kynema-fmb counterpart: SetSectionRefinement (beam_builder.hpp:72).
     */
    BeamBuilder& SetSectionRefinement(std::size_t refinement);

    //---- reference axis (TRAP 1: fitting) ------------------------------------------------------

    /**
     * @brief Adds a reference-axis keypoint. The builder fits these onto the GLL basis by
     * least squares and derives every node's reference orientation q0 from the fitted tangent.
     *
     * At least two points are required (kynema beam.cpp:66); s must be non-decreasing, lie in
     * [0, 1], with first == 0 and last == 1. More than kMaxGeometryPoints are truncated as kynema
     * does (beam.cpp:89).
     *
     * This replaces the whole hand-placement ritual that tests/cantilever.cpp:71-77,
     * tests/rollup.cpp:20-26, tests/composite_bending.cpp:16-22, tests/curved_bending.cpp:216-239
     * and tests/dynamic_composite.cpp:26-29 each perform themselves.
     *
     * @param s parametric location in [0, 1]
     * @param position global (x, y, z) of the reference axis. Metres.
     */
    BeamBuilder& AddRefAxisPoint(double s, const Vector3& position);

    /// @brief Removes all reference-axis keypoints. kynema-fmb counterpart: ClearReferenceAxisPoints
    /// (beam_builder.hpp:79).
    BeamBuilder& ClearRefAxisPoints();

    /**
     * @brief Adds a reference twist about the material 1-axis at s. Radians.
     *
     * TRAP 2. The twist is applied to the SECTION matrices (M-star and C-star) by the builder --
     * conjugated as R C R^T about the tangent -- and re-evaluated at EVERY refined section actually
     * used for integration. It is not written into any node's q0, and pre-rotated end sections are
     * never interpolated.
     *
     * Twist values are piecewise-linear in s between the supplied points and are evaluated per
     * section location. Supplying {0, 0} and {1, pi/2} gives the 90-deg twisted verification case.
     * kynema-fmb counterpart: AddRefAxisTwist (beam_builder.hpp:111), with the rotation applied at
     * beam.cpp:254-255 and per refined section at beam.cpp:305,321,379,442.
     *
     * @throws std::invalid_argument at Build() if s is outside [0,1] or the list is not strictly
     * ascending.
     */
    BeamBuilder& AddRefAxisTwist(double s, double twist);

    //---- sections -------------------------------------------------------------------------------

    /**
     * @brief Adds a sectional mass/stiffness pair at s.
     *
     * Supplying only s = 0 and s = 1 is legal and is the normal case: the builder interpolates
     * linearly between sections. When a twist distribution is present the builder interpolates the
     * MATRICES and then re-rotates each interpolated matrix at its own location -- never the other
     * way round.
     *
     * @throws std::invalid_argument at Build() if s is outside [0,1] (kynema beam_input.hpp:56) or
     * the section list is empty (kynema beam.cpp:72).
     */
    BeamBuilder& AddSection(double s, const Matrix6& mass, const Matrix6& stiffness);

    /// @brief Removes all sections. kynema-fmb counterpart: ClearSections (beam_builder.hpp:149).
    BeamBuilder& ClearSections();

    //---- explicit geometry (v1.3) ---------------------------------------------------------------

    /**
     * @brief Switches this beam to EXPLICIT GEOMETRY MODE: the caller supplies the final node
     * discretisation instead of reference-axis keypoints.
     *
     * THIS IS THE UPPER-LAYER ENTRY POINT. The fitted path above is for a caller who thinks in
     * "a beam from here to there": it fits the keypoints, derives q0 from the tangent, refines the
     * sections and generates the quadrature. A Python/Julia layer that has already translated a
     * YAML deck (or an external tool's output) into a final discretisation must be able to pass
     * that result through unchanged -- the library does not parse YAML and must not silently
     * re-discretise what the caller computed.
     *
     * In explicit mode:
     *   * every node is used verbatim, including NodeInput::s (the element coordinate); the
     *     reference-line fit and the root placement are both skipped, so RootInput::position,
     *     RootInput::velocity and RootInput::acceleration are IGNORED;
     *   * SetExplicitQuadrature() is REQUIRED (there is no default rule);
     *   * sections are used as given, with no refinement/interpolation; an AddRefAxisTwist()
     *     distribution is still applied to each supplied section matrix at its own s;
     *   * SetElementOrder / AddRefAxisPoint / SetQuadratureRule / SetQuadratureStyle /
     *     SetSectionRefinement are ignored;
     *   * FixRoot() / PrescribeRootMotion() still add the root PrescribedBC, at the FIRST explicit
     *     node.
     *
     * By default (no explicit nodes) the beam uses the fitted path. See BeamInput::nodes for the
     * full contract, including the validation Build() performs: >= 2 nodes, non-decreasing
     * NodeInput::s, no NaN/Inf, and a non-empty quadrature with every xi in [-1, 1].
     *
     * @param nodes the final node list, in increasing s along the reference axis
     */
    BeamBuilder& SetExplicitNodes(std::vector<NodeInput> nodes);

    /**
     * @brief Sets the explicit quadrature points {xi in [-1, 1], weight}.
     *
     * REPLACES (does not append). Required when SetExplicitNodes() was given a non-empty list; the
     * points are stored and handed to the element verbatim, with no GL/GLL generator and no
     * reordering. Ignored on the fitted path.
     *
     * @throws std::invalid_argument at Build() if empty or if any xi is outside [-1, 1] while the
     * beam is in explicit geometry mode.
     */
    BeamBuilder& SetExplicitQuadrature(std::vector<std::array<double, 2>> quadrature);

    //---- damping ---------------------------------------------------------------------------------

    /**
     * @brief Stiffness-proportional damping coefficients mu, 6 components.
     * kynema-fmb counterpart: SetDampingProperties (beam_builder.hpp:87); lands in
     * BeamElement::mu (model/model.hpp:38).
     */
    BeamBuilder& SetDampingProperties(const Vector6& mu);

    //---- root --------------------------------------------------------------------------------

    /**
     * @brief Clamps the root: adds a PrescribedBC with a zero relative displacement.
     *
     * Convenience for the single most common case. Exactly equivalent to
     * PrescribeRootMotion({0,0,0,1,0,0,0}), and to kynema's
     * `PrescribedRootMotion(true)` with no displacement (its rollup and cantilever cases).
     */
    BeamBuilder& FixRoot();

    /**
     * @brief Enables prescribed root motion with the given initial relative displacement.
     *
     * @param u [dx, dy, dz, qw, qx, qy, qz]; identity quaternion means "clamped at the reference
     * pose".
     * kynema-fmb counterpart: PrescribedRootMotion(bool) (beam_builder.hpp:119), with the
     * displacement value supplied through SetRootDisplacement at run time.
     */
    BeamBuilder& PrescribeRootMotion(const Pose& u = {0., 0., 0., 1., 0., 0., 0.});

    /// @brief Leaves the root unconstrained (free-free). This is the default.
    BeamBuilder& FreeRoot();

    /**
     * @brief Positions the fitted beam in space: translate to, then rotate about, the root point.
     *
     * Applied AFTER the reference-line fit, so the keypoints are given in the beam's own local
     * frame and this places it in the global frame -- the same order kynema uses
     * (beam.cpp:162-186: TranslateBeam then RotateBeamAboutPoint).
     * kynema-fmb counterpart: SetRootPosition (beam_builder.hpp:127).
     */
    BeamBuilder& SetRootPosition(const Pose& position);

    /// @brief Initial root velocity [vx, vy, vz, wx, wy, wz]. kynema-fmb counterpart:
    /// SetRootVelocity (beam_builder.hpp:135).
    ///
    /// @param velocity rigid-body velocity of the root point
    /// @param sets_acceleration true (default, v1.0 behaviour) -> the root velocity also defines the
    /// nodal initial accelerations through the full rigid-body field, i.e. the centripetal term
    /// omega x (omega x r) is included; false -> the nodal accelerations are only
    /// acceleration + alpha x r, so with the default (zero) root acceleration every node starts
    /// with vd0 == 0. See RootInput::velocity_sets_acceleration for the exact formulas and why the
    /// distinction exists (matching reference runs that set only v0).
    BeamBuilder& SetRootVelocity(const Vector6& velocity, bool sets_acceleration = true);

    /// @brief Initial root acceleration. kynema-fmb counterpart: SetRootAcceleration
    /// (beam_builder.hpp:143).
    BeamBuilder& SetRootAcceleration(const Vector6& acceleration);

    //---- terminal ----------------------------------------------------------------------------

    /// @brief Read-only view of the accumulated input. kynema-fmb counterpart: Input()
    /// (beam_builder.hpp:168).
    [[nodiscard]] const BeamInput& Input() const noexcept;

    /**
     * @brief Fits the reference line, distributes the twist, and returns a constructed body.
     *
     * Not called directly by users: InterfaceBuilder::Build() composes the bodies.
     * @throws std::invalid_argument on any self-inconsistent input (types.hpp error policy).
     */
    [[nodiscard]] BeamInterface BuildIndependent() const;

private:
    BeamInput input_{};
};

//------------------------------------------------------------------------------
// SolutionBuilder
//------------------------------------------------------------------------------
/**
 * @brief Fluent builder for SolutionInput.
 *
 * kynema-fmb counterpart: components::SolutionBuilder (solution_builder.hpp:14-88). Same
 * EnableStaticSolve/EnableDynamicSolve pair and the same individual setters, plus the static
 * load-bisection knob libgebt needs.
 */
class SolutionBuilder {
public:
    /// @brief Static (quasi-static) solve. kynema-fmb counterpart: EnableStaticSolve
    /// (solution_builder.hpp:20).
    SolutionBuilder& EnableStaticSolve();

    /// @brief Generalized-alpha dynamic solve. kynema-fmb counterpart: EnableDynamicSolve
    /// (solution_builder.hpp:27).
    SolutionBuilder& EnableDynamicSolve();

    /// @brief Time step size. @throws std::out_of_range if not > 0 (kynema
    /// solution_builder.cpp:38).
    SolutionBuilder& SetTimeStep(double time_step);

    /**
     * @brief Generalized-alpha numerical damping rho_inf in [0, 1]; 1 = none, 0 = maximum.
     * @throws std::out_of_range if outside [0, 1].
     * kynema-fmb counterpart: SetDampingFactor (solution_builder.hpp:77).
     */
    SolutionBuilder& SetDampingFactor(double rho_inf);

    /// @brief Maximum Newton iterations per step. kynema-fmb counterpart:
    /// SetMaximumNonlinearIterations (solution_builder.hpp:59).
    SolutionBuilder& SetMaximumNonlinearIterations(std::size_t max_iter);

    /// @brief Absolute convergence tolerance. kynema-fmb counterpart: SetAbsoluteErrorTolerance
    /// (solution_builder.hpp:51).
    SolutionBuilder& SetAbsoluteErrorTolerance(double atol);

    /// @brief Relative convergence tolerance. kynema-fmb counterpart: SetRelativeErrorTolerance
    /// (solution_builder.hpp:43).
    SolutionBuilder& SetRelativeErrorTolerance(double rtol);

    /// @brief Both tolerances in one call; the six verification cases always set the pair together
    /// (e.g. tests/rollup.cpp:54 uses 1e-11 / 1e-9).
    SolutionBuilder& SetTolerances(double atol, double rtol);

    /**
     * @brief Static load-bisection retry budget. 1 disables retries; kynema's default is 20.
     *
     * THE reason this builder exists in libgebt's shape: without it the curved-beam case at F=600
     * stalls from a cold start (README limitation 4) and every static driver has to hand-write a
     * load ramp -- tests/curved_bending.cpp:313-340 does exactly that, with 20 increments.
     * @throws std::invalid_argument if 0.
     */
    SolutionBuilder& SetStaticLoadRetries(std::size_t retries);

    /// @brief Gravity vector, m/s^2. Defaults to {0, 0, 0} (see SolutionInput::gravity).
    /// kynema-fmb counterpart: SetGravity (solution_builder.hpp:35).
    SolutionBuilder& SetGravity(const Vector3& gravity);

    /// @brief Read-only view of the accumulated input. kynema-fmb counterpart: Input()
    /// (solution_builder.hpp:84).
    [[nodiscard]] const SolutionInput& Input() const noexcept;

    /// @brief Converts to gebt::StepParameters. Called by InterfaceBuilder::Build().
    /// Declared here, defined in src/api/ (the definition needs state/integrator.hpp, which this
    /// header deliberately does not pull in).
    [[nodiscard]] gebt::StepParameters Parameters() const;

private:
    SolutionInput input_{};
};

//------------------------------------------------------------------------------
// InterfaceBuilder
//------------------------------------------------------------------------------
/**
 * @brief Composes the beam and solution builders into a BeamInterface.
 *
 * kynema-fmb counterpart: BladeInterfaceBuilder (blade_interface_builder.hpp:22-55): it owns a
 * SolutionBuilder and a BeamBuilder, exposes them through Solution() and Blade(), and Build()s the
 * facade. libgebt adds Beam(std::size_t) because a model can have more than one body (needed for
 * the two-beams-joined-by-a-joint case); body 0 is the default.
 *
 * Outputs() is DROPPED: kynema's OutputsBuilder exists to configure the NetCDF writer
 * (blade_interface_builder.hpp:43, outputs_builder.hpp), and libgebt writes no files. A caller
 * persists results by reading NodeData and writing it however it likes.
 */
class InterfaceBuilder {
public:
    /// @brief The solution control builder (one per model). kynema-fmb counterpart: Solution()
    /// (blade_interface_builder.hpp:29).
    [[nodiscard]] SolutionBuilder& Solution() noexcept;

    /**
     * @brief The beam builder for body `body`, creating it if needed.
     *
     * @throws std::out_of_range if body > BeamCount() (i.e. you may add body N only after bodies
     * 0..N-1 exist; the first call must be Beam(0)).
     */
    [[nodiscard]] BeamBuilder& Beam(std::size_t body = 0);

    /// @brief Number of beam bodies configured so far.
    [[nodiscard]] std::size_t BeamCount() const noexcept;

    //---- standalone nodes (v1.1) ----------------------------------------------------------------

    /**
     * @brief Adds a standalone node: one with no beam element attached.
     *
     * The node may be referenced by AddConstraint, AddMassElement and AddSpringElement just like a
     * beam node. Nothing about it is fitted or defaulted -- x0, u0, v0 and vd0 are stored as given
     * (see NodeInput). NodeInput::s is ignored: a standalone node belongs to no element and is
     * stored with s = 0.
     *
     * NUMBERING: standalone nodes come FIRST. Build() creates them before any beam node, so the
     * ids are 0 .. NodeCount()-1 in the order this method was called, and the beam nodes follow.
     * This method can be called at any time before Build(); it returns the node's FINAL global id,
     * which is safe to store immediately.
     *
     * @return the node's global id in the model Build() will create
     */
    std::size_t AddNode(const NodeInput& node);

    /// @brief Number of standalone nodes added so far. Does not count beam nodes.
    /// Equal to the id the next AddNode() will return. BeamCount() still counts beams only.
    [[nodiscard]] std::size_t NodeCount() const noexcept;

    //---- point masses and springs (v1.1) --------------------------------------------------------

    /**
     * @brief Adds a point mass / rigid body attached to `node`.
     *
     * @param node global node id (standalone or beam; validated at Build())
     * @param M_star 6x6 mass matrix in the MATERIAL frame, row-major, same layout as
     *        SectionInput::mass. libgebt stores it as gebt::MassElement::M_star after ToMat6, and
     *        the solver rotates it into the inertial frame by the node's total orientation. The
     *        mass is M_star[0][0], the first moment is read out of rows/columns 3..5 (see
     *        model/model.hpp:36-44), and the 3x3 block 3..5 diag is the inertia.
     *
     * The node ids are validated at Build(): an id past the last node throws std::out_of_range.
     * @return *this, so element declarations chain like the BeamBuilder setters.
     */
    InterfaceBuilder& AddMassElement(std::size_t node, const Matrix6& M_star);

    /**
     * @brief Adds an axial spring between two nodes.
     *
     * kynema-fmb counterpart: elements/springs/spring_element.hpp:12-20. The spring acts on the
     * translational dofs only; its force is k * (l0 / l - 1) * (x1 - x0 + u1 - u0) with
     * l = |x1 - x0 + u1 - u0|, so `undeformed_length` is the natural length, not a slack.
     *
     * Validated at Build(): a node id past the last node throws std::out_of_range, and
     * `node0 == node1` throws std::invalid_argument (a spring from a node to itself has no
     * direction and no length).
     *
     * @return *this.
     */
    InterfaceBuilder& AddSpringElement(std::size_t node0, std::size_t node1, double stiffness,
                                       double undeformed_length);

    /**
     * @brief Builds the whole model: fits every reference line (or uses the explicit one),
     * derives every node orientation, rotates every section matrix for the reference twist,
     * numbers dofs, builds the CSR pattern, builds the element views, initialises the state and
     * sets up the solver.
     *
     * Build order, which fixes every global id: the standalone nodes first (in AddNode order),
     * then the beam bodies in Beam(body) order; the mass and spring elements are attached once all
     * nodes exist, right before Finalize().
     *
     * A beam configured through SetExplicitNodes() skips the reference-line fit, the root
     * placement and the quadrature/section-refinement generators: its nodes, sections and
     * quadrature are used as supplied (see BeamInput::nodes). Everything else -- numbering, the
     * root PrescribedBC, elements, state -- is identical to the fitted path.
     *
     * This is the single call that absorbs the three-call ritual every libgebt test currently
     * performs by hand:
     *     model.Finalize() -> elements::Beams::Build(model) -> State::InitFromModel(model)
     * plus the lambda allocation (tests/cantilever.cpp:88-97, and the same four lines repeated in
     * all six verification drivers).
     *
     * Add constraints afterwards, through BeamInterface::AddConstraint, because they refer to node
     * indices that only exist once the nodes have been placed.
     *
     * @throws std::invalid_argument if any input is self-inconsistent (including a spring whose
     * two ends are the same node).
     * @throws std::out_of_range if a mass/spring element names a node that does not exist.
     * @throws std::runtime_error if neither a beam body nor a standalone node was configured.
     */
    [[nodiscard]] BeamInterface Build() const;

private:
    /// One pending mass element: kept in POD form (Matrix6) until Build() converts it.
    struct MassElementSpec {
        std::size_t node{0};
        Matrix6 M_star{};
    };

    /// One pending spring element.
    struct SpringElementSpec {
        std::size_t node0{0};
        std::size_t node1{0};
        double stiffness{0.};
        double undeformed_length{0.};
    };

    SolutionBuilder solution_{};
    std::vector<BeamBuilder> beams_{};
    std::vector<NodeInput> nodes_{};
    std::vector<MassElementSpec> mass_elements_{};
    std::vector<SpringElementSpec> spring_elements_{};
};

}  // namespace gebt::api
