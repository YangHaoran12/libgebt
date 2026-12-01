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
    BeamBuilder& SetRootVelocity(const Vector6& velocity);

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

    /**
     * @brief Builds the whole model: fits every reference line, derives every node orientation,
     * rotates every section matrix for the reference twist, numbers dofs, builds the CSR pattern,
     * builds the element views, initialises the state and sets up the solver.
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
     * @throws std::invalid_argument if any input is self-inconsistent.
     * @throws std::runtime_error if no beam body was configured.
     */
    [[nodiscard]] BeamInterface Build() const;

private:
    SolutionBuilder solution_{};
    std::vector<BeamBuilder> beams_{};
};

}  // namespace gebt::api
