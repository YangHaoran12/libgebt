#pragma once
// BeamInterface: the third tier -- the facade that owns Model + Beams + State (+ sparsity,
// multipliers, step parameters) and exposes Step / Save / Restore / data access.
//
// kynema-fmb counterpart: src/interfaces/blade/blade_interface.hpp:19-69. kynema's private
// section lists exactly what the facade owns (blade_interface.hpp:58-68):
//     Model model; components::Beam blade; State state; Elements elements; Constraints constraints;
//     StepParameters parameters; Solver solver; State state_save; HostState host_state;
//     std::unique_ptr<Outputs> outputs;
// libgebt's facade owns the same list minus what libgebt does not have:
//     Model | Beams | State | Sparsity | std::vector<double> lambda | StepParameters
//     State state_save | (no HostState -- State is already host-side) | (no Outputs)
// and plus the BeamInput copies, so a driver can query the geometry it did not place itself.
//
// WHY A PIMPL. kynema's header lists Model/State/Elements/Constraints by value and pays for it by
// dragging model/model.hpp, state/state.hpp, elements/elements.hpp and solver/solver.hpp into every
// translation unit that names a BladeInterface. libgebt's low-level headers are lighter but the
// same argument holds: a caller who only wants Step() and NodeData should not need Eigen's sparse
// solver on its include path. The Impl also keeps the promise that the low-level API can evolve
// (it is documented as a moving research surface) without breaking the public one.
//
// WHAT THIS CLASS ABSORBS. Everything a libgebt driver currently writes by hand between "I have a
// beam" and "I have answers":
//   * Model construction, node placement, element assembly              -> InterfaceBuilder::Build
//   * Model::Finalize() -> Beams::Build() -> State::InitFromModel()     -> InterfaceBuilder::Build
//   * lambda allocation (layout.n_constraint_dofs)                      -> InterfaceBuilder::Build
//   * StepParameters::FromRhoInf(...)                                   -> InterfaceBuilder::Build
//   * distribute a point load over the element's nodes                  -> SetLoad / AddLoad
//   * roll back + bisect the static load factor                         -> Step()
#include <cstddef>
#include <memory>
#include <vector>

#include "gebt/api/builders.hpp"
#include "gebt/api/inputs.hpp"
#include "gebt/api/node_data.hpp"
#include "gebt/api/types.hpp"

namespace gebt::api {

//------------------------------------------------------------------------------
// BodyData: per-body output view
//------------------------------------------------------------------------------
/**
 * @brief Read-only description of one built beam body: its node numbering and its geometry.
 *
 * kynema-fmb counterpart: components::Beam (beam.hpp:24-84), which likewise carries
 * `std::vector<NodeData> nodes`, `std::size_t beam_element_id`, `node_xi` and the prescribed-root
 * constraint id. This is the *output* half of that struct; the input half is BeamInput.
 */
struct BodyData {
    /// Node ids belonging to this body, in increasing order along the reference axis.
    /// Node ids are contiguous and in build order, so this is a range, but it is stored explicitly
    /// rather than assumed so multi-body models stay readable.
    std::vector<std::size_t> node_ids;

    /// Element location of each node in [-1, 1] (== 2 * s - 1), matching kynema's Beam::node_xi
    /// (beam.hpp:45) and the xi that Beams::Build maps node positions back to
    /// (src/elements/beams.cpp:74-75).
    std::vector<double> node_xi;

    /// Body index in build order.
    std::size_t body_id{kInvalidId};

    /// Prescribed-root constraint id, or kInvalidId when the root is not prescribed.
    /// kynema-fmb counterpart: Beam::prescribed_root_constraint_id (beam.hpp:42).
    std::size_t prescribed_root_constraint_id{kInvalidId};
};

//------------------------------------------------------------------------------
// StepDiagnostics: what the last Step() actually did
//------------------------------------------------------------------------------
/**
 * @brief Result of the most recent Step().
 *
 * kynema returns a bare bool from Step() (blade_interface.hpp:42) and keeps the error history in
 * Solver::convergence_err, unexposed. libgebt returns the bool and also records this struct,
 * because the static bisection makes "how many solves did that cost" a question callers actually
 * ask (the curved case takes 5 solves; a fixed ramp takes 20).
 */
struct StepDiagnostics {
    /// Did the step reach a converged solution AT FULL LOAD. A false here is not an error: for a
    /// static step the state has been rolled back to the last converged configuration.
    bool converged{false};

    /// For a static step: the number of Newton solves attempted by the bisection
    /// (1 when it converges immediately at factor 1.0). Always 1 for a dynamic step.
    std::size_t solve_attempts{0};

    /// For a static step: the load factor the returned state corresponds to. 1.0 on success.
    double load_factor{1.0};

    /// Newton iterations of the last attempt.
    std::size_t iterations{0};

    /// Convergence-error history of the last attempt, copied from step::StepResult.
    std::vector<double> convergence_err;
};

//------------------------------------------------------------------------------
// DenseMatrix: Eigen-free dense matrix export (v1.2)
//------------------------------------------------------------------------------
/**
 * @brief A dense matrix crossing the public boundary: POD, row-major, Eigen-free.
 *
 * Same boundary rule as every other public type (types.hpp): the solver speaks Eigen, the caller
 * gets std::vector<double>. For the C ABI this maps onto
 *
 *     struct { size_t rows; size_t cols; double* values; }   // values row-major
 *
 * with no conversion pass, which is why the storage is a flat vector and not a vector of rows.
 *
 * Returned by BeamInterface::GetMassMatrix / GetStiffnessMatrix / GetDampingMatrix.
 */
struct DenseMatrix {
    /// Number of rows.
    std::size_t rows{0};

    /// Number of columns.
    std::size_t cols{0};

    /// Row-major values, size rows * cols: element (i, j) is values[i * cols + j].
    std::vector<double> values;
};

//------------------------------------------------------------------------------
// BeamInterface
//------------------------------------------------------------------------------
/**
 * @brief Simulation handle: owns the model, the element views, the state, the multipliers and the
 * solver parameters, and exposes stepping plus node-level data access.
 *
 * Obtain one from InterfaceBuilder::Build(). Not copyable; movable. The layout is fixed at Build()
 * time: node numbering and the sparsity pattern never change afterwards, so node indices stay
 * valid for the lifetime of the object.
 *
 * Typical use:
 * @code
 *   gebt::api::InterfaceBuilder builder;
 *   builder.Solution().EnableStaticSolve().SetTolerances(1e-11, 1e-9);
 *   builder.Beam().SetElementOrder(14).FixRoot()
 *       .AddRefAxisPoint(0., {0., 0., 0.}).AddRefAxisPoint(1., {10., 0., 0.})
 *       .AddSection(0., M, C).AddSection(1., M, C);
 *   auto beam = builder.Build();
 *   beam.SetTipLoad({0., 0., 0., 0., 0., 0.});   // etc.
 *   beam.Step();
 *   auto tip = beam.GetNode(beam.NumNodes() - 1);
 * @endcode
 */
class BeamInterface {
public:
    //---- lifecycle ------------------------------------------------------------------------------

    ~BeamInterface();
    BeamInterface(BeamInterface&&) noexcept;
    BeamInterface& operator=(BeamInterface&&) noexcept;
    BeamInterface(const BeamInterface&) = delete;
    BeamInterface& operator=(const BeamInterface&) = delete;

    //---- stepping -------------------------------------------------------------------------------

    /**
     * @brief Advances the solution by one step.
     *
     * Dynamic: one generalized-alpha step (gebt::step::SolveStep).
     *
     * Static: reproduces kynema's Step() load bisection (src/step/step.hpp:167-205). A baseline copy
     * of the external loads is kept, then up to SolutionInput::static_load_retries attempts are made
     * with the load scaled by `load_factor`, starting at 1.0:
     *   - converged at 1.0                -> done, return true
     *   - converged at a reduced factor   -> remember it as the lower bound, jump back to 1.0
     *   - not converged                   -> upper bound = current factor, bisect between the
     *                                        bounds, restore the last converged state
     * On exhausting the budget, returns false with the state restored to the last converged
     * configuration (or untouched, if none ever converged).
     *
     * THE ROLLBACK COVERS THE MULTIPLIERS TOO. kynema's rollback uses CopyStateData
     * (state/copy_state_data.hpp:22-34), which copies x, q_delta, q_prev, q, v, vd, a, f, tangent
     * -- but lambda lives in Constraints, not in State, so it is NOT rolled back. It happens to
     * work because SolveStep calls ResetConstraints (step.hpp:52) at the start of every solve,
     * zeroing lambda. That is an accident, not a guarantee: it happens to save kynema here, and it
     * would silently stop saving it the day a solver reuses a multiplier as a warm start. This
     * facade snapshots and restores lambda explicitly as part of one whole-state operation, so the
     * bisection is correct by construction rather than by coincidence.
     *
     * @return true if a converged solution at full load was reached.
     * @throws std::runtime_error if called before any body exists (i.e. on a moved-from object).
     */
    [[nodiscard]] bool Step();

    /// @brief Diagnostic record of the most recent Step(). See StepDiagnostics.
    [[nodiscard]] const StepDiagnostics& LastStep() const noexcept;

    /**
     * @brief Saves the current state for a later RestoreState().
     *
     * kynema-fmb counterpart: BladeInterface::SaveState (blade_interface.hpp:45), which copies into
     * a cloned State. Like kynema's, this covers the whole state INCLUDING the multipliers, so it is
     * the right hook for implicit/iterative coupling. Note that Step()'s internal static bisection
     * does its own save/restore and does not disturb this one.
     */
    void SaveState();

    /**
     * @brief Restores the state captured by the last SaveState().
     * @throws std::runtime_error if SaveState() was never called.
     * kynema-fmb counterpart: RestoreState (blade_interface.hpp:48).
     */
    void RestoreState();

    //---- node data ------------------------------------------------------------------------------

    /// @brief Number of nodes in the whole model: the standalone nodes added through
    /// InterfaceBuilder::AddNode first (ids 0 .. n-1), then every beam node. kynema equivalent:
    /// Blade::nodes.size().
    [[nodiscard]] std::size_t NumNodes() const noexcept;

    /// @brief Number of beam bodies.
    [[nodiscard]] std::size_t NumBodies() const noexcept;

    /**
     * @brief Reads node motion and state.
     * @throws std::out_of_range if node >= NumNodes().
     */
    [[nodiscard]] NodeData GetNode(std::size_t node) const;

    /**
     * @brief Reads every node of the model.
     * @throws nothing.
     */
    [[nodiscard]] std::vector<NodeData> GetNodes() const;

    /**
     * @brief Overwrites one node's initial velocity in the CURRENT State. v1.2.
     *
     * @param node node id
     * @param velocity [vx, vy, vz, wx, wy, wz] in the GLOBAL frame.
     *
     * Writes State::v[node] directly (state/state.hpp:33), so it is meant to be called after
     * Build() and BEFORE the first Step() to set a custom initial condition that neither the
     * builder's rigid-body root field (RootInput::velocity) nor a beam's per-node construction can
     * express -- e.g. a modal initial velocity, or a non-rigid field on a multi-body model.
     *
     * It edits the current state, not the model: SaveState()/RestoreState() copy the whole State,
     * so a value set here is captured by SaveState() and comes back on RestoreState() just like any
     * other state component. Calling it after Step() changes the state the NEXT step starts from,
     * which is legal but rarely what a caller means; prefer Step() results instead.
     *
     * @throws std::out_of_range if node >= NumNodes().
     */
    void SetNodeVelocity(std::size_t node, const Vector6& velocity);

    /**
     * @brief Overwrites one node's initial acceleration in the CURRENT State. v1.2.
     *
     * Same contract as SetNodeVelocity (which see): writes State::vd[node], meant for a custom
     * initial condition before the first Step(); SaveState()/RestoreState() cover it because they
     * copy the whole State.
     *
     * @param acceleration [ax, ay, az, alpha_x, alpha_y, alpha_z] in the GLOBAL frame.
     * @throws std::out_of_range if node >= NumNodes().
     */
    void SetNodeAcceleration(std::size_t node, const Vector6& acceleration);

    /// @brief Body description (node numbering and geometry).
    /// @throws std::out_of_range if body >= NumBodies().
    [[nodiscard]] BodyData GetBody(std::size_t body) const;

    /// @brief The input the body was built from, so a driver can recover the fitted geometry or
    /// the settings it did not keep. kynema-fmb counterpart: BladeInterface::Blade()
    /// (blade_interface.hpp:36) returning the components::Beam, plus BeamBuilder::Input().
    /// @throws std::out_of_range if body >= NumBodies().
    [[nodiscard]] const BeamInput& GetBeamInput(std::size_t body) const;

    //---- node numbering helpers ------------------------------------------------------------------

    /// @brief First node id of `body` (== body's root node). @throws std::out_of_range if bad body.
    [[nodiscard]] std::size_t RootNode(std::size_t body = 0) const;

    /// @brief Last node id of `body` (== body's tip node). @throws std::out_of_range if bad body.
    [[nodiscard]] std::size_t TipNode(std::size_t body = 0) const;

    /// @brief Node ids of `body`, in order. Shortcut for GetBody(body).node_ids.
    [[nodiscard]] const std::vector<std::size_t>& NodesOfBody(std::size_t body = 0) const;

    /**
     * @brief The node of `body` whose parametric location s is closest to `s` in [0, 1].
     *
     * For placing a load or a constraint at a physical location without knowing the node numbering.
     * Not a spectral interpolation: it returns the nearest node, because loads distributed across
     * nodes must be applied as loads (see SetLoad's `s` overload) rather than snapped.
     * @throws std::out_of_range if body >= NumBodies() or s outside [0, 1].
     */
    [[nodiscard]] std::size_t NodeAt(double s, std::size_t body = 0) const;

    //---- loads ------------------------------------------------------------------------------------

    /**
     * @brief Sets one node's external load, replacing whatever was there.
     *
     * @param node node id
     * @param loads [Fx, Fy, Fz, Mx, My, Mz] in the GLOBAL frame.
     * @throws std::out_of_range if node >= NumNodes().
     */
    void SetNodeLoad(std::size_t node, const Vector6& loads);

    /**
     * @brief Adds to one node's external load instead of replacing it.
     * @throws std::out_of_range if node >= NumNodes().
     */
    void AddNodeLoad(std::size_t node, const Vector6& loads);

    /**
     * @brief Applies a point load at parametric location s, distributed over the element's nodes.
     *
     * The load is spread with the interpolation weights of the element's basis at s, so the net
     * force and its line of action are preserved for a linear distribution. This is the stored
     * equivalent of kynema's Beam::AddPointLoad (beam.cpp:33-44) and it is what makes
     * `tests/cantilever.cpp:102 state.f[tip](2) = ...` and `tests/curved_bending.cpp:280
     * state.f[tip](2) = kTipLoad` a one-liner that works for any s, not just the tip.
     *
     * @param s parametric location in [0, 1]
     * @param loads [Fx, Fy, Fz, Mx, My, Mz] in the global frame
     * @throws std::invalid_argument if s is outside [0, 1] (kynema beam.cpp:34) or body bad.
     */
    void SetLoad(double s, const Vector6& loads, std::size_t body = 0);

    /// @brief Adds a distributed point load at s. Companion of SetLoad (see it for the weighting).
    void AddLoad(double s, const Vector6& loads, std::size_t body = 0);

    /// @brief Convenience: SetLoad(1.0, loads, body). The six verification cases all load the tip.
    void SetTipLoad(const Vector6& loads, std::size_t body = 0);

    /// @brief Convenience: one scalar at one component at the tip. `SetTipLoad(2, -moment)`
    /// reproduces tests/rollup.cpp:52 in one line.
    /// @throws std::out_of_range if component >= 6.
    void SetTipLoad(std::size_t component, double value, std::size_t body = 0);

    /// @brief Zeroes every node's external load. kynema-fmb counterpart: Beam::ClearLoads
    /// (beam.cpp:46). Call before re-applying time-varying loads.
    void ClearLoads();

    //---- constraints -------------------------------------------------------------------------------

    /**
     * @brief Adds a constraint. Must be called after Build() and before the first Step().
     *
     * WHY AFTER BUILD: a constraint names node indices, and node numbering only exists once the
     * nodes have been placed and numbered by the builder. kynema has the same ordering constraint
     * (Beam's constructor creates the nodes, then SetupRootNode adds the BC, beam.cpp:23) but hides
     * it inside the beam builder, which is why kynema cannot join two independently-built beams
     * without the turbine layer. Exposing AddConstraint lets a caller join body 0's tip to body 1's
     * root, which is the whole point of the two-beam case.
     *
     * The joint's X0 offset is derived from the reference node positions unless
     * ConstraintInput::derive_offset is false, mirroring kynema
     * (constraints/constraints.hpp:286-289) and the core's own derivation
     * (model/model.hpp:101-110).
     *
     * @throws std::out_of_range if a named node does not exist.
     * @throws std::invalid_argument if the constraint is self-inconsistent (degenerate revolute
     * axis, Fixed/Prescribed given a second node, ...).
     * @throws std::runtime_error if called after the first Step() (the sparsity pattern is frozen).
     * @return the constraint's row offset / id, usable with ConstraintData-style queries.
     */
    std::size_t AddConstraint(const ConstraintInput& constraint);

    /// @brief Number of constraints currently in the model.
    [[nodiscard]] std::size_t NumConstraints() const noexcept;

    /**
     * @brief Updates a prescribed boundary condition's enforced displacement at run time.
     *
     * @param constraint id returned by AddConstraint
     * @param u [dx, dy, dz, qw, qx, qy, qz] relative to the reference configuration
     * @throws std::out_of_range if the id is not a Prescribed constraint
     * @throws std::runtime_error if there is no such constraint (mirror of kynema's
     * "prescribed root motion was not enabled", blade_interface.cpp:106)
     */
    void SetConstraintDisplacement(std::size_t constraint, const Pose& u);

    /**
     * @brief Updates a RotationControl or RevoluteJointTorque constraint's drive signal at run
     * time. v1.2: RevoluteJointTorque was added.
     *
     * @param constraint id returned by AddConstraint, for a ConstraintKind::RotationControl
     * (commanded angle, RADIANS) or a ConstraintKind::RevoluteJointTorque (applied torque, N m)
     * @param value the new drive signal about the constraint's axis (angle or torque, see above)
     *
     * The core reads the value through a pointer on every residual evaluation
     * (model/model.hpp:95-110, `Constraint::control`), so this is the intended way to drive a pitch
     * or yaw bearing, or a generator torque, between steps. The facade stores that value in stable
     * storage owned by the interface, so the pointer never dangles even as more constraints are
     * added. A plain ConstraintKind::RevoluteJoint has NO control slot: it is a free hinge, and
     * this method rejects it.
     *
     * NOT PART OF SaveState()/RestoreState(): the drive signal is an EXTERNAL INPUT, not part of
     * the state. kynema's rollback behaves the same way -- restoring a state restores x/v/vd and the
     * multipliers, never the drive signal the caller is holding. A caller that wants a
     * synchronised angle or torque must set it after RestoreState() themselves.
     *
     * @throws std::out_of_range if the id is out of range, or names a constraint that is neither a
     * RotationControl nor a RevoluteJointTorque (Fixed, Prescribed, RigidJoint, SphericalJoint and
     * a plain RevoluteJoint all land here).
     * @throws std::runtime_error if the interface was moved from.
     */
    void SetConstraintControl(std::size_t constraint, double value);

    /// @brief The multiplier (constraint force) of each row of the given constraint.
    /// Empty if the id is invalid. Useful for reaction-force output.
    [[nodiscard]] std::vector<double> GetConstraintLoads(std::size_t constraint) const;

    /// @brief Writes the current constraint multipliers to `out` (size NumConstraintDofs()).
    /// kynema-fmb counterpart: ConstraintData::GetLoads (constraint_data.hpp:38) over
    /// HostConstraints::loads.
    void GetConstraintLoads(std::vector<double>& out) const;

    /// @brief Total number of constraint rows (= size of the multiplier vector).
    [[nodiscard]] std::size_t NumConstraintDofs() const noexcept;

    //---- structural matrices (v1.2) --------------------------------------------------------------
    //
    // The mass / stiffness / damping blocks of the structural system at the CURRENT state, in the
    // same three parameter passes as kynema's ExtractSystemMatrices
    // (src/step/extract_system_matrices.hpp:36-136, ported as
    // gebt::step::ExtractSystemMatrices in include/gebt/step/step.hpp:26-38):
    //
    //   mass       beta_prime = 1, gamma_prime = 0, include_stiffness = false
    //   stiffness  beta_prime = 0, gamma_prime = 0, include_stiffness = true, no tangent
    //   damping    beta_prime = 0, gamma_prime = 1, include_stiffness = false
    //
    // WHAT IS IN THE MATRICES, and what is deliberately not:
    //   * They are the STRUCTURAL operator only: beam elements plus point masses/springs. Constraint
    //     blocks are NOT included -- the core assembles those in a separate pass, exactly as kynema
    //     does. That is why each matrix is n_system_dofs x n_system_dofs (== 6 * NumNodes()) while
    //     the solver's full system is n_system_dofs + NumConstraintDofs() square.
    //   * The rows/columns of CONSTRAINED nodes are still present, with their original values: this
    //     package performs NO elimination. A caller that wants the reduced operator applies its own
    //     boundary conditions (the verification cases drop the clamped root rows/columns).
    //   * The stiffness matrix is the tangent at the current state (initial-stress/geometric
    //     terms included when include_stiffness is on), not a constant linearisation about the
    //     reference configuration; call it before stepping for the reference-configuration one.

    /// @brief Structural mass block at the current state. n_system_dofs square, see above.
    /// @throws std::runtime_error if the interface was moved from.
    [[nodiscard]] DenseMatrix GetMassMatrix() const;

    /// @brief Structural stiffness/tangent block at the current state. n_system_dofs square.
    /// @throws std::runtime_error if the interface was moved from.
    [[nodiscard]] DenseMatrix GetStiffnessMatrix() const;

    /// @brief Structural damping block at the current state. n_system_dofs square.
    /// @throws std::runtime_error if the interface was moved from.
    [[nodiscard]] DenseMatrix GetDampingMatrix() const;

    //---- solver parameters ---------------------------------------------------------------------
    // No accessor returning the internal StepParameters type: it would pull
    // gebt/state/integrator.hpp into this header and defeat the pimpl. Expose the scalars a
    // driver actually needs, and keep the rest internal.

    /// @brief Time step in force (from SolutionInput::dt).
    [[nodiscard]] double TimeStepSize() const noexcept;

    /// @brief Simulation time = time_step_index * dt. Mirrors kynema's
    /// `static_cast<double>(state.time_step) * parameters.h`
    /// (turbine_interface.cpp:369).
    [[nodiscard]] double Time() const noexcept;

    /// @brief Number of steps taken so far, read from State::time_step (state/state.hpp:20),
    /// which the core advances once per solved step (src/step/step.cpp:64), as kynema does
    /// (step/predict_next_state.hpp:46).
    [[nodiscard]] std::size_t TimeStepIndex() const noexcept;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;

    explicit BeamInterface(std::unique_ptr<Impl> impl);
    friend class InterfaceBuilder;
};

}  // namespace gebt::api
