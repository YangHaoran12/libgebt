// BeamInterface: the pimpl facade that owns Model + Beams + State (+ sparsity, multipliers, step
// parameters) and exposes Step / Save / Restore / node data / loads / constraints.
//
// kynema-fmb counterpart: src/interfaces/blade/blade_interface.cpp. The private section of the
// public header lists exactly what this Impl holds; see include/gebt/api/interface.hpp.
//
// The two terminal builder calls live here as well (BeamBuilder::BuildIndependent and
// InterfaceBuilder::Build) because they construct a BeamInterface: they need both this private
// nested Impl and BeamInterface's private constructor, and InterfaceBuilder is its only friend.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "gebt/api/interface.hpp"
#include "gebt/elements/beams.hpp"
#include "gebt/model/model.hpp"
#include "gebt/state/integrator.hpp"
#include "gebt/state/state.hpp"
#include "gebt/step/step.hpp"

#include "internal.hpp"

namespace gebt::api {

//------------------------------------------------------------------------------
// Impl
//------------------------------------------------------------------------------
struct BeamInterface::Impl {
    //---- configuration ------------------------------------------------------------------------
    StepParameters params;
    std::vector<BeamInput> inputs;  // one per body, in build order (GetBeamInput)
    std::vector<BodyData> bodies;   // node numbering / geometry per body (GetBody)

    //---- reference data the core Model is (re)built from ---------------------------------------
    // Kept outside the Model so a constraint added after Build() can be folded into a fresh
    // dof layout and sparsity pattern: Model::Finalize() is one-shot ("finalized_"), and a
    // constraint that is appended after it would otherwise carry no rows and no lambda columns.
    std::vector<Node> nodes;
    std::vector<BeamElement> elements;
    std::vector<MassElement> mass_elements;
    std::vector<SpringElement> spring_elements;
    std::vector<Constraint> constraints;
    std::array<double, 3> gravity{0., 0., 0.};

    // Stable storage for RotationControl::control pointers (Constraint::control is a `double*`).
    // std::deque is the natural container: push_back never invalidates references to the elements
    // already in it, so every pointer handed to the core stays valid for the interface's lifetime
    // even as more RotationControl constraints are added. The mapping constraint -> value is the
    // pointer stored in Impl::constraints[constraint].control itself -- there is no second table
    // that could drift out of sync with the constraint list.
    std::deque<double> controls;

    //---- solver objects ------------------------------------------------------------------------
    Model model;
    Sparsity sparsity;  // copy of model.SparsityPattern(), so it never dangles on a rebuild
    elements::Beams beams;
    State state;
    std::vector<double> lambda;

    //---- SaveState() snapshot ------------------------------------------------------------------
    State state_save;
    std::vector<double> lambda_save;
    std::vector<Constraint> constraints_save;  // prescribed boundary values (docs/archive/api_design.md)
    bool has_save{false};

    bool stepped{false};  // AddConstraint is illegal after the first step
    StepDiagnostics last{};

    explicit Impl(const StepParameters& parameters) : params(parameters) {}

    void FinalizeModel() {
        model.Finalize();
        sparsity = model.SparsityPattern();
        beams.Build(model);
    }

    // Reconstructs the core Model from the stored reference data. Node numbering and the system
    // dofs do not change, so State stays valid; the multiplier vector grows by the new rows.
    void RebuildModel() {
        Model rebuilt;
        rebuilt.gravity = gravity;
        for (const auto& node : nodes) rebuilt.AddNode(node);
        for (const auto& element : elements) rebuilt.AddBeamElement(element);
        // Mass/spring elements carry no dofs of their own, but they do contribute residual and
        // tangent blocks, so they must be present in every rebuild or adding a constraint later
        // would silently drop them from the physics.
        for (const auto& element : mass_elements) rebuilt.AddMassElement(element);
        for (const auto& element : spring_elements) rebuilt.AddSpringElement(element);
        for (const auto& constraint : constraints) rebuilt.AddConstraint(constraint);
        model = std::move(rebuilt);
        FinalizeModel();
        lambda.resize(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
    }

    // One structural matrix at the current state, dense and row-major (v1.2).
    //
    // The core returns the three blocks at once (step::ExtractSystemMatrices runs the same three
    // parameter passes kynema does), so each public getter recomputes all three and keeps one.
    // `which`: 0 = mass, 1 = stiffness, 2 = damping.
    //
    // The sparse matrices are n_dofs x n_dofs so that they share the system pattern; the structural
    // operator is only the top-left n_system_dofs block, which is what is copied here. Constraint
    // blocks are excluded (kynema assembles them in a separate pass too). The rows/columns of
    // constrained nodes are kept as-is: no elimination is performed at this layer.
    DenseMatrix DenseStructural(int which) const {
        const auto matrices = step::ExtractSystemMatrices(model, beams, state, params);
        const solver::SparseMat* matrix = which == 0   ? &matrices.mass
                                          : which == 1 ? &matrices.stiffness
                                                       : &matrices.damping;
        const auto n = static_cast<std::size_t>(model.Layout().n_system_dofs);
        DenseMatrix out;
        out.rows = n;
        out.cols = n;
        out.values.assign(n * n, 0.);
        for (std::size_t row = 0; row < n; ++row) {
            for (solver::SparseMat::InnerIterator it(*matrix, static_cast<int>(row)); it; ++it) {
                const auto col = static_cast<std::size_t>(it.col());
                if (col < n) out.values[(row * n) + col] = it.value();
            }
        }
        return out;
    }
};

//------------------------------------------------------------------------------
// Lifecycle
//------------------------------------------------------------------------------
BeamInterface::BeamInterface(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}
BeamInterface::~BeamInterface() = default;
BeamInterface::BeamInterface(BeamInterface&&) noexcept = default;
BeamInterface& BeamInterface::operator=(BeamInterface&&) noexcept = default;

//------------------------------------------------------------------------------
// InterfaceBuilder::Build  (friend access to BeamInterface::Impl / the private constructor)
//------------------------------------------------------------------------------
BeamInterface InterfaceBuilder::Build() const {
    if (beams_.empty() && nodes_.empty()) {
        throw std::runtime_error(
            "InterfaceBuilder::Build: no beam body and no standalone node was configured");
    }
    const SolutionInput& solution = solution_.Input();
    internal::ValidateSolutionInput(solution);

    auto impl = std::make_unique<BeamInterface::Impl>(solution_.Parameters());
    impl->gravity = {solution.gravity[0], solution.gravity[1], solution.gravity[2]};
    impl->model.gravity = impl->gravity;

    // 0) Standalone nodes FIRST. Node numbering is fixed here for the whole lifetime of the
    //    interface: the n-th AddNode() call becomes node n (which is what AddNode returned), and
    //    every beam node follows. Constraints and elements therefore reference final ids.
    for (const NodeInput& input : nodes_) {
        Node node = internal::MakeStandaloneNode(input);
        impl->model.AddNode(node);
        impl->nodes.push_back(node);
    }

    for (std::size_t body = 0; body < beams_.size(); ++body) {
        const BeamInput& input = beams_[body].Input();
        internal::ValidateBeamInput(input);

        // v1.3: two geometry entry points. A NON-EMPTY node list selects explicit geometry: the
        // caller (typically a Python/Julia layer that translated a YAML deck or an external tool's
        // output) has already computed the final discretisation, so the library must not
        // re-derive it -- no reference-line fit, no tangent-derived q0, no root placement, no
        // section refinement and no GL/GLL generator. Everything after this block -- node
        // numbering, element assembly, the root PrescribedBC and the state -- is shared with the
        // fitted path.
        const bool explicit_geometry = !input.nodes.empty();

        BodyData body_data;
        body_data.body_id = body;
        std::vector<Node> body_nodes;
        std::vector<BeamSection> sections;
        std::vector<std::array<double, 2>> quadrature;

        if (explicit_geometry) {
            // Nodes verbatim, including NodeInput::s (the element coordinate).
            body_nodes.reserve(input.nodes.size());
            body_data.node_xi.reserve(input.nodes.size());
            for (const NodeInput& node_input : input.nodes) {
                body_nodes.push_back(internal::MakeExplicitNode(node_input));
                body_data.node_xi.push_back((2. * node_input.s) - 1.);
            }

            // Sections as given; a reference twist is still applied to each supplied matrix at its
            // own s, because that rotation belongs to the section frame, not to the discretisation.
            sections = internal::BuildExplicitSections(input);

            // Quadrature as given (validated: non-empty, every xi in [-1, 1]).
            quadrature = input.quadrature;

            // RootInput::position / velocity / acceleration are deliberately NOT applied: explicit
            // nodes already carry their global coordinates and their own initial motion. The root
            // PrescribedBC below still applies, at the first explicit node.
        } else {
            // 1) Reference-line fit: node positions, unit tangents, q0 from the tangent.
            const auto geometry = internal::FitReferenceAxis(input);

            // 2) Refined section matrices (reference twist applied here) + the quadrature that
            //    integrates them.
            auto section_quadrature = internal::BuildSectionsAndQuadrature(input);

            // 3) Nodes, then the initial position/orientation and velocity/acceleration.
            body_nodes.reserve(geometry.node_xi.size());
            for (std::size_t i = 0; i < geometry.node_xi.size(); ++i) {
                Node node;
                node.s = 0.5 * (geometry.node_xi[i] + 1.);
                node.x0 = geometry.positions[i];
                node.q0 = geometry.q0[i];
                body_nodes.push_back(node);
            }
            internal::PositionBodyInSpace(input.root, body_nodes);

            body_data.node_xi = geometry.node_xi;
            sections = std::move(section_quadrature.sections);
            quadrature = std::move(section_quadrature.quadrature);
        }

        body_data.node_ids.reserve(body_nodes.size());
        for (const Node& node : body_nodes) {
            const auto id = impl->model.AddNode(node);
            impl->nodes.push_back(node);
            body_data.node_ids.push_back(id);
        }

        // 4) The beam element: the node numbering, the sections, the quadrature and the
        //    stiffness-proportional damping.
        BeamElement element;
        element.node_ids.reserve(body_data.node_ids.size());
        for (const auto id : body_data.node_ids) {
            element.node_ids.push_back(static_cast<std::uint32_t>(id));
        }
        element.sections = std::move(sections);
        element.quadrature = std::move(quadrature);
        element.mu = input.damping;
        const auto root_node = element.node_ids.front();
        impl->model.AddBeamElement(element);
        impl->elements.push_back(std::move(element));

        // 5) Root boundary condition (kynema Beam::SetupRootNode). "prescribe" is an ENFORCED
        //    motion, so it is a PrescribedBC even when the enforced displacement is zero -- which
        //    is what BeamBuilder::FixRoot() configures.
        if (input.root.prescribe) {
            Constraint constraint;
            constraint.type = ConstraintType::PrescribedBC;
            constraint.base = root_node;
            constraint.target = root_node;
            constraint.prescribed_u = internal::ToVec3(input.root.prescribed_displacement);
            constraint.prescribed_q = internal::ToQuat(input.root.prescribed_displacement);
            impl->model.AddConstraint(constraint);
            impl->constraints.push_back(constraint);
            body_data.prescribed_root_constraint_id = impl->constraints.size() - 1;
        }

        impl->inputs.push_back(input);
        impl->bodies.push_back(std::move(body_data));
    }

    // 6) Point masses and springs. Every node exists now, so the ids can finally be validated
    //    against the model. Validate the whole list before adding anything, so a bad descriptor
    //    cannot leave a half-populated model behind.
    const std::size_t num_nodes = impl->nodes.size();
    for (const auto& spec : mass_elements_) {
        if (spec.node >= num_nodes) {
            throw std::out_of_range(
                "InterfaceBuilder::Build: mass element node " + std::to_string(spec.node) +
                " does not exist (" + std::to_string(num_nodes) + " nodes)");
        }
    }
    for (const auto& spec : spring_elements_) {
        if (spec.node0 >= num_nodes || spec.node1 >= num_nodes) {
            throw std::out_of_range(
                "InterfaceBuilder::Build: spring element node " + std::to_string(spec.node0) +
                " -> " + std::to_string(spec.node1) + " references a node that does not exist (" +
                std::to_string(num_nodes) + " nodes)");
        }
        if (spec.node0 == spec.node1) {
            throw std::invalid_argument(
                "InterfaceBuilder::Build: spring element connects node " +
                std::to_string(spec.node0) + " to itself, so it has no direction");
        }
    }
    for (const auto& spec : mass_elements_) {
        MassElement element;
        element.node = static_cast<std::uint32_t>(spec.node);
        element.M_star = internal::ToMat6(spec.M_star);
        impl->model.AddMassElement(element);
        impl->mass_elements.push_back(element);
    }
    for (const auto& spec : spring_elements_) {
        SpringElement element;
        element.node0 = static_cast<std::uint32_t>(spec.node0);
        element.node1 = static_cast<std::uint32_t>(spec.node1);
        element.stiffness = spec.stiffness;
        element.undeformed_length = spec.undeformed_length;
        impl->model.AddSpringElement(element);
        impl->spring_elements.push_back(element);
    }

    // 7) Freeze the dof layout / sparsity pattern, build the element views, initialise the state.
    impl->FinalizeModel();
    impl->state.InitFromModel(impl->model);
    impl->lambda.assign(static_cast<std::size_t>(impl->model.Layout().n_constraint_dofs), 0.);

    return BeamInterface(std::move(impl));
}

// kynema's BeamBuilder::Build(Model&) puts one beam into a shared model. libgebt's equivalent
// single-body entry point goes through the same InterfaceBuilder::Build path, so a beam built
// standalone and the same beam built as body 0 of a multi-body model are identical.
BeamInterface BeamBuilder::BuildIndependent() const {
    InterfaceBuilder builder;
    builder.Beam(0) = *this;
    return builder.Build();
}

//------------------------------------------------------------------------------
// Stepping
//------------------------------------------------------------------------------
bool BeamInterface::Step() {
    if (!impl_ || impl_->nodes.empty()) {
        throw std::runtime_error("BeamInterface::Step: no model (interface was moved from)");
    }

    step::StepResult result;
    if (impl_->params.is_dynamic_solve) {
        // Dynamic: one generalized-alpha step, no load stepping.
        result = step::SolveStep(impl_->model, impl_->beams, impl_->sparsity, impl_->state,
                                 impl_->lambda, impl_->params);
        impl_->last.solve_attempts = 1;
    } else {
        // Static: kynema's Step() load bisection, implemented in the core (step::Step). The core
        // reports the result of the last attempt and the load factor it settled on, not the number
        // of attempts, so the count here is the observable one: exactly one when the step
        // converged immediately at full load, otherwise the whole retry budget (either exhausted,
        // or a reduced-factor success was carried back to full load).
        result = step::Step(impl_->model, impl_->beams, impl_->sparsity, impl_->state,
                            impl_->lambda, impl_->params);
        impl_->last.solve_attempts =
            (result.converged && result.load_factor == 1.) ? 1 : impl_->params.static_load_retries;
    }

    impl_->last.converged = result.converged;
    impl_->last.load_factor = result.load_factor;
    impl_->last.iterations = result.iterations > 0 ? static_cast<std::size_t>(result.iterations) : 0;
    impl_->last.convergence_err = std::move(result.convergence_err);
    impl_->stepped = true;
    return result.converged;
}

const StepDiagnostics& BeamInterface::LastStep() const noexcept {
    static const StepDiagnostics kEmpty{};
    return impl_ ? impl_->last : kEmpty;
}

//------------------------------------------------------------------------------
// Save / restore
//------------------------------------------------------------------------------
void BeamInterface::SaveState() {
    if (!impl_) throw std::runtime_error("BeamInterface::SaveState: moved-from interface");
    impl_->state_save = impl_->state;
    impl_->lambda_save = impl_->lambda;
    impl_->constraints_save = impl_->model.GetConstraints();
    impl_->has_save = true;
}

void BeamInterface::RestoreState() {
    if (!impl_) throw std::runtime_error("BeamInterface::RestoreState: moved-from interface");
    if (!impl_->has_save) {
        throw std::runtime_error("BeamInterface::RestoreState: SaveState() was never called");
    }
    impl_->state = impl_->state_save;
    impl_->lambda = impl_->lambda_save;

    // The prescribed boundary values are part of the saved configuration too: a caller that moved
    // a prescribed root between SaveState() and RestoreState() expects the old values back.
    const std::size_t n = std::min(impl_->constraints_save.size(), impl_->constraints.size());
    for (std::size_t i = 0; i < n; ++i) {
        impl_->constraints[i].prescribed_u = impl_->constraints_save[i].prescribed_u;
        impl_->constraints[i].prescribed_q = impl_->constraints_save[i].prescribed_q;
    }
    auto& model_constraints = impl_->model.GetConstraints();
    const std::size_t m = std::min(impl_->constraints_save.size(), model_constraints.size());
    for (std::size_t i = 0; i < m; ++i) {
        model_constraints[i].prescribed_u = impl_->constraints_save[i].prescribed_u;
        model_constraints[i].prescribed_q = impl_->constraints_save[i].prescribed_q;
    }
}

//------------------------------------------------------------------------------
// Node data
//------------------------------------------------------------------------------
std::size_t BeamInterface::NumNodes() const noexcept {
    return impl_ ? impl_->nodes.size() : 0;
}

std::size_t BeamInterface::NumBodies() const noexcept { return impl_ ? impl_->bodies.size() : 0; }

NodeData BeamInterface::GetNode(std::size_t node) const {
    if (!impl_) throw std::runtime_error("BeamInterface::GetNode: moved-from interface");
    if (node >= impl_->nodes.size()) {
        throw std::out_of_range("BeamInterface::GetNode: node " + std::to_string(node) +
                                " is out of range (" + std::to_string(impl_->nodes.size()) +
                                " nodes)");
    }
    NodeData data(node);
    data.GetMotion(impl_->state);
    // Surface the load currently applied through the state as well: a caller that reads a node
    // back gets the whole row, not just the motion half of it.
    const Vec6& f = impl_->state.f[node];
    for (std::size_t c = 0; c < 6; ++c) data.loads[c] = f(static_cast<Eigen::Index>(c));
    return data;
}

// interface.hpp documents GetNodes() as throwing nothing: a moved-from interface therefore reads
// back as an empty model (NumNodes() == 0) instead of throwing.
std::vector<NodeData> BeamInterface::GetNodes() const {
    std::vector<NodeData> nodes;
    nodes.reserve(NumNodes());
    for (std::size_t i = 0; i < NumNodes(); ++i) nodes.push_back(GetNode(i));
    return nodes;
}

// v1.2: write one node's initial velocity/acceleration straight into the current State
// (state/state.hpp:33). These are State setters, not model setters: nothing is rebuilt, and a later
// SaveState() captures them because SaveState() copies the whole State.
void BeamInterface::SetNodeVelocity(std::size_t node, const Vector6& velocity) {
    if (!impl_) throw std::runtime_error("BeamInterface::SetNodeVelocity: moved-from interface");
    if (node >= impl_->nodes.size()) {
        throw std::out_of_range("BeamInterface::SetNodeVelocity: node " + std::to_string(node) +
                                " is out of range (" + std::to_string(impl_->nodes.size()) +
                                " nodes)");
    }
    impl_->state.v[node] = internal::ToVec6(velocity);
}

void BeamInterface::SetNodeAcceleration(std::size_t node, const Vector6& acceleration) {
    if (!impl_) {
        throw std::runtime_error("BeamInterface::SetNodeAcceleration: moved-from interface");
    }
    if (node >= impl_->nodes.size()) {
        throw std::out_of_range("BeamInterface::SetNodeAcceleration: node " + std::to_string(node) +
                                " is out of range (" + std::to_string(impl_->nodes.size()) +
                                " nodes)");
    }
    impl_->state.vd[node] = internal::ToVec6(acceleration);
}

BodyData BeamInterface::GetBody(std::size_t body) const {
    if (!impl_) throw std::runtime_error("BeamInterface::GetBody: moved-from interface");
    if (body >= impl_->bodies.size()) {
        throw std::out_of_range("BeamInterface::GetBody: body " + std::to_string(body) +
                                " is out of range (" + std::to_string(impl_->bodies.size()) +
                                " bodies)");
    }
    return impl_->bodies[body];
}

const BeamInput& BeamInterface::GetBeamInput(std::size_t body) const {
    if (!impl_) throw std::runtime_error("BeamInterface::GetBeamInput: moved-from interface");
    if (body >= impl_->inputs.size()) {
        throw std::out_of_range("BeamInterface::GetBeamInput: body " + std::to_string(body) +
                                " is out of range (" + std::to_string(impl_->inputs.size()) +
                                " bodies)");
    }
    return impl_->inputs[body];
}

//------------------------------------------------------------------------------
// Node numbering helpers
//------------------------------------------------------------------------------
std::size_t BeamInterface::RootNode(std::size_t body) const { return NodesOfBody(body).front(); }

std::size_t BeamInterface::TipNode(std::size_t body) const { return NodesOfBody(body).back(); }

const std::vector<std::size_t>& BeamInterface::NodesOfBody(std::size_t body) const {
    if (!impl_) throw std::runtime_error("BeamInterface::NodesOfBody: moved-from interface");
    if (body >= impl_->bodies.size()) {
        throw std::out_of_range("BeamInterface::NodesOfBody: body " + std::to_string(body) +
                                " is out of range (" + std::to_string(impl_->bodies.size()) +
                                " bodies)");
    }
    return impl_->bodies[body].node_ids;
}

std::size_t BeamInterface::NodeAt(double s, std::size_t body) const {
    if (!impl_) throw std::runtime_error("BeamInterface::NodeAt: moved-from interface");
    if (body >= impl_->bodies.size()) {
        throw std::out_of_range("BeamInterface::NodeAt: body " + std::to_string(body) +
                                " is out of range (" + std::to_string(impl_->bodies.size()) +
                                " bodies)");
    }
    if (!(s >= 0. && s <= 1.)) {
        throw std::out_of_range("BeamInterface::NodeAt: s " + std::to_string(s) +
                                " is outside [0, 1]");
    }
    const BodyData& data = impl_->bodies[body];
    std::size_t best = 0;
    double best_distance = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < data.node_xi.size(); ++i) {
        const double node_s = 0.5 * (data.node_xi[i] + 1.);
        const double distance = std::abs(node_s - s);
        if (distance < best_distance) {
            best_distance = distance;
            best = i;
        }
    }
    return data.node_ids[best];
}

//------------------------------------------------------------------------------
// Loads
//------------------------------------------------------------------------------
void BeamInterface::SetNodeLoad(std::size_t node, const Vector6& loads) {
    if (!impl_) throw std::runtime_error("BeamInterface::SetNodeLoad: moved-from interface");
    if (node >= impl_->nodes.size()) {
        throw std::out_of_range("BeamInterface::SetNodeLoad: node " + std::to_string(node) +
                                " is out of range");
    }
    impl_->state.f[node] = internal::ToVec6(loads);
}

void BeamInterface::AddNodeLoad(std::size_t node, const Vector6& loads) {
    if (!impl_) throw std::runtime_error("BeamInterface::AddNodeLoad: moved-from interface");
    if (node >= impl_->nodes.size()) {
        throw std::out_of_range("BeamInterface::AddNodeLoad: node " + std::to_string(node) +
                                " is out of range");
    }
    impl_->state.f[node] += internal::ToVec6(loads);
}

void BeamInterface::SetLoad(double s, const Vector6& loads, std::size_t body) {
    if (!impl_) throw std::runtime_error("BeamInterface::SetLoad: moved-from interface");
    if (body >= impl_->bodies.size()) {
        throw std::out_of_range("BeamInterface::SetLoad: body " + std::to_string(body) +
                                " is out of range");
    }
    if (!(s >= 0. && s <= 1.)) {
        throw std::invalid_argument("BeamInterface::SetLoad: s " + std::to_string(s) +
                                    " is outside [0, 1]");
    }
    const BodyData& data = impl_->bodies[body];
    const auto weights = internal::NodeInterpolationWeights(s, data.node_xi);
    const Vec6 load = internal::ToVec6(loads);
    for (std::size_t i = 0; i < data.node_ids.size(); ++i) {
        impl_->state.f[data.node_ids[i]] = weights[i] * load;
    }
}

void BeamInterface::AddLoad(double s, const Vector6& loads, std::size_t body) {
    if (!impl_) throw std::runtime_error("BeamInterface::AddLoad: moved-from interface");
    if (body >= impl_->bodies.size()) {
        throw std::out_of_range("BeamInterface::AddLoad: body " + std::to_string(body) +
                                " is out of range");
    }
    if (!(s >= 0. && s <= 1.)) {
        throw std::invalid_argument("BeamInterface::AddLoad: s " + std::to_string(s) +
                                    " is outside [0, 1]");
    }
    const BodyData& data = impl_->bodies[body];
    const auto weights = internal::NodeInterpolationWeights(s, data.node_xi);
    const Vec6 load = internal::ToVec6(loads);
    for (std::size_t i = 0; i < data.node_ids.size(); ++i) {
        impl_->state.f[data.node_ids[i]] += weights[i] * load;
    }
}

void BeamInterface::SetTipLoad(const Vector6& loads, std::size_t body) { SetLoad(1., loads, body); }

void BeamInterface::SetTipLoad(std::size_t component, double value, std::size_t body) {
    if (component >= 6) {
        throw std::out_of_range("BeamInterface::SetTipLoad: component " + std::to_string(component) +
                                " is out of range (0..5)");
    }
    Vector6 loads{0., 0., 0., 0., 0., 0.};
    loads[component] = value;
    SetTipLoad(loads, body);
}

void BeamInterface::ClearLoads() {
    if (!impl_) throw std::runtime_error("BeamInterface::ClearLoads: moved-from interface");
    impl_->state.ZeroForces();
}

//------------------------------------------------------------------------------
// Constraints
//------------------------------------------------------------------------------
std::size_t BeamInterface::AddConstraint(const ConstraintInput& input) {
    if (!impl_) throw std::runtime_error("BeamInterface::AddConstraint: moved-from interface");
    if (impl_->stepped) {
        throw std::runtime_error(
            "BeamInterface::AddConstraint: the dof layout and sparsity pattern are frozen after "
            "the first Step()");
    }

    const std::size_t num_nodes = impl_->nodes.size();
    const auto require_node = [num_nodes](std::size_t node, const char* role) {
        if (node >= num_nodes) {
            throw std::out_of_range(std::string{"BeamInterface::AddConstraint: "} + role +
                                    " node " + std::to_string(node) + " does not exist (" +
                                    std::to_string(num_nodes) + " nodes)");
        }
    };
    const auto reference_offset = [&](std::size_t base, std::size_t target) {
        return impl_->nodes[target].x0 - impl_->nodes[base].x0;
    };

    Constraint constraint;
    switch (input.kind) {
        case ConstraintKind::Fixed: {
            // A single-node constraint ignores node_b. Only reject a genuinely different second
            // node: the factories mirror node_a into node_b, and a brace-initialised
            // ConstraintInput leaves it at 0, which is also the default for node 0.
            if (input.node_b != input.node_a && input.node_b != 0) {
                throw std::invalid_argument(
                    "BeamInterface::AddConstraint: a Fixed constraint takes one node");
            }
            require_node(input.node_a, "constrained");
            constraint.type = ConstraintType::FixedBC;
            constraint.base = static_cast<std::uint32_t>(input.node_a);
            constraint.target = constraint.base;
            // There is no second node to derive a gap from, so the default X0 is zero (kynema's
            // AddFixedBC likewise leaves it zero; it cancels out of the residual anyway).
            constraint.offset = input.derive_offset ? Vec3::Zero() : internal::ToVec3(input.offset);
            break;
        }
        case ConstraintKind::Prescribed: {
            if (input.node_b != input.node_a && input.node_b != 0) {
                throw std::invalid_argument(
                    "BeamInterface::AddConstraint: a Prescribed constraint takes one node");
            }
            require_node(input.node_a, "constrained");
            constraint.type = ConstraintType::PrescribedBC;
            constraint.base = static_cast<std::uint32_t>(input.node_a);
            constraint.target = constraint.base;
            constraint.offset = input.derive_offset ? Vec3::Zero() : internal::ToVec3(input.offset);
            constraint.prescribed_u = internal::ToVec3(input.prescribed_u);
            constraint.prescribed_q = internal::ToQuat(input.prescribed_q);
            break;
        }
        case ConstraintKind::RigidJoint: {
            require_node(input.node_a, "base");
            require_node(input.node_b, "target");
            constraint.type = ConstraintType::RigidJoint;
            constraint.base = static_cast<std::uint32_t>(input.node_a);
            constraint.target = static_cast<std::uint32_t>(input.node_b);
            constraint.offset = input.derive_offset ? reference_offset(input.node_a, input.node_b)
                                                    : internal::ToVec3(input.offset);
            break;
        }
        case ConstraintKind::RevoluteJoint: {
            require_node(input.node_a, "base");
            require_node(input.node_b, "target");
            const Vec3 axis = internal::ToVec3(input.axis);
            const Vec3 offset = input.derive_offset ? reference_offset(input.node_a, input.node_b)
                                                    : internal::ToVec3(input.offset);
            // The core's RevoluteJointAxis falls back to the normalised reference offset when the
            // axis is exactly zero (kynema constraints.hpp:301-303); only when BOTH are zero is
            // there no hinge direction at all, and that is a self-inconsistent constraint.
            if (axis.norm() == 0. && offset.norm() == 0.) {
                throw std::invalid_argument(
                    "BeamInterface::AddConstraint: revolute joint has a zero axis and a zero "
                    "reference offset, so it has no hinge direction");
            }
            constraint.type = ConstraintType::RevoluteJoint;
            constraint.base = static_cast<std::uint32_t>(input.node_a);
            constraint.target = static_cast<std::uint32_t>(input.node_b);
            constraint.axis = axis;
            constraint.offset = offset;
            break;
        }
        case ConstraintKind::RotationControl: {
            require_node(input.node_a, "base");
            require_node(input.node_b, "target");
            // Deliberately no zero-axis check: Model::AddRotationControl does not reject one either,
            // and the constraint normalises the axis when it evaluates the residual
            // (solver/constraints.cpp:92-96). Rejecting it here would make the facade stricter than
            // the capability it exposes, which is exactly what the revolute-vs-rotation-control
            // difference in kynema is not.
            constraint.type = ConstraintType::RotationControl;
            constraint.base = static_cast<std::uint32_t>(input.node_a);
            constraint.target = static_cast<std::uint32_t>(input.node_b);
            constraint.axis = internal::ToVec3(input.axis);
            constraint.offset = input.derive_offset ? reference_offset(input.node_a, input.node_b)
                                                    : internal::ToVec3(input.offset);
            break;
        }
        case ConstraintKind::SphericalJoint: {
            require_node(input.node_a, "base");
            require_node(input.node_b, "target");
            constraint.type = ConstraintType::RigidJoint6DOFsTo3DOFs;
            constraint.base = static_cast<std::uint32_t>(input.node_a);
            constraint.target = static_cast<std::uint32_t>(input.node_b);
            // Model::AddRigidJoint6DOFsTo3DOFs has no offset argument: it ALWAYS derives
            // X0 = x0_target - x0_base, so derive_offset/offset have no meaning for this kind. The
            // facade mirrors that exactly instead of letting a caller pin an X0 the core overload
            // cannot honour (documented on ConstraintInput::SphericalJoint).
            constraint.offset = reference_offset(input.node_a, input.node_b);
            break;
        }
        case ConstraintKind::RevoluteJointTorque: {
            require_node(input.node_a, "base");
            require_node(input.node_b, "target");
            constraint.type = ConstraintType::RevoluteJoint;
            constraint.base = static_cast<std::uint32_t>(input.node_a);
            constraint.target = static_cast<std::uint32_t>(input.node_b);
            // Same axis and X0 semantics as Model::AddRevoluteJoint(base, target, axis, torque):
            // the axis is stored untouched (normalised at evaluation, with the normalised reference
            // offset as the zero-axis fallback), and X0 defaults to the reference gap. No extra
            // validation here -- the low-level overload accepts a zero axis at build time and only
            // the first residual evaluation rejects a hinge with neither an axis nor an offset.
            constraint.axis = internal::ToVec3(input.axis);
            constraint.offset = input.derive_offset ? reference_offset(input.node_a, input.node_b)
                                                    : internal::ToVec3(input.offset);
            break;
        }
    }

    // Constraints that read a drive signal through Constraint::control (a raw pointer the core
    // dereferences on every residual evaluation) get a slot in Impl::controls -- a std::deque,
    // whose push_back never invalidates the existing slots -- and the constraint keeps that slot's
    // address. A RotationControl reads a commanded ANGLE; a RevoluteJointTorque reads an applied
    // TORQUE (solver/assembler.cpp:146-160). A plain RevoluteJoint deliberately leaves
    // control == nullptr: it is a free hinge, and SetConstraintControl must reject it.
    if (input.kind == ConstraintKind::RotationControl ||
        input.kind == ConstraintKind::RevoluteJointTorque) {
        impl_->controls.push_back(input.control);
        constraint.control = &impl_->controls.back();
    }

    // Model::Finalize() is one-shot, so appending to the finalized model would leave the new rows
    // out of the dof layout and the lambda columns out of the sparsity pattern. Rebuilding the
    // core Model from the reference data gives the constraint its rows and keeps the node dofs
    // (and therefore the State) untouched.
    impl_->constraints.push_back(constraint);
    impl_->RebuildModel();
    return impl_->constraints.size() - 1;
}

std::size_t BeamInterface::NumConstraints() const noexcept {
    return impl_ ? impl_->model.GetConstraints().size() : 0;
}

void BeamInterface::SetConstraintDisplacement(std::size_t constraint, const Pose& u) {
    if (!impl_) {
        throw std::runtime_error("BeamInterface::SetConstraintDisplacement: moved-from interface");
    }
    // Specific contract from interface.hpp: no such constraint -> runtime_error, a constraint of
    // the wrong type -> out_of_range. The core's SetPrescribedDisplacement orders these the other
    // way round, so check before calling it.
    if (constraint >= impl_->constraints.size()) {
        throw std::runtime_error(
            "BeamInterface::SetConstraintDisplacement: no constraint with id " +
            std::to_string(constraint) +
            " (prescribed root motion was not enabled?)");
    }
    if (impl_->constraints[constraint].type != ConstraintType::PrescribedBC) {
        throw std::out_of_range(
            "BeamInterface::SetConstraintDisplacement: constraint " + std::to_string(constraint) +
            " is not a Prescribed constraint");
    }

    const Vec3 prescribed_u = internal::ToVec3(u);
    const Quat prescribed_q = internal::ToQuat(u);
    impl_->constraints[constraint].prescribed_u = prescribed_u;
    impl_->constraints[constraint].prescribed_q = prescribed_q;
    impl_->model.SetPrescribedDisplacement(static_cast<std::uint32_t>(constraint), prescribed_u,
                                           prescribed_q);
}

void BeamInterface::SetConstraintControl(std::size_t constraint, double value) {
    if (!impl_) throw std::runtime_error("BeamInterface::SetConstraintControl: moved-from interface");
    if (constraint >= impl_->constraints.size()) {
        throw std::out_of_range("BeamInterface::SetConstraintControl: no constraint with id " +
                                std::to_string(constraint));
    }
    Constraint& c = impl_->constraints[constraint];
    // Two facade kinds carry a control signal: RotationControl (a commanded angle) and
    // RevoluteJointTorque (an applied torque). Both live in the model as different core types --
    // RotationControl and RevoluteJoint respectively -- so the TEST is on the type plus the control
    // slot, not on the type alone: a plain ConstraintKind::RevoluteJoint has the same core type as
    // RevoluteJointTorque (ConstraintType::RevoluteJoint) but no slot (AddConstraint leaves
    // control == nullptr), and it must be rejected as an out_of_range, per the documented contract.
    const bool has_control =
        c.type == ConstraintType::RotationControl ||
        (c.type == ConstraintType::RevoluteJoint && c.control != nullptr);
    if (!has_control) {
        throw std::out_of_range(
            "BeamInterface::SetConstraintControl: constraint " + std::to_string(constraint) +
            " is not a RotationControl or RevoluteJointTorque constraint");
    }
    // The slot lives in Impl::controls (see AddConstraint), and the model holds the same address,
    // so writing here is what the next residual evaluation reads. No solver rebuild is needed: the
    // value is an external drive signal, not part of the model's structure.
    if (c.control == nullptr) {
        throw std::runtime_error(
            "BeamInterface::SetConstraintControl: constraint " + std::to_string(constraint) +
            " has no control storage (internal error)");
    }
    *c.control = value;
}

std::vector<double> BeamInterface::GetConstraintLoads(std::size_t constraint) const {
    if (!impl_ || constraint >= impl_->model.GetConstraints().size()) return {};
    const Constraint& c = impl_->model.GetConstraints()[constraint];
    const int rows = NumRowsForConstraint(c.type);
    const int begin = c.row_begin - impl_->model.Layout().n_system_dofs;
    std::vector<double> loads(static_cast<std::size_t>(rows), 0.);
    for (int r = 0; r < rows; ++r) {
        const int index = begin + r;
        if (index >= 0 && static_cast<std::size_t>(index) < impl_->lambda.size()) {
            loads[static_cast<std::size_t>(r)] = impl_->lambda[static_cast<std::size_t>(index)];
        }
    }
    return loads;
}

void BeamInterface::GetConstraintLoads(std::vector<double>& out) const {
    if (!impl_) {
        out.clear();
        return;
    }
    out = impl_->lambda;
}

std::size_t BeamInterface::NumConstraintDofs() const noexcept {
    return impl_ ? impl_->lambda.size() : 0;
}

//------------------------------------------------------------------------------
// Structural matrices (v1.2)
//------------------------------------------------------------------------------
// One call per accessor: the core's ExtractSystemMatrices runs the three kynema parameter passes
// together, so Impl::DenseStructural computes all three and keeps the requested one. See the
// section comment in include/gebt/api/interface.hpp for what is (and is not) in these blocks.
DenseMatrix BeamInterface::GetMassMatrix() const {
    if (!impl_) throw std::runtime_error("BeamInterface::GetMassMatrix: moved-from interface");
    return impl_->DenseStructural(0);
}

DenseMatrix BeamInterface::GetStiffnessMatrix() const {
    if (!impl_) throw std::runtime_error("BeamInterface::GetStiffnessMatrix: moved-from interface");
    return impl_->DenseStructural(1);
}

DenseMatrix BeamInterface::GetDampingMatrix() const {
    if (!impl_) throw std::runtime_error("BeamInterface::GetDampingMatrix: moved-from interface");
    return impl_->DenseStructural(2);
}

//------------------------------------------------------------------------------
// Solver parameters
//------------------------------------------------------------------------------
double BeamInterface::TimeStepSize() const noexcept { return impl_ ? impl_->params.h : 0.; }

double BeamInterface::Time() const noexcept {
    if (!impl_) return 0.;
    return static_cast<double>(impl_->state.time_step) * impl_->params.h;
}

std::size_t BeamInterface::TimeStepIndex() const noexcept {
    return impl_ ? impl_->state.time_step : 0;
}

}  // namespace gebt::api
