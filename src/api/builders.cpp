// Fluent builders: BeamBuilder and SolutionBuilder setters, plus InterfaceBuilder's accessors.
//
// The terminal calls -- BeamBuilder::BuildIndependent() and InterfaceBuilder::Build() -- live in
// src/api/interface.cpp together with BeamInterface::Impl, because they construct a
// BeamInterface and therefore need both the private nested Impl and BeamInterface's private
// constructor (InterfaceBuilder is its friend). Everything else is the thin
// setter/validate/getter layer kynema's components/*_builder.cpp files are.
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

#include "gebt/api/builders.hpp"
#include "gebt/state/integrator.hpp"

#include "internal.hpp"

namespace gebt::api {

//------------------------------------------------------------------------------
// BeamBuilder: every setter returns *this and stores the value verbatim. Nothing is validated
// here except the cheap range checks the header documents as eager (SolutionBuilder's time step,
// damping factor and retry budget); the rest is validated in Build(), where the whole input is
// visible at once.
//------------------------------------------------------------------------------
BeamBuilder& BeamBuilder::SetElementOrder(std::size_t element_order) {
    input_.element_order = element_order;
    return *this;
}

BeamBuilder& BeamBuilder::SetQuadratureRule(QuadratureRule rule) {
    input_.quadrature_rule = rule;
    return *this;
}

BeamBuilder& BeamBuilder::SetQuadratureStyle(QuadratureStyle style) {
    input_.quadrature_style = style;
    return *this;
}

BeamBuilder& BeamBuilder::SetSectionRefinement(std::size_t refinement) {
    input_.section_refinement = refinement;
    return *this;
}

BeamBuilder& BeamBuilder::AddRefAxisPoint(double s, const Vector3& position) {
    input_.ref_axis.push_back(RefAxisPointInput{s, position});
    return *this;
}

BeamBuilder& BeamBuilder::ClearRefAxisPoints() {
    input_.ref_axis.clear();
    return *this;
}

BeamBuilder& BeamBuilder::AddRefAxisTwist(double s, double twist) {
    input_.twist.push_back(RefAxisTwistInput{s, twist});
    return *this;
}

BeamBuilder& BeamBuilder::AddSection(double s, const Matrix6& mass, const Matrix6& stiffness) {
    input_.sections.push_back(SectionInput{s, mass, stiffness});
    return *this;
}

BeamBuilder& BeamBuilder::ClearSections() {
    input_.sections.clear();
    return *this;
}

// v1.3 explicit geometry: both setters REPLACE (the header documents Set* semantics), so a caller
// can rebuild a discretisation in place. Nothing is validated here -- Build() sees the whole input.
BeamBuilder& BeamBuilder::SetExplicitNodes(std::vector<NodeInput> nodes) {
    input_.nodes = std::move(nodes);
    return *this;
}

BeamBuilder& BeamBuilder::SetExplicitQuadrature(std::vector<std::array<double, 2>> quadrature) {
    input_.quadrature = std::move(quadrature);
    return *this;
}

BeamBuilder& BeamBuilder::SetDampingProperties(const Vector6& mu) {
    input_.damping = mu;
    return *this;
}

// FixRoot is documented as PrescribeRootMotion(identity): the root is constrained by a
// PrescribedBC whose enforced relative displacement is zero, which is exactly kynema's
// PrescribedRootMotion(true) with the default (identity) displacement.
BeamBuilder& BeamBuilder::FixRoot() { return PrescribeRootMotion({0., 0., 0., 1., 0., 0., 0.}); }

BeamBuilder& BeamBuilder::PrescribeRootMotion(const Pose& u) {
    input_.root.prescribe = true;
    input_.root.prescribed_displacement = u;
    return *this;
}

BeamBuilder& BeamBuilder::FreeRoot() {
    input_.root.prescribe = false;
    return *this;
}

BeamBuilder& BeamBuilder::SetRootPosition(const Pose& position) {
    input_.root.position = position;
    return *this;
}

BeamBuilder& BeamBuilder::SetRootVelocity(const Vector6& velocity, bool sets_acceleration) {
    input_.root.velocity = velocity;
    input_.root.velocity_sets_acceleration = sets_acceleration;
    return *this;
}

BeamBuilder& BeamBuilder::SetRootAcceleration(const Vector6& acceleration) {
    input_.root.acceleration = acceleration;
    return *this;
}

const BeamInput& BeamBuilder::Input() const noexcept { return input_; }

//------------------------------------------------------------------------------
// SolutionBuilder
//------------------------------------------------------------------------------
SolutionBuilder& SolutionBuilder::EnableStaticSolve() {
    input_.dynamic = false;
    return *this;
}

SolutionBuilder& SolutionBuilder::EnableDynamicSolve() {
    input_.dynamic = true;
    return *this;
}

// kynema solution_builder.cpp:38 throws out_of_range for a non-positive time step; same check.
SolutionBuilder& SolutionBuilder::SetTimeStep(double time_step) {
    if (!(time_step > 0.) || !std::isfinite(time_step)) {
        throw std::out_of_range("SolutionBuilder::SetTimeStep: time step must be finite and > 0");
    }
    input_.time_step = time_step;
    return *this;
}

SolutionBuilder& SolutionBuilder::SetDampingFactor(double rho_inf) {
    if (!(rho_inf >= 0. && rho_inf <= 1.)) {
        throw std::out_of_range("SolutionBuilder::SetDampingFactor: rho_inf must lie in [0, 1]");
    }
    input_.rho_inf = rho_inf;
    return *this;
}

SolutionBuilder& SolutionBuilder::SetMaximumNonlinearIterations(std::size_t max_iter) {
    input_.max_iter = max_iter;
    return *this;
}

SolutionBuilder& SolutionBuilder::SetAbsoluteErrorTolerance(double atol) {
    if (!std::isfinite(atol) || atol < 0.) {
        throw std::out_of_range(
            "SolutionBuilder::SetAbsoluteErrorTolerance: tolerance must be finite and >= 0");
    }
    input_.atol = atol;
    return *this;
}

SolutionBuilder& SolutionBuilder::SetRelativeErrorTolerance(double rtol) {
    if (!std::isfinite(rtol) || rtol < 0.) {
        throw std::out_of_range(
            "SolutionBuilder::SetRelativeErrorTolerance: tolerance must be finite and >= 0");
    }
    input_.rtol = rtol;
    return *this;
}

SolutionBuilder& SolutionBuilder::SetTolerances(double atol, double rtol) {
    SetAbsoluteErrorTolerance(atol);
    SetRelativeErrorTolerance(rtol);
    return *this;
}

SolutionBuilder& SolutionBuilder::SetStaticLoadRetries(std::size_t retries) {
    if (retries < 1) {
        throw std::invalid_argument("SolutionBuilder::SetStaticLoadRetries: retries must be >= 1");
    }
    input_.static_load_retries = retries;
    return *this;
}

SolutionBuilder& SolutionBuilder::SetGravity(const Vector3& gravity) {
    input_.gravity = gravity;
    return *this;
}

const SolutionInput& SolutionBuilder::Input() const noexcept { return input_; }

// Consumes the accumulated input once, into the solver's own parameter object. Validation is
// repeated here because Parameters() is also the last chance to catch a value a future setter
// forgot to check.
gebt::StepParameters SolutionBuilder::Parameters() const {
    internal::ValidateSolutionInput(input_);
    return gebt::StepParameters(input_.dynamic, input_.max_iter, input_.time_step, input_.rho_inf,
                                input_.atol, input_.rtol, input_.static_load_retries);
}

//------------------------------------------------------------------------------
// InterfaceBuilder accessors
//------------------------------------------------------------------------------
SolutionBuilder& InterfaceBuilder::Solution() noexcept { return solution_; }

BeamBuilder& InterfaceBuilder::Beam(std::size_t body) {
    if (body > beams_.size()) {
        throw std::out_of_range(
            "InterfaceBuilder::Beam: body " + std::to_string(body) + " is out of range (" +
            std::to_string(beams_.size()) + " configured; bodies must be added in order)");
    }
    if (body == beams_.size()) beams_.emplace_back();
    return beams_[body];
}

std::size_t InterfaceBuilder::BeamCount() const noexcept { return beams_.size(); }

//------------------------------------------------------------------------------
// InterfaceBuilder: standalone nodes and elements
//------------------------------------------------------------------------------
// The id returned to the caller is the FINAL global id: Build() creates the standalone nodes first,
// in this order, so the n-th AddNode call always becomes node n no matter when the beams were
// configured. Storing the NodeInput (POD) keeps this header Eigen-free.
std::size_t InterfaceBuilder::AddNode(const NodeInput& node) {
    nodes_.push_back(node);
    return nodes_.size() - 1;
}

std::size_t InterfaceBuilder::NodeCount() const noexcept { return nodes_.size(); }

InterfaceBuilder& InterfaceBuilder::AddMassElement(std::size_t node, const Matrix6& M_star) {
    mass_elements_.push_back(MassElementSpec{node, M_star});
    return *this;
}

InterfaceBuilder& InterfaceBuilder::AddSpringElement(std::size_t node0, std::size_t node1,
                                                     double stiffness,
                                                     double undeformed_length) {
    spring_elements_.push_back(SpringElementSpec{node0, node1, stiffness, undeformed_length});
    return *this;
}

}  // namespace gebt::api
