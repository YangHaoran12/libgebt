// Acceptance test 2: build the SAME physical model twice -- once through the public api facade
// (gebt/api/gebt.hpp) and once through the low-level Model / elements::Beams / State / step API --
// run both, and compare every node's motion plus the constraint multipliers. Covers all four
// ConstraintKind values:
//
//   a) single beam, Fixed root             (api ConstraintKind::Fixed           vs Model::AddFixedBC)
//   b) single beam, Prescribed root        (api PrescribeRootMotion + SetConstraintDisplacement
//                                           vs Model::AddPrescribedBC + SetPrescribedDisplacement)
//   c) two beams joined by a RigidJoint    (api AddConstraint                vs Model::AddRigidJoint)
//   d) two beams joined by a RevoluteJoint (api AddConstraint                vs Model::AddRevoluteJoint)
//
// Why the tolerance is 1e-10 and not bit-exact: the two models are built by different code paths, so
// two ulp-level differences survive on purpose:
//   * the facade's WholeBeam+GaussLegendre quadrature recomputes each abscissa as 2*s-1 from the
//     section location, so it can differ from GetGlLocations() by one ulp;
//   * the facade's refined section list has one section per quadrature point (each an exact copy
//     of the user section), while the hand-built model interpolates linearly between the two user
//     sections -- (1-alpha)*M + alpha*M differs from M by a fraction of an ulp.
// Both are ~1e-16 relative perturbations of the same discrete model, i.e. orders of magnitude below
// the acceptance tolerance. Everything else (node numbering, constraint order and row offsets,
// loads, solver parameters, step sequence) is identical, so the comparison really is "same model,
// same solver, same answer".
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "gebt/api/gebt.hpp"
#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/math/quaternion.hpp"
#include "gebt/model/model.hpp"
#include "gebt/state/state.hpp"
#include "gebt/step/step.hpp"

namespace {

using namespace gebt;

constexpr std::size_t kNodes = 6;
constexpr double kLength = 10.;
constexpr double kTimeStep = 1e-3;
// SetSectionRefinement(kNodes - 1) with the Gauss-Legendre rule over the whole beam is a
// (kNodes - 1) + 1 = kNodes point GL rule.
constexpr std::size_t kQuadratureOrder = kNodes;
constexpr double kCompareAtol = 1e-10;
constexpr double kSolveAtol = 1e-10;
constexpr double kSolveRtol = 1e-8;
constexpr std::size_t kSolveIterations = 15;

// Same sectional properties as the dynamic_composite case (uniform along the beam).
Mat6 MassMatrix() {
    Mat6 m = Mat6::Zero();
    m(0, 0) = m(1, 1) = m(2, 2) = 8.538e-2;
    m(3, 3) = 1.4433e-2;
    m(4, 4) = 0.4097e-2;
    m(5, 5) = 1.0336e-2;
    return m;
}

Mat6 StiffnessMatrix() {
    Mat6 c = Mat6::Zero();
    c(0, 0) = 1368.17e3;
    c(1, 1) = 88.56e3;
    c(2, 2) = 38.78e3;
    c(3, 3) = 16.9600e3;
    c(3, 4) = 17.6100e3;
    c(3, 5) = -0.3510e3;
    c(4, 3) = 17.6100e3;
    c(4, 4) = 59.1200e3;
    c(4, 5) = -0.3700e3;
    c(5, 3) = -0.3510e3;
    c(5, 4) = -0.3700e3;
    c(5, 5) = 141.470e3;
    return c;
}

api::Matrix6 ApiMatrix(const Mat6& m) {
    api::Matrix6 out{};
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            out[i][j] = m(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
        }
    }
    return out;
}

api::Pose RootPose(double x) { return {x, 0., 0., 1., 0., 0., 0.}; }

//------------------------------------------------------------------------------
// Low-level reference model
//------------------------------------------------------------------------------
struct Reference {
    Model model;
    elements::Beams beams;
    State state;
    std::vector<double> lambda;
    StepParameters params;

    explicit Reference(bool dynamic)
        : params(StepParameters::FromRhoInf(dynamic, kSolveIterations, kTimeStep, 0.9, kSolveAtol,
                                            kSolveRtol)) {
        model.gravity = {0., 0., 0.};
    }

    void Finish() {
        model.Finalize();
        beams.Build(model);
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
    }

    step::StepResult Step() {
        return params.is_dynamic_solve
                   ? step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params)
                   : step::Step(model, beams, model.SparsityPattern(), state, lambda, params);
    }

    std::size_t ConstraintRowOffset(std::size_t constraint) const {
        return static_cast<std::size_t>(
            model.GetConstraints()[constraint].row_begin - model.Layout().n_system_dofs);
    }
};

// Hand-placed nodes of one straight beam along +x: kNodes GLL nodes, root at x_start.
// The facade's reference-line fit produces exactly these positions (two keypoints, least-squares
// projection onto the element's GLL basis, identity reference orientation for a straight line).
std::vector<std::uint32_t> AddStraightBeamNodes(Model& model, double x_start) {
    const auto gll = math::GetGllLocations(static_cast<int>(kNodes) - 1);
    std::vector<std::uint32_t> ids;
    ids.reserve(kNodes);
    for (std::size_t i = 0; i < kNodes; ++i) {
        const double s = 0.5 * (gll[i] + 1.);
        Node node;
        node.s = s;
        node.x0 = Vec3{x_start + kLength * s, 0., 0.};
        ids.push_back(model.AddNode(node));
    }
    return ids;
}

// The quadrature the facade's WholeBeam + GaussLegendre + SetSectionRefinement(kNodes - 1) style
// produces: a kNodes-point GL rule over the whole beam, at the section locations.
std::vector<std::array<double, 2>> WholeBeamQuadrature() {
    const auto gl_x = math::GetGlLocations(static_cast<int>(kQuadratureOrder));
    const auto gl_w = math::GetGlWeights(static_cast<int>(kQuadratureOrder));
    std::vector<std::array<double, 2>> quadrature;
    quadrature.reserve(kQuadratureOrder);
    for (std::size_t k = 0; k < kQuadratureOrder; ++k) {
        const double s = 0.5 * (gl_x[k] + 1.);
        quadrature.push_back({(2. * s) - 1., gl_w[k]});
    }
    return quadrature;
}

// The quadrature the facade's Segmented + GaussLegendre style produces for `refinement` extra
// points per segment: a (refinement+1)-point GL rule inside each pair of consecutive user
// sections, mapped to [-1, 1] over the whole beam. No point is shared between segments because GL
// points are interior.
std::vector<std::array<double, 2>> SegmentedQuadrature(const std::vector<double>& section_s,
                                                       std::size_t refinement) {
    const auto seg_x = math::GetGlLocations(static_cast<int>(refinement + 1));
    const auto seg_w = math::GetGlWeights(static_cast<int>(refinement + 1));
    const auto minmax = std::minmax_element(section_s.begin(), section_s.end());
    const double grid_range = *minmax.second - *minmax.first;
    std::vector<std::array<double, 2>> quadrature;
    for (std::size_t segment = 0; segment + 1 < section_s.size(); ++segment) {
        const double left = section_s[segment];
        const double right = section_s[segment + 1];
        for (std::size_t k = 0; k < seg_x.size(); ++k) {
            const double alpha = 0.5 * (seg_x[k] + 1.);
            const double s = left + (right - left) * alpha;
            const double weight_scaling = (right - left) / grid_range;
            quadrature.push_back({(2. * s) - 1., seg_w[k] * weight_scaling});
        }
    }
    return quadrature;
}

std::vector<std::uint32_t> AddStraightBeamWith(Model& model, double x_start,
                                               const std::vector<BeamSection>& sections,
                                               const std::vector<std::array<double, 2>>& quadrature) {
    const auto ids = AddStraightBeamNodes(model, x_start);
    BeamElement element;
    element.node_ids = ids;
    element.sections = sections;
    element.quadrature = quadrature;
    model.AddBeamElement(element);
    return ids;
}

// One straight beam along +x, root at x_start: kNodes GLL nodes, the WholeBeam GL discretisation
// and two identical user sections at s = 0 and s = 1.
std::vector<std::uint32_t> AddStraightBeam(Model& model, double x_start) {
    return AddStraightBeamWith(
        model, x_start,
        {BeamSection{0., MassMatrix(), StiffnessMatrix()},
         BeamSection{1., MassMatrix(), StiffnessMatrix()}},
        WholeBeamQuadrature());
}

//------------------------------------------------------------------------------
// api-side configuration helpers
//------------------------------------------------------------------------------
void ConfigureSolution(api::SolutionBuilder& solution, bool dynamic) {
    if (dynamic) {
        solution.EnableDynamicSolve();
    } else {
        solution.EnableStaticSolve();
    }
    solution.SetTimeStep(kTimeStep)
        .SetDampingFactor(0.9)
        .SetMaximumNonlinearIterations(kSolveIterations)
        .SetTolerances(kSolveAtol, kSolveRtol)
        .SetGravity({0., 0., 0.});
}

void ConfigureBeam(api::BeamBuilder& beam, bool fix_root, const api::Pose& root_position,
                   const Mat6& mass = MassMatrix(), const Mat6& stiffness = StiffnessMatrix()) {
    beam.SetElementOrder(kNodes - 1)
        .SetQuadratureRule(api::QuadratureRule::GaussLegendre)
        .SetQuadratureStyle(api::QuadratureStyle::WholeBeam)
        .SetSectionRefinement(kNodes - 1)
        .SetRootPosition(root_position)
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {kLength, 0., 0.})
        .AddSection(0., ApiMatrix(mass), ApiMatrix(stiffness))
        .AddSection(1., ApiMatrix(mass), ApiMatrix(stiffness));
    if (fix_root) {
        beam.FixRoot();
    } else {
        beam.FreeRoot();
    }
}

//------------------------------------------------------------------------------
// Comparison
//------------------------------------------------------------------------------
struct Mismatch {
    double worst{0.};
    std::string where;

    void Check(double got, double want, std::string what) {
        const double diff = std::abs(got - want);
        if (diff > worst) {
            worst = diff;
            where = std::move(what);
        }
    }
};

void CompareMotion(const api::BeamInterface& api, const Reference& ref, Mismatch& mismatch) {
    for (std::size_t node = 0; node < api.NumNodes(); ++node) {
        const api::NodeData data = api.GetNode(node);
        const std::string tag = "node " + std::to_string(node);
        for (std::size_t c = 0; c < 3; ++c) {
            mismatch.Check(data.displacement[c], ref.state.u[node](static_cast<Eigen::Index>(c)),
                           "u" + std::to_string(c) + " " + tag);
        }
        for (std::size_t c = 0; c < 4; ++c) {
            mismatch.Check(data.displacement[3 + c],
                           ref.state.r[node](static_cast<Eigen::Index>(c)), "r" + std::to_string(c) + " " + tag);
        }
        for (std::size_t c = 0; c < 6; ++c) {
            mismatch.Check(data.velocity[c], ref.state.v[node](static_cast<Eigen::Index>(c)),
                           "v" + std::to_string(c) + " " + tag);
            mismatch.Check(data.acceleration[c], ref.state.vd[node](static_cast<Eigen::Index>(c)),
                           "a" + std::to_string(c) + " " + tag);
        }
    }
}

bool CompareLoads(const api::BeamInterface& api, const Reference& ref, Mismatch& mismatch) {
    bool ok = true;
    if (api.NumConstraintDofs() != ref.lambda.size()) {
        std::printf("  FAILED: NumConstraintDofs() = %zu but the low-level model has %zu rows\n",
                    api.NumConstraintDofs(), ref.lambda.size());
        return false;
    }
    if (api.NumConstraints() != ref.model.GetConstraints().size()) {
        std::printf("  FAILED: NumConstraints() = %zu but the low-level model has %zu\n",
                    api.NumConstraints(), ref.model.GetConstraints().size());
        return false;
    }
    for (std::size_t constraint = 0; constraint < api.NumConstraints(); ++constraint) {
        const auto loads = api.GetConstraintLoads(constraint);
        const int rows = NumRowsForConstraint(ref.model.GetConstraints()[constraint].type);
        if (loads.size() != static_cast<std::size_t>(rows)) {
            std::printf("  FAILED: constraint %zu returned %zu rows, expected %d\n", constraint,
                        loads.size(), rows);
            ok = false;
            continue;
        }
        const std::size_t offset = ref.ConstraintRowOffset(constraint);
        for (std::size_t r = 0; r < loads.size(); ++r) {
            mismatch.Check(loads[r], ref.lambda[offset + r],
                           "lambda[" + std::to_string(constraint) + "][" + std::to_string(r) + "]");
        }
    }
    // The whole-vector accessor must agree row for row with the low-level multiplier vector.
    std::vector<double> all;
    api.GetConstraintLoads(all);
    if (all.size() != ref.lambda.size()) {
        std::printf("  FAILED: GetConstraintLoads(out) returned %zu of %zu rows\n", all.size(),
                    ref.lambda.size());
        ok = false;
    } else {
        for (std::size_t r = 0; r < all.size(); ++r) {
            mismatch.Check(all[r], ref.lambda[r], "lambda[" + std::to_string(r) + "]");
        }
    }
    return ok;
}

bool Report(const std::string& label, const Mismatch& mismatch) {
    const bool ok = mismatch.worst <= kCompareAtol;
    std::printf("  %-52s worst |api - low-level| = %.3e%s\n", label.c_str(), mismatch.worst,
                ok ? "  PASS" : "  FAIL");
    if (!ok) std::printf("      worst quantity: %s\n", mismatch.where.c_str());
    return ok;
}

//------------------------------------------------------------------------------
// Case a: single beam, Fixed root, static load ramp
//------------------------------------------------------------------------------
bool RunFixedRootStatic() {
    std::printf("\ncase a: single beam + Fixed root, static\n");

    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution(), /*dynamic=*/false);
    ConfigureBeam(builder.Beam(0), /*fix_root=*/false, RootPose(0.));
    auto api_beam = builder.Build();

    // The root constraint is added through the facade, after Build() as documented.
    const std::size_t fixed = api_beam.AddConstraint(api::ConstraintInput::Fixed(api_beam.RootNode()));
    if (fixed != 0 || api_beam.NumConstraintDofs() != 6) {
        std::printf("  FAILED: ConstraintInput::Fixed did not produce one 6-row FixedBC\n");
        return false;
    }

    Reference ref(/*dynamic=*/false);
    const auto ids = AddStraightBeam(ref.model, 0.);
    ref.model.AddFixedBC(ids.front());
    ref.Finish();

    bool ok = true;
    const double forces[3] = {10., 50., 100.};
    for (int step = 0; step < 3; ++step) {
        const api::Vector6 load{0., 0., forces[step], 0., 0., 0.};
        api_beam.SetNodeLoad(api_beam.TipNode(), load);
        ref.state.f[ids.back()](2) = forces[step];

        const bool api_converged = api_beam.Step();
        const auto result = ref.Step();
        if (api_converged != result.converged) {
            std::printf("  FAILED: convergence differs at static step %d (%d vs %d)\n", step + 1,
                        static_cast<int>(api_converged), static_cast<int>(result.converged));
            ok = false;
        }
        Mismatch mismatch;
        CompareMotion(api_beam, ref, mismatch);
        ok &= CompareLoads(api_beam, ref, mismatch);
        ok &= Report("after static step " + std::to_string(step + 1), mismatch);
    }

    // Diagnostics that only the facade reports.
    const auto& last = api_beam.LastStep();
    if (last.converged != true || last.load_factor != 1. || last.iterations == 0 ||
        last.convergence_err.empty()) {
        std::printf("  FAILED: StepDiagnostics does not describe a converged static step\n");
        ok = false;
    }
    if (api_beam.TimeStepIndex() != 3 || std::abs(api_beam.Time() - 3. * kTimeStep) > 1e-15) {
        std::printf("  FAILED: Time()/TimeStepIndex() do not track the static steps\n");
        ok = false;
    }
    // Loading through the node-load accessors must agree with the low-level state row.
    if (api_beam.GetNode(api_beam.TipNode()).loads[2] != 100.) {
        std::printf("  FAILED: GetNode().loads does not report the applied load\n");
        ok = false;
    }
    return ok;
}

//------------------------------------------------------------------------------
// Case b: single beam, prescribed root motion, updated every step
//------------------------------------------------------------------------------
std::vector<double> Snapshot(const api::BeamInterface& api) {
    std::vector<double> values;
    values.reserve(api.NumNodes() * 13 + 2);
    for (std::size_t node = 0; node < api.NumNodes(); ++node) {
        const auto data = api.GetNode(node);
        for (const double v : data.displacement) values.push_back(v);
        for (const double v : data.velocity) values.push_back(v);
    }
    values.push_back(api.Time());
    values.push_back(static_cast<double>(api.TimeStepIndex()));
    return values;
}

bool RunPrescribedRootDynamic() {
    std::printf("\ncase b: single beam + Prescribed root (moving), dynamic\n");

    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution(), /*dynamic=*/true);
    ConfigureBeam(builder.Beam(0), /*fix_root=*/false, RootPose(2.));
    builder.Beam(0).PrescribeRootMotion();
    auto api_beam = builder.Build();

    const std::size_t root_constraint = api_beam.GetBody(0).prescribed_root_constraint_id;
    if (root_constraint == api::kInvalidId || root_constraint != 0) {
        std::printf("  FAILED: PrescribeRootMotion() did not record the root constraint id\n");
        return false;
    }

    Reference ref(/*dynamic=*/true);
    const auto ids = AddStraightBeam(ref.model, 2.);
    ref.model.AddPrescribedBC(ids.front(), Vec3::Zero(), Quat{1., 0., 0., 0.});
    ref.Finish();

    bool ok = true;
    constexpr int kSteps = 5;
    for (int step = 0; step < kSteps; ++step) {
        // Prescribe a rotation about z that advances by 0.1 rad/s, exactly like the rotating-beam
        // cross-validation case: the enforced displacement is the rotation of the root about the
        // hub, applied relative to the reference configuration.
        const double angle = 0.1 * kTimeStep * (step + 1);
        const Quat q = math::RotationVectorToQuaternion(Vec3{0., 0., angle});
        const Vec3 displacement =
            math::RotateVectorByQuaternion(q, Vec3{2., 0., 0.}) - Vec3{2., 0., 0.};
        const api::Pose pose{displacement(0), displacement(1), displacement(2), q(0), q(1), q(2),
                             q(3)};
        api_beam.SetConstraintDisplacement(root_constraint, pose);
        ref.model.SetPrescribedDisplacement(0, displacement, q);

        if (step == 2) {
            // SaveState / RestoreState must reproduce the step exactly (state + multipliers +
            // prescribed boundary values).
            api_beam.SaveState();
            const bool first = api_beam.Step();
            const auto first_state = Snapshot(api_beam);
            api_beam.RestoreState();
            const bool second = api_beam.Step();
            const auto second_state = Snapshot(api_beam);
            if (!first || !second || first_state != second_state) {
                std::printf("  FAILED: SaveState/RestoreState is not a bit-exact round trip\n");
                ok = false;
            }
        } else {
            if (!api_beam.Step()) {
                std::printf("  FAILED: api step %d did not converge\n", step + 1);
                ok = false;
            }
        }
        const auto result = ref.Step();
        if (!result.converged) {
            std::printf("  FAILED: low-level step %d did not converge\n", step + 1);
            ok = false;
        }

        Mismatch mismatch;
        CompareMotion(api_beam, ref, mismatch);
        ok &= CompareLoads(api_beam, ref, mismatch);
        ok &= Report("after dynamic step " + std::to_string(step + 1), mismatch);
    }
    return ok;
}

//------------------------------------------------------------------------------
// Cases c and d: two beams joined at the interface by a joint
//------------------------------------------------------------------------------
bool RunTwoBeamJoint(bool revolute) {
    const std::string label = revolute ? "two beams + RevoluteJoint (axis z)"
                                       : "two beams + RigidJoint";
    std::printf("\ncase %s: %s, dynamic\n", revolute ? "d" : "c", label.c_str());

    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution(), /*dynamic=*/true);
    // Body 0 is clamped at the origin; body 1 hangs off its tip through the joint.
    ConfigureBeam(builder.Beam(0), /*fix_root=*/true, RootPose(0.));
    ConfigureBeam(builder.Beam(1), /*fix_root=*/false, RootPose(kLength));
    auto api_beam = builder.Build();

    const std::size_t joint =
        revolute
            ? api_beam.AddConstraint(api::ConstraintInput::RevoluteJoint(
                  api_beam.TipNode(0), api_beam.RootNode(1), {0., 0., 1.}))
            : api_beam.AddConstraint(
                  api::ConstraintInput::RigidJoint(api_beam.TipNode(0), api_beam.RootNode(1)));
    if (joint != 1 || api_beam.NumConstraints() != 2) {
        std::printf("  FAILED: the joint did not become constraint 1 after the root BC\n");
        return false;
    }

    Reference ref(/*dynamic=*/true);
    const auto first = AddStraightBeam(ref.model, 0.);
    ref.model.AddPrescribedBC(first.front(), Vec3::Zero(), Quat{1., 0., 0., 0.});
    const auto second = AddStraightBeam(ref.model, kLength);
    if (revolute) {
        ref.model.AddRevoluteJoint(first.back(), second.front(), Vec3{0., 0., 1.});
    } else {
        ref.model.AddRigidJoint(first.back(), second.front());
    }
    ref.Finish();

    // Load the tip of the second beam. A transverse force in y engages the z hinge of case d.
    const api::Vector6 load = revolute ? api::Vector6{0., 50., 0., 0., 0., 0.}
                                       : api::Vector6{0., 0., 50., 0., 0., 0.};
    api_beam.SetNodeLoad(api_beam.TipNode(1), load);
    ref.state.f[second.back()] = Vec6{load[0], load[1], load[2], load[3], load[4], load[5]};

    bool ok = true;
    constexpr int kSteps = 5;
    for (int step = 0; step < kSteps; ++step) {
        if (!api_beam.Step()) {
            std::printf("  FAILED: api step %d did not converge\n", step + 1);
            ok = false;
        }
        const auto result = ref.Step();
        if (!result.converged) {
            std::printf("  FAILED: low-level step %d did not converge\n", step + 1);
            ok = false;
        }
        Mismatch mismatch;
        CompareMotion(api_beam, ref, mismatch);
        ok &= CompareLoads(api_beam, ref, mismatch);
        ok &= Report("after dynamic step " + std::to_string(step + 1), mismatch);
    }
    return ok;
}

//------------------------------------------------------------------------------
// Case e: root placement (translate, then rotate about the root) and initial motion
//------------------------------------------------------------------------------
// kynema Node::Translate/RotateAboutPoint/SetVelocityAboutPoint/SetAccelerationAboutPoint applied
// to a hand-placed beam: the reference construction of BeamBuilder::SetRootPosition /
// SetRootVelocity / SetRootAcceleration.
void PositionReferenceBody(Model& model, const std::vector<std::uint32_t>& ids,
                           const api::Pose& pose, const api::Vector6& velocity,
                           const api::Vector6& acceleration) {
    const Quat q_root{pose[3], pose[4], pose[5], pose[6]};
    const Vec3 root_location{pose[0], pose[1], pose[2]};
    const Vec3 v{velocity[0], velocity[1], velocity[2]};
    const Vec3 omega{velocity[3], velocity[4], velocity[5]};
    const Vec3 a{acceleration[0], acceleration[1], acceleration[2]};
    const Vec3 alpha{acceleration[3], acceleration[4], acceleration[5]};

    auto& nodes = model.GetNodes();
    for (const auto id : ids) {
        Node& node = nodes[id];
        node.x0 += root_location;
        const Vec3 r = node.x0 - root_location;
        node.x0 = math::RotateVectorByQuaternion(q_root, r) + root_location;
        node.q0 = math::QuaternionCompose(q_root, node.q0);

        const Vec3 r_v = node.x0 - root_location;
        node.v0.head<3>() = v + omega.cross(r_v);
        node.v0.tail<3>() = omega;

        const Vec3 r_a = node.x0 - root_location;
        const Vec3 angular_contribution = alpha.cross(r_a) + omega.cross(omega.cross(r_a));
        node.vd0.head<3>() = a + angular_contribution;
        node.vd0.tail<3>() = alpha;
    }
}

bool RunRootPlacement() {
    std::printf("\ncase e: root placement (translate+rotate) + initial velocity/acceleration\n");

    const api::Pose pose = [] {
        const Quat q = math::RotationVectorToQuaternion(Vec3{0.12, -0.08, 0.36});
        return api::Pose{3., -1., 2., q(0), q(1), q(2), q(3)};
    }();
    const api::Vector6 velocity{0.1, -0.2, 0.05, 0.3, 0., 0.4};
    const api::Vector6 acceleration{0.5, 0., -0.2, 0.1, 0.2, 0.};

    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution(), /*dynamic=*/true);
    ConfigureBeam(builder.Beam(0), /*fix_root=*/false, pose);
    builder.Beam(0).SetRootVelocity(velocity).SetRootAcceleration(acceleration);
    auto api_beam = builder.Build();

    Reference ref(/*dynamic=*/true);
    const auto ids = AddStraightBeam(ref.model, 0.);
    PositionReferenceBody(ref.model, ids, pose, velocity, acceleration);
    ref.Finish();

    // A free-free beam with an initial rigid-body velocity/acceleration: no constraints at all, so
    // the empty multiplier vector is exercised as well.
    const api::Vector6 load{0., 0., 20., 0., 0., 0.};
    api_beam.SetNodeLoad(api_beam.TipNode(), load);
    ref.state.f[ids.back()](2) = 20.;

    bool ok = true;
    for (int step = 0; step < 3; ++step) {
        if (!api_beam.Step() || !ref.Step().converged) {
            std::printf("  FAILED: step %d did not converge\n", step + 1);
            ok = false;
        }
        Mismatch mismatch;
        CompareMotion(api_beam, ref, mismatch);
        ok &= CompareLoads(api_beam, ref, mismatch);
        ok &= Report("after dynamic step " + std::to_string(step + 1), mismatch);
    }
    return ok;
}

//------------------------------------------------------------------------------
// Case f: the reference twist is applied to the section matrices, not to q0
//------------------------------------------------------------------------------
// A uniform 90 degree reference twist about the beam tangent is exactly equivalent to supplying
// section matrices that were pre-rotated by 90 degrees about that tangent (R C R^T with R a
// quarter turn about the material 1-axis). This expectation is computed here analytically -- a
// plain 3x3 rotation applied to the two 3x3 blocks of the 6x6 matrix -- so it does not reuse any
// rotation helper from the implementation. If AddRefAxisTwist were a no-op the two models would
// disagree; if it leaked into q0 instead of the section matrices they would also disagree.
Mat6 RotateSectionQuarterTurn(const Mat6& m) {
    // +90 deg about material axis 1 (x): e2 -> e3, e3 -> -e2.
    const double r[3][3] = {{1., 0., 0.}, {0., 0., -1.}, {0., 1., 0.}};
    Mat6 rotated = Mat6::Zero();
    for (std::size_t block = 0; block < 2; ++block) {
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                double sum = 0.;
                for (std::size_t a = 0; a < 3; ++a) {
                    for (std::size_t b = 0; b < 3; ++b) {
                        sum += r[i][a] *
                               m(static_cast<Eigen::Index>(3 * block + a),
                                 static_cast<Eigen::Index>(3 * block + b)) *
                               r[j][b];
                    }
                }
                rotated(static_cast<Eigen::Index>(3 * block + i),
                        static_cast<Eigen::Index>(3 * block + j)) = sum;
            }
        }
    }
    return rotated;
}

void CompareInterfaces(const api::BeamInterface& a, const api::BeamInterface& b,
                       Mismatch& mismatch) {
    for (std::size_t node = 0; node < a.NumNodes(); ++node) {
        const api::NodeData left = a.GetNode(node);
        const api::NodeData right = b.GetNode(node);
        const std::string tag = "node " + std::to_string(node);
        for (std::size_t c = 0; c < 7; ++c) {
            mismatch.Check(left.displacement[c], right.displacement[c],
                           "displacement" + std::to_string(c) + " " + tag);
        }
        for (std::size_t c = 0; c < 6; ++c) {
            mismatch.Check(left.velocity[c], right.velocity[c],
                           "velocity" + std::to_string(c) + " " + tag);
            mismatch.Check(left.acceleration[c], right.acceleration[c],
                           "acceleration" + std::to_string(c) + " " + tag);
        }
    }
    for (std::size_t constraint = 0; constraint < a.NumConstraints(); ++constraint) {
        const auto left = a.GetConstraintLoads(constraint);
        const auto right = b.GetConstraintLoads(constraint);
        for (std::size_t r = 0; r < std::min(left.size(), right.size()); ++r) {
            mismatch.Check(left[r], right[r], "lambda[" + std::to_string(constraint) + "][" +
                                                 std::to_string(r) + "]");
        }
    }
}

bool RunTwistEquivalence() {
    std::printf("\ncase f: reference twist (90 deg) vs pre-rotated section matrices\n");
    constexpr double kQuarterTurn = 0.5 * 3.14159265358979323846;

    api::InterfaceBuilder twisted_builder;
    ConfigureSolution(twisted_builder.Solution(), /*dynamic=*/true);
    ConfigureBeam(twisted_builder.Beam(0), /*fix_root=*/true, RootPose(0.));
    twisted_builder.Beam(0).AddRefAxisTwist(0., kQuarterTurn).AddRefAxisTwist(1., kQuarterTurn);
    auto twisted = twisted_builder.Build();

    // The equivalent model: the same beam with no twist, whose user sections are already rotated.
    api::InterfaceBuilder rotated_builder;
    ConfigureSolution(rotated_builder.Solution(), /*dynamic=*/true);
    ConfigureBeam(rotated_builder.Beam(0), /*fix_root=*/true, RootPose(0.),
                  RotateSectionQuarterTurn(MassMatrix()),
                  RotateSectionQuarterTurn(StiffnessMatrix()));
    auto prerotated = rotated_builder.Build();

    if (twisted.NumNodes() != prerotated.NumNodes() || twisted.NumConstraints() !=
        prerotated.NumConstraints()) {
        std::printf("  FAILED: the two models do not even have the same layout\n");
        return false;
    }

    const api::Vector6 load{0., 15., 0., 0., 0., 0.};
    twisted.SetNodeLoad(twisted.TipNode(), load);
    prerotated.SetNodeLoad(prerotated.TipNode(), load);

    bool ok = true;
    for (int step = 0; step < 3; ++step) {
        if (!twisted.Step() || !prerotated.Step()) {
            std::printf("  FAILED: step %d did not converge\n", step + 1);
            ok = false;
        }
        Mismatch mismatch;
        CompareInterfaces(twisted, prerotated, mismatch);
        ok &= Report("after dynamic step " + std::to_string(step + 1), mismatch);
    }
    return ok;
}

//------------------------------------------------------------------------------
// Case g: Segmented quadrature style
//------------------------------------------------------------------------------
// The facade's Segmented style lays one quadrature rule inside each pair of consecutive user
// sections. Two variants are checked, because they differ where it matters:
//   * GaussLegendre: no point is shared between segments (GL points are interior);
//   * GaussLobatto: the segment boundary is shared, so its two half-weights have to be summed
//     into a single quadrature point.
// The reference model is hand-built with the user sections and the quadrature each style defines;
// the section matrices are made different per section so an interpolation error cannot hide.
std::vector<std::array<double, 2>> SegmentedGllQuadrature(const std::vector<double>& section_s,
                                                          std::size_t refinement) {
    const auto seg_x = math::GetGllLocations(static_cast<int>(refinement + 1));
    const auto seg_w = math::GetGllWeights(static_cast<int>(refinement + 1));
    const auto minmax = std::minmax_element(section_s.begin(), section_s.end());
    const double grid_range = *minmax.second - *minmax.first;
    std::vector<std::array<double, 2>> quadrature;
    for (std::size_t segment = 0; segment + 1 < section_s.size(); ++segment) {
        const double left = section_s[segment];
        const double right = section_s[segment + 1];
        for (std::size_t k = 0; k < seg_x.size(); ++k) {
            const double alpha = 0.5 * (seg_x[k] + 1.);
            const double s = left + (right - left) * alpha;
            const double weight = seg_w[k] * ((right - left) / grid_range);
            if (segment > 0 && k == 0) {
                // Shared with the end of the previous segment: one quadrature point, summed weight.
                quadrature.back()[1] += weight;
            } else {
                quadrature.push_back({(2. * s) - 1., weight});
            }
        }
    }
    return quadrature;
}

bool RunSegmentedCase(const std::string& label, api::QuadratureRule rule, std::size_t refinement,
                      const std::vector<double>& section_s,
                      const std::vector<std::array<double, 2>>& reference_quadrature) {
    std::printf("\ncase g: Segmented quadrature style -- %s\n", label.c_str());
    std::vector<Mat6> masses;
    std::vector<Mat6> stiffnesses;
    for (std::size_t i = 0; i < section_s.size(); ++i) {
        const double factor = 1. + 0.2 * static_cast<double>(i);
        masses.push_back(factor * MassMatrix());
        stiffnesses.push_back(factor * StiffnessMatrix());
    }

    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution(), /*dynamic=*/true);
    auto& beam_builder = builder.Beam(0);
    beam_builder.SetElementOrder(kNodes - 1)
        .SetQuadratureRule(rule)
        .SetQuadratureStyle(api::QuadratureStyle::Segmented)
        .SetSectionRefinement(refinement)
        .FreeRoot()
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {kLength, 0., 0.});
    for (std::size_t i = 0; i < section_s.size(); ++i) {
        beam_builder.AddSection(section_s[i], ApiMatrix(masses[i]), ApiMatrix(stiffnesses[i]));
    }
    auto api_beam = builder.Build();
    (void)api_beam.AddConstraint(api::ConstraintInput::Fixed(api_beam.RootNode()));

    Reference ref(/*dynamic=*/true);
    std::vector<BeamSection> reference_sections;
    for (std::size_t i = 0; i < section_s.size(); ++i) {
        reference_sections.push_back(BeamSection{section_s[i], masses[i], stiffnesses[i]});
    }
    const auto ids =
        AddStraightBeamWith(ref.model, 0., reference_sections, reference_quadrature);
    ref.model.AddFixedBC(ids.front());
    ref.Finish();

    const api::Vector6 load{0., 0., 30., 0., 0., 0.};
    api_beam.SetNodeLoad(api_beam.TipNode(), load);
    ref.state.f[ids.back()](2) = 30.;

    bool ok = true;
    for (int step = 0; step < 3; ++step) {
        if (!api_beam.Step() || !ref.Step().converged) {
            std::printf("  FAILED: step %d did not converge\n", step + 1);
            ok = false;
        }
        Mismatch mismatch;
        CompareMotion(api_beam, ref, mismatch);
        ok &= CompareLoads(api_beam, ref, mismatch);
        ok &= Report("after dynamic step " + std::to_string(step + 1), mismatch);
    }
    return ok;
}

bool RunSegmentedQuadrature() {
    bool ok = true;
    // Five user sections, one extra GL point per segment: two interior points in every quarter.
    ok &= RunSegmentedCase("5 sections, 1 refinement, GaussLegendre",
                           api::QuadratureRule::GaussLegendre, /*refinement=*/1,
                           {0., 0.25, 0.5, 0.75, 1.}, SegmentedQuadrature({0., 0.25, 0.5, 0.75, 1.}, 1));
    // Three user sections, two extra GLL points per segment: the boundary at s = 0.5 is shared.
    ok &= RunSegmentedCase("3 sections, 2 refinements, GaussLobatto",
                           api::QuadratureRule::GaussLobatto, /*refinement=*/2, {0., 0.5, 1.},
                           SegmentedGllQuadrature({0., 0.5, 1.}, 2));
    return ok;
}

//------------------------------------------------------------------------------
// Facade surface: accessors, errors, factories
//------------------------------------------------------------------------------
template <typename Exception, typename Function>
bool ExpectThrows(const char* label, Function&& function) {
    try {
        function();
    } catch (const Exception&) {
        return true;
    } catch (const std::exception& e) {
        std::printf("  FAILED: %s threw the wrong exception (%s)\n", label, e.what());
        return false;
    }
    std::printf("  FAILED: %s did not throw\n", label);
    return false;
}

bool RunSurfaceChecks() {
    std::printf("\nsurface checks\n");
    bool ok = true;

    // Factories produce the documented kinds and node numbering.
    {
        const auto fixed = api::ConstraintInput::Fixed(3);
        const auto prescribed = api::ConstraintInput::Prescribed(4, {1., 2., 3., 1., 0., 0., 0.});
        const auto rigid = api::ConstraintInput::RigidJoint(5, 6);
        const auto revolute = api::ConstraintInput::RevoluteJoint(7, 8, {0., 1., 0.});
        ok &= fixed.kind == api::ConstraintKind::Fixed && fixed.node_a == 3 && fixed.derive_offset;
        ok &= prescribed.kind == api::ConstraintKind::Prescribed && prescribed.node_a == 4 &&
              prescribed.prescribed_u[1] == 2. && prescribed.prescribed_q[0] == 1.;
        ok &= rigid.kind == api::ConstraintKind::RigidJoint && rigid.node_a == 5 && rigid.node_b == 6;
        ok &= revolute.kind == api::ConstraintKind::RevoluteJoint && revolute.node_b == 8 &&
              revolute.axis[1] == 1.;
        if (!ok) std::printf("  FAILED: ConstraintInput factories\n");
    }

    // A builder with no body cannot Build(); bodies must be added in order.
    {
        api::InterfaceBuilder empty;
        ok &= ExpectThrows<std::runtime_error>("Build() with no body",
                                               [&] { (void)empty.Build(); });
        ok &= ExpectThrows<std::out_of_range>("Beam(1) before Beam(0)",
                                              [&] { (void)empty.Beam(1); });
    }

    // Invalid beam input is rejected at Build() with invalid_argument.
    {
        api::InterfaceBuilder builder;
        builder.Beam(0).SetElementOrder(4).AddRefAxisPoint(0., {0., 0., 0.});
        ok &= ExpectThrows<std::invalid_argument>("Build() with one keypoint",
                                                  [&] { (void)builder.Build(); });
    }
    {
        api::InterfaceBuilder builder;
        builder.Beam(0).SetElementOrder(0).AddRefAxisPoint(0., {0., 0., 0.});
        builder.Beam(0).AddRefAxisPoint(1., {1., 0., 0.});
        builder.Beam(0).AddSection(0., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()));
        ok &= ExpectThrows<std::invalid_argument>("Build() with element order 0",
                                                  [&] { (void)builder.Build(); });
    }
    {
        api::InterfaceBuilder builder;
        builder.Beam(0).AddRefAxisPoint(0., {0., 0., 0.});
        builder.Beam(0).AddRefAxisPoint(1., {1., 0., 0.});
        ok &= ExpectThrows<std::invalid_argument>("Build() with no section",
                                                  [&] { (void)builder.Build(); });
    }
    // Eager solution validation (kynema does the same in its setters).
    {
        api::SolutionBuilder solution;
        ok &= ExpectThrows<std::out_of_range>("SetTimeStep(0)",
                                              [&] { solution.SetTimeStep(0.); });
        ok &= ExpectThrows<std::out_of_range>("SetDampingFactor(2)",
                                              [&] { solution.SetDampingFactor(2.); });
        ok &= ExpectThrows<std::invalid_argument>("SetStaticLoadRetries(0)",
                                                  [&] { solution.SetStaticLoadRetries(0); });
    }

    // NodeData is usable directly against a bare State (that is its documented contract: the
    // exchange struct binds to gebt::State, there is no HostState mirror).
    {
        State state(2);
        api::NodeData data(1);
        data.loads = {1., 2., 3., 4., 5., 6.};
        data.SetLoads(state);
        for (std::size_t c = 0; c < 6; ++c) {
            if (state.f[1](static_cast<Eigen::Index>(c)) != static_cast<double>(c + 1)) ok = false;
        }
        data.ClearLoads();
        ok &= data.loads == api::Vector6{0., 0., 0., 0., 0., 0.};
        data.GetMotion(state);
        ok &= data.id == 1 && data.position[3] == 1. && data.displacement[3] == 1.;
        if (!ok) std::printf("  FAILED: NodeData direct State binding\n");
        ok &= ExpectThrows<std::out_of_range>("NodeData::GetMotion with a bad id",
                                              [&] { api::NodeData(5).GetMotion(state); });
    }

    // Accessor range checks and phase errors on a real (small) model.
    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution(), /*dynamic=*/false);
    ConfigureBeam(builder.Beam(0), /*fix_root=*/false, RootPose(0.));
    builder.Beam(0).SetElementOrder(2);  // a 3-node beam is enough for the surface checks
    auto beam = builder.Build();

    // BuildIndependent builds the same single body through the same path.
    {
        api::InterfaceBuilder solo_builder;
        ConfigureBeam(solo_builder.Beam(0), /*fix_root=*/false, RootPose(0.));
        auto solo = solo_builder.Beam(0).BuildIndependent();
        if (solo.NumBodies() != 1 || solo.NumNodes() != kNodes ||
            solo.GetBody(0).node_ids.size() != kNodes) {
            std::printf("  FAILED: BeamBuilder::BuildIndependent\n");
            ok = false;
        }
        solo.SetTipLoad(api::Vector6{0., 0., 1., 0., 0., 0.});
        if (!solo.Step()) {
            std::printf("  FAILED: BuildIndependent model does not step\n");
            ok = false;
        }
    }

    ok &= ExpectThrows<std::out_of_range>("GetNode(NumNodes())",
                                          [&] { (void)beam.GetNode(beam.NumNodes()); });
    ok &= ExpectThrows<std::out_of_range>("GetBody(NumBodies())",
                                          [&] { (void)beam.GetBody(beam.NumBodies()); });
    ok &= ExpectThrows<std::out_of_range>("GetBeamInput(NumBodies())",
                                          [&] { (void)beam.GetBeamInput(beam.NumBodies()); });
    ok &= ExpectThrows<std::out_of_range>("RootNode(NumBodies())",
                                          [&] { (void)beam.RootNode(beam.NumBodies()); });
    ok &= ExpectThrows<std::out_of_range>("NodeAt(1.5)",
                                          [&] { (void)beam.NodeAt(1.5); });
    ok &= ExpectThrows<std::out_of_range>("SetNodeLoad(NumNodes())",
                                          [&] { beam.SetNodeLoad(beam.NumNodes(), {0., 0., 0., 0., 0., 0.}); });
    ok &= ExpectThrows<std::out_of_range>("SetTipLoad(component 6)",
                                          [&] { beam.SetTipLoad(std::size_t{6}, 1.); });
    ok &= ExpectThrows<std::invalid_argument>("SetLoad(s = -0.5)",
                                              [&] { beam.SetLoad(-0.5, {0., 0., 0., 0., 0., 0.}); });
    ok &= ExpectThrows<std::runtime_error>("RestoreState() without SaveState()",
                                           [&] { beam.RestoreState(); });
    // interface.hpp: no such constraint -> runtime_error; a constraint of the wrong type ->
    // out_of_range.
    ok &= ExpectThrows<std::runtime_error>("SetConstraintDisplacement(0) with no constraint",
                                           [&] { beam.SetConstraintDisplacement(0, RootPose(0.)); });
    if (beam.NumNodes() != 3 || beam.NumBodies() != 1 || beam.NumConstraintDofs() != 0) {
        std::printf("  FAILED: unexpected model size from the facade\n");
        ok = false;
    }

    // SetLoad distributes a point load with the element's interpolation weights: they must sum to
    // one (force preserving) and be non-zero on more than one node away from a node location.
    {
        beam.ClearLoads();
        beam.SetLoad(0.25, api::Vector6{1., 0., 0., 0., 0., 0.});
        double total = 0.;
        std::size_t loaded_nodes = 0;
        for (std::size_t node = 0; node < beam.NumNodes(); ++node) {
            const double load = beam.GetNode(node).loads[0];
            total += load;
            if (load != 0.) ++loaded_nodes;
        }
        if (std::abs(total - 1.) > 1e-12 || loaded_nodes < 2) {
            std::printf("  FAILED: SetLoad does not preserve the total force\n");
            ok = false;
        }
        beam.AddLoad(0.25, api::Vector6{1., 0., 0., 0., 0., 0.});
        double doubled = 0.;
        for (std::size_t node = 0; node < beam.NumNodes(); ++node) {
            doubled += beam.GetNode(node).loads[0];
        }
        if (std::abs(doubled - 2.) > 1e-12) {
            std::printf("  FAILED: AddLoad does not accumulate\n");
            ok = false;
        }
        // At a node location the interpolation weights are exactly one and zero.
        beam.SetLoad(1., api::Vector6{0., 0., 1., 0., 0., 0.});
        for (std::size_t node = 0; node < beam.NumNodes(); ++node) {
            const double expected = (node + 1 == beam.NumNodes()) ? 1. : 0.;
            if (beam.GetNode(node).loads[2] != expected) {
                std::printf("  FAILED: SetLoad(1.0) is not the tip node\n");
                ok = false;
            }
        }
        beam.ClearLoads();
    }

    // ConstraintInput::Prescribed through AddConstraint: a 6-row PrescribedBC whose enforced
    // displacement can then be updated at run time.
    {
        api::InterfaceBuilder prescribed_builder;
        ConfigureSolution(prescribed_builder.Solution(), /*dynamic=*/true);
        ConfigureBeam(prescribed_builder.Beam(0), /*fix_root=*/false, RootPose(0.));
        auto prescribed_beam = prescribed_builder.Build();
        const std::size_t id = prescribed_beam.AddConstraint(
            api::ConstraintInput::Prescribed(prescribed_beam.RootNode(),
                                             {0., 0., 0., 1., 0., 0., 0.}));
        if (id != 0 || prescribed_beam.NumConstraintDofs() != 6 ||
            prescribed_beam.GetConstraintLoads(id).size() != 6) {
            std::printf("  FAILED: ConstraintInput::Prescribed did not make a 6-row BC\n");
            ok = false;
        }
        prescribed_beam.SetConstraintDisplacement(id, {0., 0., 0.1, 1., 0., 0., 0.});
        prescribed_beam.SetLoad(0.5, api::Vector6{0., 0., 1., 0., 0., 0.});
        if (!prescribed_beam.Step()) {
            std::printf("  FAILED: a prescribed-root model does not step\n");
            ok = false;
        }
    }
    if (beam.GetBeamInput(0).element_order != 2) {
        std::printf("  FAILED: GetBeamInput does not return the configured input\n");
        ok = false;
    }

    // AddConstraint is a pre-step call: the sparsity pattern is frozen after the first Step().
    beam.SetTipLoad(api::Vector6{0., 0., 1., 0., 0., 0.});
    (void)beam.Step();
    ok &= ExpectThrows<std::runtime_error>(
        "AddConstraint after the first Step()",
        [&] { (void)beam.AddConstraint(api::ConstraintInput::Fixed(beam.RootNode())); });

    // A joint between two nodes of the same straight beam has a zero reference offset and a
    // non-zero axis, so it is legal; a zero axis AND zero offset has no hinge direction.
    {
        api::InterfaceBuilder joint_builder;
        ConfigureSolution(joint_builder.Solution(), /*dynamic=*/true);
        ConfigureBeam(joint_builder.Beam(0), /*fix_root=*/false, RootPose(0.));
        auto joint_beam = joint_builder.Build();
        // The two nodes are not co-located, so the derived offset is non-zero and a zero axis is
        // legal (kynema falls back to the normalised X0).
        const std::size_t hinge = joint_beam.AddConstraint(api::ConstraintInput::RevoluteJoint(
            joint_beam.RootNode(0), joint_beam.TipNode(0), {0., 0., 0.}));
        if (joint_beam.GetConstraintLoads(hinge).size() != 5 ||
            joint_beam.NumConstraintDofs() != 5) {
            std::printf("  FAILED: a revolute joint must be 5 rows\n");
            ok = false;
        }
        // Constraint 0 exists but is not prescribed, so this is the out_of_range case.
        ok &= ExpectThrows<std::out_of_range>(
            "SetConstraintDisplacement on a non-prescribed constraint",
            [&] { joint_beam.SetConstraintDisplacement(hinge, RootPose(1.)); });
        if (!joint_beam.GetConstraintLoads(7).empty()) {
            std::printf("  FAILED: GetConstraintLoads with an invalid id must be empty\n");
            ok = false;
        }
    }

    return ok;
}


// The reference-line fit is the piece of the facade a straight beam cannot test: a straight axis
// only ever produces q0 = identity. This checks the fit on a CUBIC reference line, which a
// four-keypoint least-squares fit reproduces exactly, in both branches of the fitting code
// (keypoints projected onto the element basis, and keypoints fitted directly when there are at
// least as many of them as nodes):
//   * every node position must be the cubic at that node's parametric location;
//   * q0 must rotate material axis 1 onto the analytic tangent -- i.e. the reference orientation
//     comes from the fitted tangent, and the material 1-axis is the beam tangent.
// (Moved here from the retired api_single_beam acceptance test.)
gebt::api::Matrix6 FitMass() {
    gebt::api::Matrix6 m{};
    m[0][0] = m[1][1] = m[2][2] = 8.538e-2;
    m[3][3] = 1.4433e-2;
    m[4][4] = 0.4097e-2;
    m[5][5] = 1.0336e-2;
    return m;
}

gebt::api::Matrix6 FitStiffness() {
    gebt::api::Matrix6 c{};
    c[0][0] = 1368.17e3;
    c[1][1] = 88.56e3;
    c[2][2] = 38.78e3;
    c[3][3] = 16.9600e3;
    c[3][4] = 17.6100e3;
    c[3][5] = -0.3510e3;
    c[4][3] = 17.6100e3;
    c[4][4] = 59.1200e3;
    c[4][5] = -0.3700e3;
    c[5][3] = -0.3510e3;
    c[5][4] = -0.3700e3;
    c[5][5] = 141.470e3;
    return c;
}

bool CheckReferenceLineFit() {
    const auto curve = [](double s) {
        return gebt::api::Vector3{10. * s, 3. * s * s, 1.5 * s * s * s};
    };
    const auto tangent = [](double s) {
        return gebt::api::Vector3{10., 6. * s, 4.5 * s * s};
    };

    bool ok = true;
    std::printf("api constraints: reference-line fit on a cubic axis\n");
    for (const std::size_t order : {std::size_t{8}, std::size_t{3}}) {
        gebt::api::InterfaceBuilder builder;
        builder.Solution().EnableStaticSolve().SetTolerances(1e-11, 1e-9);
        auto& beam = builder.Beam(0);
        beam.SetElementOrder(order);
        for (int k = 0; k < 4; ++k) {
            const double s = static_cast<double>(k) / 3.;
            beam.AddRefAxisPoint(s, curve(s));
        }
        beam.AddSection(0., FitMass(), FitStiffness())
            .AddSection(1., FitMass(), FitStiffness());
        const auto built = builder.Build();

        const auto body = built.GetBody(0);
        if (body.node_ids.size() != order + 1) {
            std::printf("  FAILED: order %zu produced %zu nodes\n", order, body.node_ids.size());
            ok = false;
            continue;
        }
        double worst_position = 0.;
        double worst_tangent = 0.;
        for (std::size_t node = 0; node < body.node_ids.size(); ++node) {
            const double s = 0.5 * (body.node_xi[node] + 1.);
            const auto data = built.GetNode(body.node_ids[node]);
            const auto expected = curve(s);
            for (std::size_t c = 0; c < 3; ++c) {
                worst_position =
                    std::max(worst_position, std::abs(data.position[c] - expected[c]));
            }
            // Before the first step r = identity, so q_total = q0. The first column of R(q0) is
            // the material 1-axis expressed in the global frame, and it must be the tangent.
            const double w = data.position[3];
            const double x = data.position[4];
            const double y = data.position[5];
            const double z = data.position[6];
            const gebt::api::Vector3 axis1{w * w + x * x - y * y - z * z, 2. * (x * y + w * z),
                                          2. * (x * z - w * y)};
            const auto t = tangent(s);
            const double norm = std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
            for (std::size_t c = 0; c < 3; ++c) {
                worst_tangent = std::max(worst_tangent, std::abs(axis1[c] - t[c] / norm));
            }
        }
        const bool pass = worst_position < 1e-12 && worst_tangent < 1e-9;
        std::printf(
            "  %zu-node element: max |position - cubic| = %.2e, max |q0 e1 - tangent| = %.2e  %s\n",
            order + 1, worst_position, worst_tangent, pass ? "PASS" : "FAIL");
        ok &= pass;
    }
    return ok;
}

}  // namespace

int main() {
    bool ok = true;
    ok &= RunFixedRootStatic();
    ok &= RunPrescribedRootDynamic();
    ok &= RunTwoBeamJoint(/*revolute=*/false);
    ok &= RunTwoBeamJoint(/*revolute=*/true);
    ok &= RunRootPlacement();
    ok &= RunTwistEquivalence();
    ok &= RunSegmentedQuadrature();
    ok &= CheckReferenceLineFit();
    ok &= RunSurfaceChecks();

    std::printf("\napi constraints: %s\n", ok ? "ALL OK" : "FAILED");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
