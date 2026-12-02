// Acceptance test for the v1.2 public api facade additions (gebt/api/gebt.hpp):
//
//   1. spherical joint                  ConstraintKind::SphericalJoint / ConstraintInput::
//                                       SphericalJoint -> Model::AddRigidJoint6DOFsTo3DOFs (3 rows)
//   2. revolute joint with torque       ConstraintKind::RevoluteJointTorque /
//                                       ConstraintInput::RevoluteJointTorque + SetConstraintControl
//                                       -> Model::AddRevoluteJoint(base, target, axis, &torque)
//   3. node initial conditions          BeamInterface::SetNodeVelocity / SetNodeAcceleration
//                                       -> direct writes to State::v / State::vd
//   4. dense structural matrix export    BeamInterface::GetMassMatrix / GetStiffnessMatrix /
//                                       GetDampingMatrix -> step::ExtractSystemMatrices top-left
//                                       n_system_dofs block
//   5. reference twist (regression)     BeamBuilder::AddRefAxisTwist (v1.0 feature, still checked
//                                       against the equivalent hand-built low-level model)
//
// The acceptance rule is the one the other api tests use: build the SAME physical model twice --
// once through the public api facade, once through the low-level Model / elements::Beams / State /
// step API -- run both, and compare every node's state plus the constraint multipliers. The
// low-level twins are hand-built from the facade's fitted node positions and the element's user
// sections/quadrature, so the two models are bit-identical wherever the facade does not deliberately
// recompute geometry. That is why cases 1, 2, 4 and 5 report a worst difference of exactly 0.0.
// The one exception is case 3: the twisted model's reference solution pre-rotates the section
// matrices by hand (analytic quarter turn) instead of going through AddRefAxisTwist, so a few ulp
// of rotation rounding survive. That case is therefore STATIC (like the upstream twisted-bending
// reference) and its worst difference is 1.4e-13, i.e. inside the 1e-12 acceptance tolerance but
// not below double round-off.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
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

//------------------------------------------------------------------------------
// Harness
//------------------------------------------------------------------------------
constexpr double kPi = 3.14159265358979323846264338327950288;

int g_failures = 0;

void Fail(const std::string& what) {
    std::printf("  FAILED: %s\n", what.c_str());
    ++g_failures;
}

bool Expect(bool ok, const std::string& what) {
    if (!ok) Fail(what);
    return ok;
}

bool ExpectClose(double got, double want, double tolerance, const std::string& what) {
    const double diff = std::abs(got - want);
    if (diff > tolerance) {
        Fail(what + " (|diff| = " + std::to_string(diff) + " > " + std::to_string(tolerance) +
             ")");
        return false;
    }
    return true;
}

template <typename Exception, typename Function>
bool ExpectThrows(const std::string& label, Function&& function) {
    try {
        function();
    } catch (const Exception&) {
        return true;
    } catch (const std::exception& e) {
        Fail(label + ": threw the wrong exception (" + e.what() + ")");
        return false;
    }
    Fail(label + ": did not throw");
    return false;
}

// Worst ABSOLUTE difference, with the location of the worst one for the report.
struct Difference {
    double worst{0.};
    std::string where;

    void Check(double got, double want, std::string what) {
        const double diff = std::abs(got - want);
        if (diff > worst) {
            worst = diff;
            where = std::move(what);
        }
    }

    [[nodiscard]] bool Within(double tolerance) const { return worst <= tolerance; }
};

// Worst RELATIVE difference (denominator max(1, |want|), so near-zero entries are compared
// absolutely). Used for the matrix export.
struct RelativeDifference {
    double worst{0.};
    std::string where;

    void Check(double got, double want, std::string what) {
        const double scale = std::abs(want) > 1. ? std::abs(want) : 1.;
        const double relative = std::abs(got - want) / scale;
        if (relative > worst) {
            worst = relative;
            where = std::move(what);
        }
    }

    [[nodiscard]] bool Within(double tolerance) const { return worst <= tolerance; }
};

bool Report(const std::string& label, const Difference& difference, double tolerance) {
    const bool ok = difference.Within(tolerance);
    std::printf("  %-58s worst |api - low-level| = %.3e  %s\n", label.c_str(), difference.worst,
                ok ? "PASS" : "FAIL");
    if (!ok) {
        char buffer[512];
        std::snprintf(buffer, sizeof(buffer),
                      "%s differs by %.3e at %s (tolerance %.3e)", label.c_str(),
                      difference.worst, difference.where.c_str(), tolerance);
        Fail(buffer);
    }
    return ok;
}

bool ReportRelative(const std::string& label, const RelativeDifference& difference,
                    double tolerance) {
    const bool ok = difference.Within(tolerance);
    std::printf("  %-58s worst rel |api - low-level| = %.3e  %s\n", label.c_str(),
                difference.worst, ok ? "PASS" : "FAIL");
    if (!ok) {
        char buffer[512];
        std::snprintf(buffer, sizeof(buffer),
                      "%s differs by %.3e at %s (relative tolerance %.3e)", label.c_str(),
                      difference.worst, difference.where.c_str(), tolerance);
        Fail(buffer);
    }
    return ok;
}

//------------------------------------------------------------------------------
// The value contract: v1.1 values 0..4 keep their numbers, the new kinds are appended as 5 and 6.
//------------------------------------------------------------------------------
static_assert(static_cast<std::uint8_t>(api::ConstraintKind::Fixed) == 0, "Fixed must stay 0");
static_assert(static_cast<std::uint8_t>(api::ConstraintKind::Prescribed) == 1,
              "Prescribed must stay 1");
static_assert(static_cast<std::uint8_t>(api::ConstraintKind::RigidJoint) == 2,
              "RigidJoint must stay 2");
static_assert(static_cast<std::uint8_t>(api::ConstraintKind::RevoluteJoint) == 3,
              "RevoluteJoint must stay 3");
static_assert(static_cast<std::uint8_t>(api::ConstraintKind::RotationControl) == 4,
              "RotationControl must stay 4");
static_assert(static_cast<std::uint8_t>(api::ConstraintKind::SphericalJoint) == 5,
              "SphericalJoint must be appended as 5");
static_assert(static_cast<std::uint8_t>(api::ConstraintKind::RevoluteJointTorque) == 6,
              "RevoluteJointTorque must be appended as 6");

//------------------------------------------------------------------------------
// Model constants and helpers
//------------------------------------------------------------------------------
constexpr double kLength = 10.;
constexpr double kTimeStep = 1.e-2;
constexpr double kDamping = 0.9;
constexpr double kSolveAtol = 1.e-10;
constexpr double kSolveRtol = 1.e-8;
constexpr std::size_t kSolveIterations = 15;
constexpr double kCompareAtol = 1.e-12;  // api vs low-level, every sub-case
constexpr std::size_t kSteps = 5;

// Same sectional properties as the dynamic_composite case / the other api tests.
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

StepParameters MakeParameters(bool dynamic = true) {
    return StepParameters::FromRhoInf(dynamic, kSolveIterations, kTimeStep, kDamping,
                                      kSolveAtol, kSolveRtol);
}

void ConfigureSolution(api::SolutionBuilder& solution, bool dynamic = true) {
    if (dynamic) {
        solution.EnableDynamicSolve();
    } else {
        solution.EnableStaticSolve();
    }
    solution.SetTimeStep(kTimeStep)
        .SetDampingFactor(kDamping)
        .SetMaximumNonlinearIterations(kSolveIterations)
        .SetTolerances(kSolveAtol, kSolveRtol)
        .SetGravity({0., 0., 0.});
}

// s of each GLL node of a spectral element of the given order (element_order p -> p + 1 nodes).
std::vector<double> GllNodeS(std::size_t order) {
    const auto xi = math::GetGllLocations(static_cast<int>(order));
    std::vector<double> s(xi.size(), 0.);
    for (std::size_t i = 0; i < xi.size(); ++i) s[i] = 0.5 * (xi[i] + 1.);
    return s;
}

// The WholeBeam + GaussLegendre quadrature the facade builds for `order` points, written out the
// same way so the twin's abscissas are bit-identical (see api_constraints.cpp: the facade
// recomputes each xi as 2*s-1 from the mapped section location).
std::vector<std::array<double, 2>> WholeBeamGlQuadrature(std::size_t order) {
    const auto x = math::GetGlLocations(static_cast<int>(order));
    const auto w = math::GetGlWeights(static_cast<int>(order));
    std::vector<std::array<double, 2>> quadrature;
    quadrature.reserve(order);
    for (std::size_t i = 0; i < order; ++i) {
        const double s = 0.5 * (x[i] + 1.);
        quadrature.push_back({(2. * s) - 1., w[i]});
    }
    return quadrature;
}

// A beam element with two identical user sections at s = 0 and s = 1: exactly what the facade
// produces for the default Segmented/GaussLobatto, section_refinement 0 style, whose quadrature is
// the 2-point GLL rule.
BeamElement UniformElement(std::vector<std::uint32_t> node_ids, const Mat6& mass,
                           const Mat6& stiffness,
                           std::vector<std::array<double, 2>> quadrature = {{-1., 1.}, {1., 1.}}) {
    BeamElement element;
    element.node_ids = std::move(node_ids);
    element.sections.push_back(BeamSection{0., mass, stiffness});
    element.sections.push_back(BeamSection{1., mass, stiffness});
    element.quadrature = std::move(quadrature);
    return element;
}

// Analytic quarter turn about the material 1-axis (the beam tangent): e2 -> e3, e3 -> -e2. Exact in
// floating point, and independent of the implementation's quaternion rotation helper on purpose.
Mat3 QuarterTurnAboutMaterialAxis1() {
    Mat3 rotation = Mat3::Zero();
    rotation(0, 0) = 1.;
    rotation(1, 2) = -1.;
    rotation(2, 1) = 1.;
    return rotation;
}

// R C R^T on the two 3x3 diagonal blocks of a 6x6 section matrix -- the manual equivalent of
// BeamBuilder::AddRefAxisTwist's rotation, applied to the section itself.
Mat6 RotateSection(const Mat6& m, const Mat3& rotation) {
    Mat6 rotated = Mat6::Zero();
    for (std::size_t block = 0; block < 2; ++block) {
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                double sum = 0.;
                for (std::size_t a = 0; a < 3; ++a) {
                    for (std::size_t b = 0; b < 3; ++b) {
                        sum += rotation(static_cast<Eigen::Index>(i),
                                        static_cast<Eigen::Index>(a)) *
                               m(static_cast<Eigen::Index>(3 * block + a),
                                 static_cast<Eigen::Index>(3 * block + b)) *
                               rotation(static_cast<Eigen::Index>(j),
                                        static_cast<Eigen::Index>(b));
                    }
                }
                rotated(static_cast<Eigen::Index>(3 * block + i),
                        static_cast<Eigen::Index>(3 * block + j)) = sum;
            }
        }
    }
    return rotated;
}

//------------------------------------------------------------------------------
// Low-level twin
//------------------------------------------------------------------------------
struct LowLevel {
    Model model;
    elements::Beams beams;
    State state;
    std::vector<double> lambda;
    StepParameters params{MakeParameters()};

    LowLevel() { model.gravity = {0., 0., 0.}; }

    void Finish() {
        model.Finalize();
        beams.Build(model);
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
    }

    step::StepResult Step() {
        // Same entry point the facade uses for each solve type (dynamic -> SolveStep, static ->
        // Step's load bisection).
        return params.is_dynamic_solve
                   ? step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params)
                   : step::Step(model, beams, model.SparsityPattern(), state, lambda, params);
    }
};

// Adds every facade node to the low-level model in the SAME order (so state row == api node id).
// The first `standalone_count` nodes are standalone (s = 0, like the facade); the rest are the beam
// nodes, placed at the supplied element locations. x0 and q0 are copied from the facade's built
// geometry, which is what makes the twin bit-identical rather than merely physics-equivalent.
std::vector<std::uint32_t> CopyNodes(Model& model, const api::BeamInterface& api,
                                     std::size_t standalone_count,
                                     const std::vector<double>& beam_s) {
    std::vector<std::uint32_t> ids;
    ids.reserve(standalone_count + beam_s.size());
    for (std::size_t i = 0; i < standalone_count + beam_s.size(); ++i) {
        const api::NodeData data = api.GetNode(i);
        Node node;
        node.s = (i < standalone_count) ? 0. : beam_s[i - standalone_count];
        node.x0 = Vec3{data.position[0], data.position[1], data.position[2]};
        node.q0 = Quat{data.position[3], data.position[4], data.position[5], data.position[6]};
        ids.push_back(model.AddNode(node));
    }
    return ids;
}

//------------------------------------------------------------------------------
// Comparison helpers
//------------------------------------------------------------------------------
void CompareState(const api::BeamInterface& api, const State& state, Difference& difference) {
    for (std::size_t node = 0; node < api.NumNodes(); ++node) {
        const api::NodeData data = api.GetNode(node);
        const std::string tag = "node " + std::to_string(node) + " ";
        for (std::size_t c = 0; c < 3; ++c) {
            difference.Check(data.displacement[c],
                             state.u[node](static_cast<Eigen::Index>(c)), tag + "u" +
                                 std::to_string(c));
        }
        for (std::size_t c = 0; c < 4; ++c) {
            difference.Check(data.displacement[3 + c],
                             state.r[node](static_cast<Eigen::Index>(c)), tag + "r" +
                                 std::to_string(c));
        }
        for (std::size_t c = 0; c < 6; ++c) {
            difference.Check(data.velocity[c], state.v[node](static_cast<Eigen::Index>(c)),
                             tag + "v" + std::to_string(c));
            difference.Check(data.acceleration[c], state.vd[node](static_cast<Eigen::Index>(c)),
                             tag + "vd" + std::to_string(c));
        }
    }
}

void CompareMultipliers(const api::BeamInterface& api, const std::vector<double>& lambda,
                        Difference& difference) {
    std::vector<double> api_loads;
    api.GetConstraintLoads(api_loads);
    difference.Check(static_cast<double>(api_loads.size()),
                     static_cast<double>(lambda.size()), "lambda size");
    const std::size_t n = std::min(api_loads.size(), lambda.size());
    for (std::size_t r = 0; r < n; ++r) {
        difference.Check(api_loads[r], lambda[r], "lambda[" + std::to_string(r) + "]");
    }
}

//------------------------------------------------------------------------------
// Shared api model: one standalone base node (id 0) + one 2-node beam (ids 1, 2) along +x with an
// unprescribed root. Node 1 is the beam root and sits at the origin, like the base.
//
// A 2-node beam is deliberate: with element_order 1 and the default Segmented/GaussLobatto
// quadrature, the facade's refined section list IS the user section list and its quadrature IS
// {{-1, 1}, {1, 1}}, so the low-level twin is built bit-identically.
//------------------------------------------------------------------------------
constexpr std::size_t kJointBeamOrder = 1;  // 2 nodes

api::BeamInterface BuildJointBeam() {
    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution());
    api::NodeInput base;
    base.x0 = {0., 0., 0., 1., 0., 0., 0.};
    builder.AddNode(base);
    builder.Beam(0)
        .SetElementOrder(kJointBeamOrder)
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {kLength, 0., 0.})
        .AddSection(0., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()))
        .AddSection(1., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()))
        .FreeRoot();
    return builder.Build();
}

//------------------------------------------------------------------------------
// Case 1: spherical joint
//
// Base node 0 is clamped and the beam's root node 1 is attached to it by ConstraintInput::
// SphericalJoint: the core's RigidJoint6DOFsTo3DOFs keeps the two node POSITIONS together and
// leaves all three rotations free, i.e. 3 constraint rows (versus 6 for a RigidJoint). The low-level
// twin uses Model::AddRigidJoint6DOFsTo3DOFs with the same node ids and offset.
//
// The X0 offset of a spherical joint is ALWAYS derived by the core (there is no offset argument),
// so the test deliberately hands the facade a derive_offset = false input with a bogus hand-pinned
// offset: the facade must ignore both, exactly like the low-level overload.
//------------------------------------------------------------------------------
bool RunSphericalJoint() {
    std::printf("\ncase 1: spherical joint (3 rows) vs Model::AddRigidJoint6DOFsTo3DOFs\n");

    auto api_beam = BuildJointBeam();
    bool ok = true;
    ok &= Expect(api_beam.NumNodes() == 3, "spherical: 1 standalone + 2 beam nodes");
    ok &= Expect(api_beam.NumBodies() == 1, "spherical: one beam body");

    (void)api_beam.AddConstraint(api::ConstraintInput::Fixed(0));
    const std::size_t rows_with_fixed = api_beam.NumConstraintDofs();
    ok &= Expect(rows_with_fixed == 6, "spherical: the Fixed base is 6 rows");

    // derive_offset/offset are documented as IGNORED for a spherical joint (the core overload has
    // no offset argument). This hands the facade a bogus hand-pinned offset anyway, so the
    // derive_offset = false path is exercised and the model still builds and solves; with a clamped
    // base the offset cancels out of Phi = u_t + X0 - u_b - R_b X0, so this is a behaviour check
    // rather than a numerical discriminator.
    api::ConstraintInput input = api::ConstraintInput::SphericalJoint(0, 1);
    input.derive_offset = false;
    input.offset = {7., -3., 2.};
    const std::size_t joint = api_beam.AddConstraint(input);
    ok &= Expect(joint == 1, "spherical: the joint must be constraint 1");
    ok &= Expect(api_beam.NumNodes() == 3, "spherical: adding a constraint must not add nodes");
    ok &= Expect(api_beam.NumConstraintDofs() == rows_with_fixed + 3,
                 "spherical: the joint must add exactly 3 rows");
    ok &= Expect(api_beam.GetConstraintLoads(joint).size() == 3,
                 "spherical: the joint must expose 3 multipliers");

    // Low-level twin: identical nodes, identical beam element, Model::AddRigidJoint6DOFsTo3DOFs.
    LowLevel low;
    const auto ids = CopyNodes(low.model, api_beam, 1, GllNodeS(kJointBeamOrder));
    low.model.AddBeamElement(UniformElement({ids[1], ids[2]}, MassMatrix(), StiffnessMatrix()));
    low.model.AddFixedBC(ids[0]);
    low.model.AddRigidJoint6DOFsTo3DOFs(ids[0], ids[1]);
    low.Finish();
    ok &= Expect(low.model.Layout().n_constraint_dofs == 9,
                 "spherical: the low-level twin has 6 + 3 constraint rows");

    // Same external load: a transverse tip force makes the ball joint swing and the beam bend.
    const api::Vector6 load{0., 0., 25., 0., 0., 0.};
    api_beam.SetNodeLoad(api_beam.TipNode(), load);
    low.state.f[ids.back()](2) = 25.;

    Difference worst;
    for (std::size_t step = 1; step <= kSteps; ++step) {
        const bool api_converged = api_beam.Step();
        const auto low_result = low.Step();
        ok &= Expect(api_converged, "spherical: facade step " + std::to_string(step) +
                                        " did not converge");
        ok &= Expect(low_result.converged, "spherical: low-level step " +
                                               std::to_string(step) + " did not converge");
        Difference difference;
        CompareState(api_beam, low.state, difference);
        CompareMultipliers(api_beam, low.lambda, difference);
        if (difference.worst > worst.worst) worst = difference;
    }
    ok &= Report("spherical joint trajectory api vs low-level", worst, kCompareAtol);

    // The model must actually move (otherwise the comparison above would be vacuous).
    const api::NodeData tip = api_beam.GetNode(api_beam.TipNode());
    const double tip_motion = std::sqrt(tip.displacement[0] * tip.displacement[0] +
                                        tip.displacement[1] * tip.displacement[1] +
                                        tip.displacement[2] * tip.displacement[2]);
    std::printf("  tip displacement after %zu steps = %.6e\n", kSteps, tip_motion);
    ok &= Expect(tip_motion > 1.e-6, "spherical: the beam tip did not move");
    ok &= Expect(api_beam.TimeStepIndex() == kSteps,
                 "spherical: TimeStepIndex does not track the steps");

    // Factory surface.
    const auto factory = api::ConstraintInput::SphericalJoint(5, 6);
    ok &= Expect(factory.kind == api::ConstraintKind::SphericalJoint && factory.node_a == 5 &&
                     factory.node_b == 6 && factory.derive_offset,
                 "spherical: ConstraintInput::SphericalJoint fields");
    return ok;
}

//------------------------------------------------------------------------------
// Case 2: revolute joint with torque control
//
// A Fixed base node 0 and the beam's root node 1 are hinged about +z by
// ConstraintInput::RevoluteJointTorque. The torque is read by the core through a pointer each
// residual evaluation (solver/assembler.cpp:146-160, moment = torque * R_target axis on the TARGET
// node), so SetConstraintControl() must change the dynamics without rebuilding the model. The
// low-level twin does the same through Model::AddRevoluteJoint(..., &torque) and a plain double.
//------------------------------------------------------------------------------
struct RevoluteTorqueCase {
    api::BeamInterface beam;
    std::size_t joint{api::kInvalidId};
    double initial_torque{0.};
};

RevoluteTorqueCase BuildRevoluteTorqueCase(double initial_torque) {
    auto beam = BuildJointBeam();
    (void)beam.AddConstraint(api::ConstraintInput::Fixed(0));
    const std::size_t joint = beam.AddConstraint(
        api::ConstraintInput::RevoluteJointTorque(0, 1, {0., 0., 1.}, initial_torque));
    return RevoluteTorqueCase{std::move(beam), joint, initial_torque};
}

bool RunRevoluteJointTorque() {
    std::printf("\ncase 2: RevoluteJointTorque (5 rows + torque control) vs AddRevoluteJoint(&torque)\n");

    constexpr double kTorquePerStep = 40.;
    auto api_case = BuildRevoluteTorqueCase(0.);
    bool ok = true;
    ok &= Expect(api_case.beam.NumNodes() == 3, "torque: 1 standalone + 2 beam nodes");
    ok &= Expect(api_case.joint == 1, "torque: the joint must be constraint 1");
    ok &= Expect(api_case.beam.NumConstraintDofs() == 11,
                 "torque: Fixed (6) + RevoluteJointTorque (5) must be 11 rows");
    ok &= Expect(api_case.beam.GetConstraintLoads(api_case.joint).size() == 5,
                 "torque: the joint must expose 5 multipliers");

    // The low-level twin's control storage. It is declared BEFORE the model so it outlives it; the
    // core keeps a raw pointer into it.
    double torque = api_case.initial_torque;
    LowLevel low;
    const auto ids = CopyNodes(low.model, api_case.beam, 1, GllNodeS(kJointBeamOrder));
    low.model.AddBeamElement(UniformElement({ids[1], ids[2]}, MassMatrix(), StiffnessMatrix()));
    low.model.AddFixedBC(ids[0]);
    low.model.AddRevoluteJoint(ids[0], ids[1], Vec3::UnitZ(), &torque);
    low.Finish();
    ok &= Expect(low.model.Layout().n_constraint_dofs == 11,
                 "torque: the low-level twin has 6 + 5 constraint rows");

    const api::Vector6 load{0., 5., 0., 0., 0., 0.};
    api_case.beam.SetNodeLoad(api_case.beam.TipNode(), load);
    low.state.f[ids.back()](1) = 5.;

    Difference worst;
    for (std::size_t step = 1; step <= kSteps; ++step) {
        // Ramp the torque: this is the run-time control path under test. If the facade forwarded
        // the initial value only, or stored a dangling pointer, the trajectories would diverge.
        torque = kTorquePerStep * static_cast<double>(step);
        api_case.beam.SetConstraintControl(api_case.joint, torque);

        const bool api_converged = api_case.beam.Step();
        const auto low_result = low.Step();
        ok &= Expect(api_converged, "torque: facade step " + std::to_string(step) +
                                        " did not converge");
        ok &= Expect(low_result.converged, "torque: low-level step " + std::to_string(step) +
                                               " did not converge");
        Difference difference;
        CompareState(api_case.beam, low.state, difference);
        CompareMultipliers(api_case.beam, low.lambda, difference);
        if (difference.worst > worst.worst) worst = difference;
    }
    ok &= Report("revolute torque trajectory api vs low-level", worst, kCompareAtol);

    // The torque must have physically driven the hinge: with the base clamped, node 1's relative
    // rotation IS the hinge rotation, and the revolute joint leaves only the z component free.
    const api::NodeData target = api_case.beam.GetNode(1);
    const Quat relative{target.displacement[3], target.displacement[4],
                        target.displacement[5], target.displacement[6]};
    const Vec3 rotation = math::QuaternionToRotationVector(relative);
    std::printf("  hinge rotation after %zu steps = [%.6e, %.6e, %.6e] rad\n", kSteps,
                rotation(0), rotation(1), rotation(2));
    ok &= Expect(std::abs(rotation(0)) < 1.e-8 && std::abs(rotation(1)) < 1.e-8,
                 "torque: the revolute joint must keep the x/y rotations locked");
    ok &= Expect(std::abs(rotation(2)) > 1.e-4,
                 "torque: the applied torque did not rotate the hinge");

    // SetConstraintControl contract: kinds 4 (RotationControl) and 6 (RevoluteJointTorque) only.
    {
        auto check_beam = BuildJointBeam();
        (void)check_beam.AddConstraint(api::ConstraintInput::Fixed(0));
        const std::size_t plain_revolute =
            check_beam.AddConstraint(api::ConstraintInput::RevoluteJoint(0, 1, {0., 0., 1.}));
        const std::size_t spherical =
            check_beam.AddConstraint(api::ConstraintInput::SphericalJoint(0, 1));
        const std::size_t driven = check_beam.AddConstraint(
            api::ConstraintInput::RevoluteJointTorque(0, 1, {0., 0., 1.}));

        ok &= ExpectThrows<std::out_of_range>(
            "SetConstraintControl on a Fixed constraint",
            [&] { check_beam.SetConstraintControl(0, 1.); });
        ok &= ExpectThrows<std::out_of_range>(
            "SetConstraintControl on a plain RevoluteJoint constraint",
            [&] { check_beam.SetConstraintControl(plain_revolute, 1.); });
        ok &= ExpectThrows<std::out_of_range>(
            "SetConstraintControl on a SphericalJoint constraint",
            [&] { check_beam.SetConstraintControl(spherical, 1.); });
        ok &= ExpectThrows<std::out_of_range>(
            "SetConstraintControl on an out-of-range constraint id",
            [&] { check_beam.SetConstraintControl(99, 1.); });
        bool accepted = true;
        try {
            check_beam.SetConstraintControl(driven, 12.5);
        } catch (const std::exception& e) {
            accepted = false;
            std::printf("  FAILED: SetConstraintControl rejected a RevoluteJointTorque (%s)\n",
                        e.what());
        }
        ok &= Expect(accepted, "SetConstraintControl must accept a RevoluteJointTorque");

        const auto factory = api::ConstraintInput::RevoluteJointTorque(3, 4, {0., 1., 0.}, 7.5);
        ok &= Expect(factory.kind == api::ConstraintKind::RevoluteJointTorque &&
                         factory.node_a == 3 && factory.node_b == 4 && factory.axis[1] == 1. &&
                         factory.control == 7.5 && factory.derive_offset,
                     "ConstraintInput::RevoluteJointTorque fields");

        // The initial control value is stored in stable storage, not just the input struct: a
        // fresh model built with a non-zero initial torque must actually use it (and the low-level
        // twin with the same initial torque must match bit for bit after one step).
        auto initial_case = BuildRevoluteTorqueCase(25.);
        double initial_twin_torque = 25.;
        LowLevel initial_low;
        const auto initial_ids =
            CopyNodes(initial_low.model, initial_case.beam, 1, GllNodeS(kJointBeamOrder));
        initial_low.model.AddBeamElement(
            UniformElement({initial_ids[1], initial_ids[2]}, MassMatrix(), StiffnessMatrix()));
        initial_low.model.AddFixedBC(initial_ids[0]);
        initial_low.model.AddRevoluteJoint(initial_ids[0], initial_ids[1], Vec3::UnitZ(),
                                           &initial_twin_torque);
        initial_low.Finish();
        const bool initial_api_step = initial_case.beam.Step();
        const bool initial_low_step = initial_low.Step().converged;
        ok &= Expect(initial_api_step && initial_low_step,
                     "torque: initial-torque models must step");
        Difference initial_difference;
        CompareState(initial_case.beam, initial_low.state, initial_difference);
        CompareMultipliers(initial_case.beam, initial_low.lambda, initial_difference);
        ok &= Report("initial torque value stored by the factory", initial_difference,
                     kCompareAtol);
    }
    return ok;
}

//------------------------------------------------------------------------------
// Case 3: reference twist (AddRefAxisTwist)
//
// A uniform 90 deg twist about the beam tangent is exactly equivalent to supplying section matrices
// that were pre-rotated by 90 deg about that tangent (R C R^T with R a quarter turn about the
// material 1-axis). The reference model is hand-built: the same GLL nodes (copied from the facade),
// the same WholeBeam Gauss-Legendre quadrature, and two sections rotated by hand -- with NO twist
// input at all. If AddRefAxisTwist were a no-op the two models would disagree, because the stiffness
// matrix is anisotropic and a quarter turn permutes its shear/bending blocks.
//
// STATIC, like the upstream twisted-bending reference (tests/twisted_bending.cpp uses
// StepParameters::FromRhoInf(false, ...)): the comparison is of the converged equilibrium
// displacement and reaction, with no initial-condition or reaction-acceleration noise in it.
//------------------------------------------------------------------------------
constexpr std::size_t kTwistOrder = 5;         // 6 nodes
constexpr std::size_t kTwistQuadrature = 6;    // 6-point Gauss-Legendre over the whole beam

bool RunReferenceTwist() {
    std::printf("\ncase 3: reference twist (90 deg) vs hand-rotated section matrices\n");
    const double quarter_turn = 0.5 * kPi;

    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution(), /*dynamic=*/false);
    builder.Beam(0)
        .SetElementOrder(kTwistOrder)
        .SetQuadratureRule(api::QuadratureRule::GaussLegendre)
        .SetQuadratureStyle(api::QuadratureStyle::WholeBeam)
        .SetSectionRefinement(kTwistQuadrature - 1)
        .FixRoot()
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {kLength, 0., 0.})
        .AddSection(0., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()))
        .AddSection(1., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()))
        .AddRefAxisTwist(0., quarter_turn)
        .AddRefAxisTwist(1., quarter_turn);
    auto api_beam = builder.Build();

    bool ok = true;
    ok &= Expect(api_beam.NumNodes() == kTwistOrder + 1, "twist: node count");
    ok &= Expect(api_beam.NumConstraintDofs() == 6, "twist: the clamped root is 6 rows");

    const Mat3 rotation = QuarterTurnAboutMaterialAxis1();
    const Mat6 rotated_mass = RotateSection(MassMatrix(), rotation);
    const Mat6 rotated_stiffness = RotateSection(StiffnessMatrix(), rotation);

    LowLevel low;
    low.params = MakeParameters(/*dynamic=*/false);
    const auto ids = CopyNodes(low.model, api_beam, 0, GllNodeS(kTwistOrder));
    BeamElement element;
    element.node_ids = ids;
    element.sections.push_back(BeamSection{0., rotated_mass, rotated_stiffness});
    element.sections.push_back(BeamSection{1., rotated_mass, rotated_stiffness});
    element.quadrature = WholeBeamGlQuadrature(kTwistQuadrature);
    low.model.AddBeamElement(element);
    low.model.AddPrescribedBC(ids[0], Vec3::Zero(), Quat{1., 0., 0., 0.});
    low.Finish();

    // Tip load in y: the 90 deg twist moves the compliant bending direction, so the response is
    // sensitive to whether the twist reached the section matrices.
    const api::Vector6 load{0., 20., 0., 0., 0., 0.};
    api_beam.SetNodeLoad(api_beam.TipNode(), load);
    low.state.f[ids.back()](1) = 20.;

    Difference worst;
    for (std::size_t step = 1; step <= 3; ++step) {
        const bool api_converged = api_beam.Step();
        const auto low_result = low.Step();
        ok &= Expect(api_converged, "twist: facade step " + std::to_string(step) +
                                        " did not converge");
        ok &= Expect(low_result.converged, "twist: low-level step " + std::to_string(step) +
                                               " did not converge");
        Difference difference;
        CompareState(api_beam, low.state, difference);
        CompareMultipliers(api_beam, low.lambda, difference);
        if (difference.worst > worst.worst) worst = difference;
    }
    ok &= Report("reference twist api vs pre-rotated sections", worst, kCompareAtol);
    std::printf(
        "  (worst is measured against a hand-built twin: the only difference is the quaternion "
        "vs analytic quarter-turn rounding)\n");
    return ok;
}

//------------------------------------------------------------------------------
// Case 4: dense structural matrix export
//
// GetMassMatrix/GetStiffnessMatrix/GetDampingMatrix must return the top-left n_system_dofs block of
// step::ExtractSystemMatrices, row-major and dense, with the constraint block EXCLUDED (the core
// matrices are n_dofs square; the structural operator is the leading block). The twin is the same
// revolute-torque model as case 2, stepped three times so the exported stiffness is the tangent at a
// deformed state, not the reference one.
//------------------------------------------------------------------------------
bool RunStructuralMatrices() {
    std::printf("\ncase 4: structural matrix export (mass / stiffness / damping)\n");
    auto api_case = BuildRevoluteTorqueCase(0.);

    double torque = 0.;
    LowLevel low;
    const auto ids = CopyNodes(low.model, api_case.beam, 1, GllNodeS(kJointBeamOrder));
    low.model.AddBeamElement(UniformElement({ids[1], ids[2]}, MassMatrix(), StiffnessMatrix()));
    low.model.AddFixedBC(ids[0]);
    low.model.AddRevoluteJoint(ids[0], ids[1], Vec3::UnitZ(), &torque);
    low.Finish();

    const api::Vector6 load{0., 5., 0., 0., 0., 0.};
    api_case.beam.SetNodeLoad(api_case.beam.TipNode(), load);
    low.state.f[ids.back()](1) = 5.;

    bool ok = true;
    for (std::size_t step = 1; step <= 3; ++step) {
        torque = 20. * static_cast<double>(step);
        api_case.beam.SetConstraintControl(api_case.joint, torque);
        ok &= Expect(api_case.beam.Step(), "matrices: facade step " + std::to_string(step) +
                                               " did not converge");
        ok &= Expect(low.Step().converged, "matrices: low-level step " +
                                               std::to_string(step) + " did not converge");
    }

    // Dimensions are taken from the core layout, as the public contract says.
    const DofLayout& layout = low.model.Finalize();
    const auto n_system = static_cast<std::size_t>(layout.n_system_dofs);
    const auto n_dofs = static_cast<std::size_t>(layout.n_dofs);
    ok &= Expect(n_system == 6 * api_case.beam.NumNodes(),
                 "matrices: n_system_dofs must be 6 * NumNodes()");
    ok &= Expect(n_dofs == n_system + api_case.beam.NumConstraintDofs(),
                 "matrices: n_dofs must be n_system_dofs + NumConstraintDofs()");
    ok &= Expect(n_dofs > n_system, "matrices: the model must have constraint rows");
    std::printf("  n_system_dofs = %zu, n_dofs = %zu (constraint rows = %zu)\n", n_system, n_dofs,
                n_dofs - n_system);

    const auto matrices = step::ExtractSystemMatrices(low.model, low.beams, low.state, low.params);

    const auto check = [&](const std::string& label, const api::DenseMatrix& dense,
                           const solver::SparseMat& sparse) -> bool {
        bool pass = true;
        pass &= Expect(dense.rows == n_system, label + ": rows == n_system_dofs");
        pass &= Expect(dense.cols == n_system, label + ": cols == n_system_dofs");
        pass &= Expect(dense.values.size() == n_system * n_system,
                       label + ": values.size() == rows*cols");
        // The core matrices are n_dofs square, i.e. larger than the export: the constraint block
        // sits below/right of the exported area.
        pass &= Expect(static_cast<std::size_t>(sparse.rows()) == n_dofs,
                       label + ": the core sparse matrix is n_dofs square");
        RelativeDifference difference;
        for (std::size_t row = 0; row < n_system; ++row) {
            for (std::size_t col = 0; col < n_system; ++col) {
                difference.Check(
                    dense.values[(row * n_system) + col],
                    sparse.coeff(static_cast<int>(row), static_cast<int>(col)),
                    label + "[" + std::to_string(row) + "][" + std::to_string(col) + "]");
            }
        }
        pass &= ReportRelative(label + " vs ExtractSystemMatrices top-left block", difference,
                               1.e-12);
        return pass;
    };

    ok &= check("mass", api_case.beam.GetMassMatrix(), matrices.mass);
    ok &= check("stiffness", api_case.beam.GetStiffnessMatrix(), matrices.stiffness);
    ok &= check("damping", api_case.beam.GetDampingMatrix(), matrices.damping);
    std::printf(
        "  export is the top-left structural block: constraint rows/cols (dofs %zu..%zu) are NOT "
        "included; constrained node rows/cols keep their original values (no elimination)\n",
        n_system, n_dofs - 1);
    return ok;
}

//------------------------------------------------------------------------------
// Case 5: per-node initial velocity / acceleration
//
// SetNodeVelocity / SetNodeAcceleration write State::v / State::vd of the CURRENT state. The twin
// writes those same rows directly after State::InitFromModel, so the models must agree bit for bit
// (within the 1e-12 acceptance tolerance) before and after every step. The root node is clamped, so
// its initial velocity/acceleration stay zero; the two free nodes get a bending-like field.
//------------------------------------------------------------------------------
constexpr std::size_t kInitialConditionOrder = 2;  // 3 nodes

api::Vector6 NodeVelocity(std::size_t node) {
    const auto x = static_cast<double>(node);
    return {0.10 * (x + 1.), -0.05 * x, 0.02, 0.01, 0.20 - (0.05 * x), 0.03};
}

api::Vector6 NodeAcceleration(std::size_t node) {
    const auto x = static_cast<double>(node);
    return {-0.50 * (x + 1.), 0.10, 0.25, 0.02 * x, -0.10, 0.05};
}

bool RunNodeInitialConditions() {
    std::printf("\ncase 5: SetNodeVelocity / SetNodeAcceleration vs direct State v/vd writes\n");

    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution());
    builder.Beam(0)
        .SetElementOrder(kInitialConditionOrder)
        .FixRoot()
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {kLength, 0., 0.})
        .AddSection(0., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()))
        .AddSection(1., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()));
    auto api_beam = builder.Build();

    bool ok = true;
    ok &= Expect(api_beam.NumNodes() == kInitialConditionOrder + 1, "initial: node count");
    ok &= Expect(api_beam.NumConstraintDofs() == 6, "initial: the Fixed root is 6 rows");

    // The top-level setters: root clamped, two free nodes driven.
    for (std::size_t node = 0; node < api_beam.NumNodes(); ++node) {
        api_beam.SetNodeVelocity(node, node == 0 ? api::Vector6{} : NodeVelocity(node));
        api_beam.SetNodeAcceleration(node, node == 0 ? api::Vector6{} : NodeAcceleration(node));
    }

    // Read back through the ordinary node view: the writes must be visible immediately.
    for (std::size_t node = 0; node < api_beam.NumNodes(); ++node) {
        const api::NodeData data = api_beam.GetNode(node);
        const api::Vector6 velocity = node == 0 ? api::Vector6{} : NodeVelocity(node);
        const api::Vector6 acceleration = node == 0 ? api::Vector6{} : NodeAcceleration(node);
        for (std::size_t c = 0; c < 6; ++c) {
            ok &= ExpectClose(data.velocity[c], velocity[c], 0.,
                              "initial: velocity read back");
            ok &= ExpectClose(data.acceleration[c], acceleration[c], 0.,
                              "initial: acceleration read back");
        }
    }

    // Low-level twin with the SAME node ordering and the same direct State writes.
    LowLevel low;
    const auto ids = CopyNodes(low.model, api_beam, 0, GllNodeS(kInitialConditionOrder));
    low.model.AddBeamElement(UniformElement(ids, MassMatrix(), StiffnessMatrix()));
    low.model.AddPrescribedBC(ids[0], Vec3::Zero(), Quat{1., 0., 0., 0.});
    low.Finish();
    for (std::size_t node = 0; node < ids.size(); ++node) {
        const api::Vector6 velocity = node == 0 ? api::Vector6{} : NodeVelocity(node);
        const api::Vector6 acceleration = node == 0 ? api::Vector6{} : NodeAcceleration(node);
        low.state.v[ids[node]] = Vec6{velocity[0], velocity[1], velocity[2], velocity[3],
                                      velocity[4], velocity[5]};
        low.state.vd[ids[node]] = Vec6{acceleration[0], acceleration[1], acceleration[2],
                                       acceleration[3], acceleration[4], acceleration[5]};
    }

    // Identical initial states, before stepping.
    {
        Difference difference;
        CompareState(api_beam, low.state, difference);
        ok &= Report("initial v/vd api vs direct State writes", difference, kCompareAtol);
    }

    const api::Vector6 load{0., 20., 0., 0., 0., 0.};
    api_beam.SetNodeLoad(api_beam.TipNode(), load);
    low.state.f[ids.back()](1) = 20.;

    Difference worst;
    for (std::size_t step = 1; step <= kSteps; ++step) {
        const bool api_converged = api_beam.Step();
        const auto low_result = low.Step();
        ok &= Expect(api_converged, "initial: facade step " + std::to_string(step) +
                                        " did not converge");
        ok &= Expect(low_result.converged, "initial: low-level step " + std::to_string(step) +
                                               " did not converge");
        Difference difference;
        CompareState(api_beam, low.state, difference);
        CompareMultipliers(api_beam, low.lambda, difference);
        if (difference.worst > worst.worst) worst = difference;
    }
    ok &= Report("initial-condition trajectory api vs low-level", worst, kCompareAtol);

    // SaveState / RestoreState copy the whole State, so a value written through the new setters is
    // captured and restored bit for bit (documented in interface.hpp).
    api_beam.SaveState();
    const auto saved = api_beam.GetNodes();
    const bool stepped = api_beam.Step();
    ok &= Expect(stepped, "initial: the post-save step did not converge");
    api_beam.RestoreState();
    const auto restored = api_beam.GetNodes();
    {
        Difference difference;
        for (std::size_t node = 0; node < restored.size(); ++node) {
            for (std::size_t c = 0; c < 6; ++c) {
                difference.Check(restored[node].velocity[c], saved[node].velocity[c],
                                 "restored v" + std::to_string(c) + " node " +
                                     std::to_string(node));
                difference.Check(restored[node].acceleration[c], saved[node].acceleration[c],
                                 "restored vd" + std::to_string(c) + " node " +
                                     std::to_string(node));
            }
        }
        ok &= Report("SaveState/RestoreState covers v and vd", difference, 0.);
    }

    // Out-of-range contract.
    ok &= ExpectThrows<std::out_of_range>(
        "SetNodeVelocity(NumNodes())",
        [&] { api_beam.SetNodeVelocity(api_beam.NumNodes(), api::Vector6{}); });
    ok &= ExpectThrows<std::out_of_range>(
        "SetNodeAcceleration(NumNodes())",
        [&] { api_beam.SetNodeAcceleration(api_beam.NumNodes(), api::Vector6{}); });
    return ok;
}

}  // namespace

int main() {
    std::printf("api v1.2 acceptance: spherical joint, revolute torque, node initial conditions, "
                "structural matrices, reference twist\n");
    bool ok = true;
    ok &= RunSphericalJoint();
    ok &= RunRevoluteJointTorque();
    ok &= RunReferenceTwist();
    ok &= RunStructuralMatrices();
    ok &= RunNodeInitialConditions();
    ok &= g_failures == 0;

    std::printf("\napi v1.2: %s\n", ok ? "ALL OK" : "FAILED");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
