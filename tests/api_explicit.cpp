// Acceptance test for the v1.3 public api facade addition: EXPLICIT GEOMETRY.
//
// The v1.0-v1.2 facade only accepted a SPARSE beam description (reference-axis keypoints plus
// sections) and discretised it itself: reference-line least-squares fit -> GLL nodes, q0 from the
// fitted tangent, section refinement, GL/GLL quadrature generation. That is the wrong contract for
// an upper layer (Python/Julia) that has already translated YAML or an external tool's output into
// a final discretisation: the library must not silently re-derive it.
//
// v1.3 adds BeamInput::nodes / BeamInput::quadrature and BeamBuilder::SetExplicitNodes /
// SetExplicitQuadrature. This test holds that entry point to the same rule the other api tests
// use: build the SAME physical model twice and compare, and check that the explicit path reproduces
// the fitted path and the low-level Model::AddBeamElement path:
//
//   1. explicit vs fitted         one straight beam: 5 GLL nodes, 5-point GL rule, uniform section.
//                                 Explicit nodes (x0 = GLL positions, q0 = identity,
//                                 s = 0.5*(xi+1)) + explicit GL points vs the fitted entry point
//                                 (two ref-axis endpoints + section refinement). Static and
//                                 dynamic; every node state and the multipliers.
//   2. explicit vs low level      the same explicit data handed to Model::AddNode/
//                                 AddBeamElement/AddPrescribedBC by hand; static and dynamic,
//                                 every node state and the multipliers.
//   3. reference twist            explicit mode with ref_axis_twists = 90 deg vs a low-level model
//                                 whose section matrices are pre-rotated by hand (analytic quarter
//                                 turn about the material 1-axis -- the beam tangent) and no twist.
//                                 Also shows the twist is not a no-op.
//   4. validation + root          one node / empty quadrature / xi outside [-1,1] / no sections /
//                                 decreasing s / NaN node -> std::invalid_argument; and
//                                 RootInput::position / velocity / acceleration are IGNORED in
//                                 explicit mode (they belong to the fitted placement), while
//                                 RootInput::prescribe still clamps the first explicit node.
//   5. NodeInput::s               sizeof/layout (216 B, s @208, same as gebt_node_input), the value
//                                 reaching BodyData::node_xi, NodeAt(s) and GetBeamInput().
//
// Every comparison tolerance is 1e-12 as the acceptance criteria require. Cases 1 and 2 compare
// the SAME discretisation through different entry points and report exactly 0.0; case 3 compares
// the analytic 90 deg quarter turn against Eigen's quaternion rotation (a ~1e-16 relative
// difference in the section matrices) and lands at ~1e-13; case 4's root check compares identical
// data and reports exactly 0.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "gebt/api/gebt.hpp"
#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/math/quaternion.hpp"
#include "gebt/math/types.hpp"
#include "gebt/model/model.hpp"
#include "gebt/state/state.hpp"
#include "gebt/step/step.hpp"

namespace {

using namespace gebt;

//------------------------------------------------------------------------------
// Harness (same shape as tests/api_v12.cpp)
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

bool Report(const std::string& label, const Difference& difference, double tolerance) {
    const bool ok = difference.Within(tolerance);
    std::printf("  %-52s worst |diff| = %.3e at %-16s %s\n", label.c_str(), difference.worst,
                difference.where.c_str(), ok ? "PASS" : "FAIL");
    if (!ok) {
        char buffer[512];
        std::snprintf(buffer, sizeof(buffer), "%s differs by %.3e at %s (tolerance %.3e)",
                      label.c_str(), difference.worst, difference.where.c_str(), tolerance);
        Fail(buffer);
    }
    return ok;
}

//------------------------------------------------------------------------------
// The NodeInput value contract (v1.3, requirement 1): the field is APPENDED at the same offset
// the C ABI record has always used, so the record and the C struct are layout-compatible.
//------------------------------------------------------------------------------
static_assert(sizeof(api::NodeInput) == 216, "api::NodeInput must be 216 B (== gebt_node_input)");
static_assert(offsetof(api::NodeInput, x0) == 0, "api::NodeInput.x0 offset");
static_assert(offsetof(api::NodeInput, u0) == 56, "api::NodeInput.u0 offset");
static_assert(offsetof(api::NodeInput, v0) == 112, "api::NodeInput.v0 offset");
static_assert(offsetof(api::NodeInput, vd0) == 160, "api::NodeInput.vd0 offset");
static_assert(offsetof(api::NodeInput, s) == 208, "api::NodeInput.s offset");

//------------------------------------------------------------------------------
// Model constants
//------------------------------------------------------------------------------
constexpr double kLength = 10.;
constexpr std::size_t kElementOrder = 4;       // -> 5 GLL nodes, the discretisation under test
constexpr std::size_t kQuadraturePoints = 5;   // 5-point Gauss-Legendre
constexpr double kTipLoad = 100.;              // N, transverse (-z)
constexpr double kTwistLoad = 25.;             // N; the analytic-vs-quaternion twist comparison is
                                               // absolute, and its difference scales with the load
constexpr double kTimeStep = 1.e-2;
constexpr double kDamping = 0.9;
constexpr double kSolveAtol = 1.e-13;
constexpr double kSolveRtol = 1.e-11;
constexpr std::size_t kSolveIterations = 20;
constexpr double kCompareAtol = 1.e-12;  // every api comparison in this test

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

void ConfigureSolution(api::SolutionBuilder& solution, bool dynamic) {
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

StepParameters MakeParameters(bool dynamic) {
    return StepParameters::FromRhoInf(dynamic, kSolveIterations, kTimeStep, kDamping, kSolveAtol,
                                      kSolveRtol);
}

//------------------------------------------------------------------------------
// The explicit discretisation under test
//------------------------------------------------------------------------------
// 5 nodes of a straight, 10 m beam along +x: x0 at the GLL positions, q0 = identity (the tangent
// is +x, so the fitted path derives the identity quaternion too), s = 0.5*(xi + 1).
std::vector<api::NodeInput> StraightBeamNodes(std::size_t element_order) {
    const auto xi = math::GetGllLocations(static_cast<int>(element_order));
    std::vector<api::NodeInput> nodes(xi.size());
    for (std::size_t i = 0; i < xi.size(); ++i) {
        api::NodeInput node;
        node.s = 0.5 * (xi[i] + 1.);
        node.x0 = {kLength * node.s, 0., 0., 1., 0., 0., 0.};
        nodes[i] = node;
    }
    return nodes;
}

// The 5-point Gauss-Legendre rule the FITTED path integrates with for this beam (two user sections
// at s = 0 and s = 1, GaussLegendre + Segmented, section_refinement = order - 1).
//
// The abscissas are the GENERATOR's own round trip, written with the same arithmetic as
// src/api/internal.cpp: the GL point becomes a section location alpha = (x+1)/2, and
// CreateGaussLegendreQuadrature maps it back as 2*(alpha - 0)/1 - 1 (the min/range come from the
// ORIGINAL section grid {0,1}, so the scale is exactly 1). That map is the identity mathematically
// but not bit-for-bit (it costs the last bit of a few nodes), so using it here is what makes the
// explicit model bit-identical to the fitted one. The point of case 1 is to prove the explicit
// GEOMETRY path reproduces the fitted GEOMETRY path; feeding canonical GetGlLocations() abscissas
// instead would additionally compare two roundings of the rule generator, whose ~1e-16 abscissa
// difference a dynamic solve amplifies through the small sectional mass into a ~1e-11 acceleration
// difference -- a property of any 1-ulp perturbation of a discrete model, not of this entry point.
// Verbatim quadrature passthrough is what cases 2 and 5 check.
std::vector<std::array<double, 2>> FittedGlQuadrature(std::size_t order) {
    const auto x = math::GetGlLocations(static_cast<int>(order));
    const auto w = math::GetGlWeights(static_cast<int>(order));
    std::vector<std::array<double, 2>> quadrature(order);
    for (std::size_t i = 0; i < order; ++i) {
        const double alpha = (x[i] + 1.) / 2.;              // section location the builder creates
        const double grid = ((1. - alpha) * 0.) + (alpha * 1.);  // ((1-a)*s_left + a*s_right)
        quadrature[i] = {(2. * (grid - 0.) / 1.) - 1., w[i] * (1. / 1.)};
    }
    return quadrature;
}

// The two user sections of the uniform beam.
void AddUniformSections(api::BeamBuilder& beam) {
    beam.AddSection(0., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()))
        .AddSection(1., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()));
}

// FITTED entry point: two reference-axis endpoints, GLL nodes from the fit, section refinement to
// the same 5-point GL rule, clamped root.
api::BeamInterface BuildFittedBeam(bool dynamic) {
    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution(), dynamic);
    auto& beam = builder.Beam(0);
    beam.SetElementOrder(kElementOrder)
        .SetQuadratureRule(api::QuadratureRule::GaussLegendre)
        .SetQuadratureStyle(api::QuadratureStyle::Segmented)
        .SetSectionRefinement(kQuadraturePoints - 1)
        .FixRoot()
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {kLength, 0., 0.});
    AddUniformSections(beam);
    return builder.Build();
}

// EXPLICIT entry point: nodes, quadrature (and optionally a twist distribution) supplied verbatim.
api::BeamInterface BuildExplicitBeam(bool dynamic, const std::vector<api::NodeInput>& nodes,
                                     const std::vector<std::array<double, 2>>& quadrature,
                                     const std::vector<api::RefAxisTwistInput>& twists = {}) {
    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution(), dynamic);
    auto& beam = builder.Beam(0);
    beam.SetExplicitNodes(nodes).SetExplicitQuadrature(quadrature).FixRoot();
    for (const api::RefAxisTwistInput& twist : twists) {
        beam.AddRefAxisTwist(twist.s, twist.twist);
    }
    AddUniformSections(beam);
    return builder.Build();
}

//------------------------------------------------------------------------------
// Low-level twin
//------------------------------------------------------------------------------
struct LowLevel {
    Model model;
    elements::Beams beams;
    State state;
    std::vector<double> lambda;
    StepParameters params{MakeParameters(true)};

    LowLevel() { model.gravity = {0., 0., 0.}; }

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
};

// api::NodeInput -> gebt::Node, exactly the conversion src/api/internal.cpp performs
// (normalised quaternions, s kept).
Node ToLowLevelNode(const api::NodeInput& input) {
    Node node;
    node.s = input.s;
    node.x0 = Vec3{input.x0[0], input.x0[1], input.x0[2]};
    node.q0 =
        math::NormalizeQuaternion(Quat{input.x0[3], input.x0[4], input.x0[5], input.x0[6]});
    node.u0 = Vec3{input.u0[0], input.u0[1], input.u0[2]};
    node.qu0 =
        math::NormalizeQuaternion(Quat{input.u0[3], input.u0[4], input.u0[5], input.u0[6]});
    for (std::size_t c = 0; c < 6; ++c) {
        node.v0(static_cast<Eigen::Index>(c)) = input.v0[c];
        node.vd0(static_cast<Eigen::Index>(c)) = input.vd0[c];
    }
    return node;
}

// Hand-built Model from the same explicit data: nodes verbatim, one beam element with the given
// sections/quadrature, and the clamped-root PrescribedBC the facade adds for FixRoot().
void BuildLowLevelBeam(LowLevel& low, bool dynamic, const std::vector<api::NodeInput>& nodes,
                       const std::vector<std::array<double, 2>>& quadrature,
                       std::vector<BeamSection> sections) {
    low.params = MakeParameters(dynamic);
    for (const api::NodeInput& input : nodes) {
        low.model.AddNode(ToLowLevelNode(input));
    }
    BeamElement element;
    element.node_ids.reserve(nodes.size());
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        element.node_ids.push_back(static_cast<std::uint32_t>(i));
    }
    element.sections = std::move(sections);
    element.quadrature = quadrature;
    low.model.AddBeamElement(element);
    low.model.AddPrescribedBC(0, Vec3::Zero(), Quat{1., 0., 0., 0.});
    low.Finish();
}

api::Vector6 TipLoad() { return api::Vector6{0., 0., -kTipLoad, 0., 0., 0.}; }

Vec6 TipLoadEigen() {
    Vec6 load;
    load << 0., 0., -kTipLoad, 0., 0., 0.;
    return load;
}

api::Vector6 TwistLoad() { return api::Vector6{0., 0., -kTwistLoad, 0., 0., 0.}; }

Vec6 TwistLoadEigen() {
    Vec6 load;
    load << 0., 0., -kTwistLoad, 0., 0., 0.;
    return load;
}

//------------------------------------------------------------------------------
// Comparisons
//------------------------------------------------------------------------------
void CompareNodeData(const api::NodeData& a, const api::NodeData& b, const std::string& tag,
                     Difference& difference) {
    for (std::size_t c = 0; c < 7; ++c) {
        difference.Check(a.position[c], b.position[c],
                         tag + " position" + std::to_string(c));
        difference.Check(a.displacement[c], b.displacement[c],
                         tag + " displacement" + std::to_string(c));
    }
    for (std::size_t c = 0; c < 6; ++c) {
        difference.Check(a.velocity[c], b.velocity[c], tag + " velocity" + std::to_string(c));
        difference.Check(a.acceleration[c], b.acceleration[c],
                         tag + " acceleration" + std::to_string(c));
    }
}

void CompareApiState(const api::BeamInterface& a, const api::BeamInterface& b,
                     Difference& difference) {
    difference.Check(static_cast<double>(a.NumNodes()), static_cast<double>(b.NumNodes()),
                     "node count");
    const std::size_t n = std::min(a.NumNodes(), b.NumNodes());
    for (std::size_t node = 0; node < n; ++node) {
        CompareNodeData(a.GetNode(node), b.GetNode(node), "node " + std::to_string(node) + " ",
                        difference);
    }
}

void CompareMultipliers(const std::vector<double>& a, const std::vector<double>& b,
                        Difference& difference) {
    difference.Check(static_cast<double>(a.size()), static_cast<double>(b.size()), "lambda size");
    const std::size_t n = std::min(a.size(), b.size());
    for (std::size_t r = 0; r < n; ++r) {
        difference.Check(a[r], b[r], "lambda[" + std::to_string(r) + "]");
    }
}

std::vector<double> ApiConstraintLoads(const api::BeamInterface& beam) {
    std::vector<double> loads;
    beam.GetConstraintLoads(loads);
    return loads;
}

void CompareApiMultipliers(const api::BeamInterface& a, const api::BeamInterface& b,
                           Difference& difference) {
    CompareMultipliers(ApiConstraintLoads(a), ApiConstraintLoads(b), difference);
}

// Facade state/multipliers against the hand-built low-level Model/State/multipliers. The node
// numbering is the same by construction (both add the explicit nodes in order, no standalone
// nodes in these models).
void CompareApiToLowLevel(const api::BeamInterface& facade, const LowLevel& low,
                          Difference& difference) {
    difference.Check(static_cast<double>(facade.NumNodes()),
                     static_cast<double>(low.state.n_nodes), "node count");
    const std::size_t n =
        std::min(facade.NumNodes(), static_cast<std::size_t>(low.state.n_nodes));
    for (std::size_t node = 0; node < n; ++node) {
        const api::NodeData data = facade.GetNode(node);
        const std::string tag = "node " + std::to_string(node) + " ";
        for (std::size_t c = 0; c < 3; ++c) {
            difference.Check(data.displacement[c],
                             low.state.u[node](static_cast<Eigen::Index>(c)), tag + "u" +
                                 std::to_string(c));
        }
        for (std::size_t c = 0; c < 4; ++c) {
            difference.Check(data.displacement[3 + c],
                             low.state.r[node](static_cast<Eigen::Index>(c)), tag + "r" +
                                 std::to_string(c));
        }
        for (std::size_t c = 0; c < 6; ++c) {
            difference.Check(data.velocity[c],
                             low.state.v[node](static_cast<Eigen::Index>(c)), tag + "v" +
                                 std::to_string(c));
            difference.Check(data.acceleration[c],
                             low.state.vd[node](static_cast<Eigen::Index>(c)), tag + "vd" +
                                 std::to_string(c));
        }
    }
    CompareMultipliers(ApiConstraintLoads(facade), low.lambda, difference);
}

//------------------------------------------------------------------------------
// Case 1: explicit geometry == fitted geometry
//------------------------------------------------------------------------------
bool RunExplicitEqualsFitted() {
    std::printf("[1] explicit geometry == fitted geometry (straight beam, 5 GLL nodes, 5-pt GL)\n");
    bool ok = true;
    const std::vector<api::NodeInput> nodes = StraightBeamNodes(kElementOrder);
    const std::vector<std::array<double, 2>> quadrature = FittedGlQuadrature(kQuadraturePoints);

    for (const bool dynamic : {false, true}) {
        api::BeamInterface fitted = BuildFittedBeam(dynamic);
        api::BeamInterface explicit_beam = BuildExplicitBeam(dynamic, nodes, quadrature);

        const api::Vector6 load = TipLoad();
        fitted.SetTipLoad(load);
        explicit_beam.SetTipLoad(load);

        Difference difference;
        const std::size_t steps = dynamic ? 5 : 2;
        for (std::size_t step = 0; step < steps; ++step) {
            const bool fitted_ok = fitted.Step();
            const bool explicit_ok = explicit_beam.Step();
            ok &= Expect(fitted_ok == explicit_ok,
                         std::string(dynamic ? "dynamic" : "static") +
                             ": convergence flags disagree at step " + std::to_string(step));
            ok &= Expect(fitted_ok,
                         std::string(dynamic ? "dynamic" : "static") + ": step " +
                             std::to_string(step) + " did not converge");
            CompareApiState(fitted, explicit_beam, difference);
            CompareApiMultipliers(fitted, explicit_beam, difference);
        }
        ok &= Report(dynamic ? "dynamic, 5 steps, explicit vs fitted"
                             : "static, 2 steps, explicit vs fitted",
                     difference, kCompareAtol);

        // The two discretisations must agree on the node layout as well.
        const api::BodyData fitted_body = fitted.GetBody(0);
        const api::BodyData explicit_body = explicit_beam.GetBody(0);
        ok &= Expect(fitted_body.node_ids.size() == explicit_body.node_ids.size(),
                     "node counts differ between fitted and explicit geometry");
        ok &= Expect(fitted_body.node_ids == explicit_body.node_ids,
                     "node ids differ between fitted and explicit geometry");
        for (std::size_t i = 0; i < fitted_body.node_xi.size(); ++i) {
            ok &= ExpectClose(fitted_body.node_xi[i], explicit_body.node_xi[i], 1.e-15,
                              "node_xi[" + std::to_string(i) + "] differs");
        }
    }
    return ok;
}

//------------------------------------------------------------------------------
// Case 2: explicit geometry == the same data through the low-level Model API
//------------------------------------------------------------------------------
bool RunExplicitEqualsLowLevel() {
    std::printf("[2] explicit geometry == hand-built low-level Model::AddBeamElement\n");
    bool ok = true;
    const std::vector<api::NodeInput> nodes = StraightBeamNodes(kElementOrder);
    const std::vector<std::array<double, 2>> quadrature = FittedGlQuadrature(kQuadraturePoints);
    const std::size_t tip = nodes.size() - 1;

    for (const bool dynamic : {false, true}) {
        api::BeamInterface facade = BuildExplicitBeam(dynamic, nodes, quadrature);

        LowLevel low;
        BuildLowLevelBeam(low, dynamic, nodes, quadrature,
                          {BeamSection{0., MassMatrix(), StiffnessMatrix()},
                           BeamSection{1., MassMatrix(), StiffnessMatrix()}});

        facade.SetTipLoad(TipLoad());
        low.state.f[tip] = TipLoadEigen();

        Difference difference;
        const std::size_t steps = dynamic ? 5 : 2;
        for (std::size_t step = 0; step < steps; ++step) {
            const bool facade_ok = facade.Step();
            const step::StepResult result = low.Step();
            ok &= Expect(facade_ok == result.converged,
                         "convergence flags disagree at step " + std::to_string(step));
            ok &= Expect(facade_ok,
                         "step " + std::to_string(step) + " did not converge");
            CompareApiToLowLevel(facade, low, difference);
        }
        ok &= Report(dynamic ? "dynamic, 5 steps, explicit vs low-level Model"
                             : "static, 2 steps, explicit vs low-level Model",
                     difference, kCompareAtol);
    }
    return ok;
}

//------------------------------------------------------------------------------
// Case 3: explicit mode still applies the reference twist
//------------------------------------------------------------------------------
// Analytic +90 deg rotation about the material 1-axis (the beam tangent): e2 -> e3, e3 -> -e2.
// Exact in floating point and independent of the implementation's quaternion helper on purpose.
Mat3 QuarterTurnAboutMaterialAxis1() {
    Mat3 rotation = Mat3::Zero();
    rotation(0, 0) = 1.;
    rotation(1, 2) = -1.;
    rotation(2, 1) = 1.;
    return rotation;
}

// R C R^T on the two 3x3 diagonal blocks of a 6x6 section matrix -- the manual equivalent of the
// rotation BeamBuilder::AddRefAxisTwist applies to the section matrices.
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

bool RunReferenceTwist() {
    std::printf("[3] explicit geometry + reference twist (90 deg) == pre-rotated low-level model\n");
    bool ok = true;
    const std::vector<api::NodeInput> nodes = StraightBeamNodes(kElementOrder);
    const std::vector<std::array<double, 2>> quadrature = FittedGlQuadrature(kQuadraturePoints);
    const std::vector<api::RefAxisTwistInput> twists{{0., 0.}, {1., kPi / 2.}};
    const std::size_t tip = nodes.size() - 1;

    {
        // Explicit mode WITH the twist distribution: the facade must rotate each supplied section
        // matrix at its own s. STATIC, like the upstream twisted-bending verification: the analytic
        // quarter turn and Eigen's quaternion rotation matrix differ by ~1e-16 relative, which a
        // static solve carries to ~1e-13 but a dynamic trajectory would amplify past 1e-12.
        api::BeamInterface twisted = BuildExplicitBeam(false, nodes, quadrature, twists);

        // Hand-built twin: the same sections, pre-rotated analytically at the twist value each
        // one carries (0 deg at s = 0, 90 deg at s = 1), with no twist input at all.
        const Mat3 identity = Mat3::Identity();
        const Mat3 quarter = QuarterTurnAboutMaterialAxis1();
        LowLevel low;
        BuildLowLevelBeam(low, false, nodes, quadrature,
                          {BeamSection{0., RotateSection(MassMatrix(), identity),
                                       RotateSection(StiffnessMatrix(), identity)},
                           BeamSection{1., RotateSection(MassMatrix(), quarter),
                                       RotateSection(StiffnessMatrix(), quarter)}});

        twisted.SetTipLoad(TwistLoad());
        low.state.f[tip] = TwistLoadEigen();

        Difference difference;
        for (std::size_t step = 0; step < 2; ++step) {
            const bool twisted_ok = twisted.Step();
            const step::StepResult result = low.Step();
            ok &= Expect(twisted_ok == result.converged,
                         "twist: convergence flags disagree at step " + std::to_string(step));
            CompareApiToLowLevel(twisted, low, difference);
        }
        ok &= Report("static, 2 steps, explicit twist vs pre-rotated Model", difference,
                     kCompareAtol);
    }

    {
        // The twist must actually change the answer, otherwise the comparison above could pass
        // with the rotation silently dropped.
        api::BeamInterface twisted = BuildExplicitBeam(true, nodes, quadrature, twists);
        api::BeamInterface plain = BuildExplicitBeam(true, nodes, quadrature);
        twisted.SetTipLoad(TwistLoad());
        plain.SetTipLoad(TwistLoad());
        Difference difference;
        for (std::size_t step = 0; step < 3; ++step) {
            const bool twisted_ok = twisted.Step();
            const bool plain_ok = plain.Step();
            ok &= Expect(twisted_ok && plain_ok,
                         "twist-effect check did not converge at step " + std::to_string(step));
            CompareApiState(twisted, plain, difference);
        }
        ok &= Expect(difference.worst > 1.e-6,
                     "the 90 deg reference twist had no effect on the explicit model");
        std::printf("  %-58s worst |twisted - untwisted| = %.3e  %s\n",
                    "twist is not a no-op", difference.worst,
                    difference.worst > 1.e-6 ? "PASS" : "FAIL");
    }
    return ok;
}

//------------------------------------------------------------------------------
// Case 4: validation and root handling in explicit mode
//------------------------------------------------------------------------------
bool RunValidation() {
    std::printf("[4] explicit-mode validation and ignored root placement\n");
    bool ok = true;
    const std::vector<api::NodeInput> nodes = StraightBeamNodes(kElementOrder);
    const std::vector<std::array<double, 2>> quadrature = FittedGlQuadrature(kQuadraturePoints);

    auto expect_invalid = [&](const std::string& label, const std::vector<api::NodeInput>& n,
                              const std::vector<std::array<double, 2>>& q, bool add_sections) {
        api::InterfaceBuilder builder;
        ConfigureSolution(builder.Solution(), true);
        auto& beam = builder.Beam(0);
        beam.SetExplicitNodes(n).SetExplicitQuadrature(q).FreeRoot();
        if (add_sections) AddUniformSections(beam);
        return ExpectThrows<std::invalid_argument>(label, [&] { (void)builder.Build(); });
    };

    ok &= expect_invalid("explicit: only one node", {nodes.front()}, quadrature, true);
    ok &= expect_invalid("explicit: empty quadrature", nodes, {}, true);

    std::vector<std::array<double, 2>> bad_xi = quadrature;
    bad_xi[2][0] = 1.25;
    ok &= expect_invalid("explicit: xi outside [-1, 1]", nodes, bad_xi, true);

    ok &= expect_invalid("explicit: no sections", nodes, quadrature, false);

    std::vector<api::NodeInput> unsorted = nodes;
    std::swap(unsorted[1], unsorted[2]);
    ok &= expect_invalid("explicit: decreasing s", unsorted, quadrature, true);

    std::vector<api::NodeInput> nan_nodes = nodes;
    nan_nodes[2].x0[0] = std::numeric_limits<double>::quiet_NaN();
    ok &= expect_invalid("explicit: NaN in a node", nan_nodes, quadrature, true);

    // RootInput::position / velocity / acceleration belong to the FITTED placement and must be
    // ignored in explicit mode: the nodes already carry global coordinates and initial motion.
    auto build_rooted = [&](bool set_root) {
        api::InterfaceBuilder builder;
        ConfigureSolution(builder.Solution(), false);
        auto& beam = builder.Beam(0);
        beam.SetExplicitNodes(nodes).SetExplicitQuadrature(quadrature).FixRoot();
        AddUniformSections(beam);
        if (set_root) {
            // 90 deg about the (y, z) diagonal, translated well away from the explicit beam: if
            // this were applied, every node position would move.
            const double h = std::sqrt(0.5);
            beam.SetRootPosition({5., -3., 2., 0., 0., h, h})
                .SetRootVelocity({1., 2., 3., 0.1, 0.2, 0.3})
                .SetRootAcceleration({0.4, 0.5, 0.6, 0.7, 0.8, 0.9});
        }
        return builder.Build();
    };

    api::BeamInterface plain = build_rooted(false);
    api::BeamInterface rooted = build_rooted(true);

    Difference ignored;
    CompareApiState(rooted, plain, ignored);
    ok &= Report("root.position/velocity/acceleration ignored in explicit mode", ignored, 0.);

    for (std::size_t i = 0; i < nodes.size(); ++i) {
        const api::NodeData data = rooted.GetNode(i);
        ok &= ExpectClose(data.position[0], nodes[i].x0[0], 1.e-15,
                          "explicit node " + std::to_string(i) + " x moved by root.position");
        ok &= ExpectClose(data.position[1], nodes[i].x0[1], 1.e-15,
                          "explicit node " + std::to_string(i) + " y moved by root.position");
        ok &= ExpectClose(data.position[2], nodes[i].x0[2], 1.e-15,
                          "explicit node " + std::to_string(i) + " z moved by root.position");
        for (std::size_t c = 0; c < 6; ++c) {
            ok &= ExpectClose(data.velocity[c], 0., 1.e-15,
                              "explicit node " + std::to_string(i) +
                                  " velocity changed by root.velocity");
            ok &= ExpectClose(data.acceleration[c], 0., 1.e-15,
                              "explicit node " + std::to_string(i) +
                                  " acceleration changed by root.acceleration");
        }
    }

    // PrescribeRootMotion still clamps the FIRST explicit node (same PrescribedBC as the fitted
    // path), and the static model still solves.
    rooted.SetTipLoad(TipLoad());
    ok &= Expect(rooted.Step(), "static step on the clamped explicit beam did not converge");
    const std::vector<double> loads = ApiConstraintLoads(rooted);
    ok &= Expect(!loads.empty(), "explicit mode lost the root PrescribedBC");
    ok &= Expect(rooted.GetBody(0).prescribed_root_constraint_id != api::kInvalidId,
                 "explicit mode did not record the root PrescribedBC id");
    return ok;
}

//------------------------------------------------------------------------------
// Case 5: NodeInput::s is preserved end to end
//------------------------------------------------------------------------------
bool RunNodeCoordinates() {
    std::printf("[5] explicit NodeInput::s / quadrature reach BodyData, NodeAt and GetBeamInput\n");
    bool ok = true;
    const std::vector<api::NodeInput> nodes = StraightBeamNodes(kElementOrder);
    const std::vector<std::array<double, 2>> quadrature = FittedGlQuadrature(kQuadraturePoints);

    // The builder's own view (Input()) exposes the explicit data.
    api::BeamBuilder builder;
    builder.SetExplicitNodes(nodes).SetExplicitQuadrature(quadrature);
    ok &= Expect(builder.Input().nodes.size() == nodes.size(), "BeamBuilder::Input().nodes size");
    ok &= Expect(builder.Input().quadrature.size() == quadrature.size(),
                 "BeamBuilder::Input().quadrature size");

    api::BeamInterface beam = BuildExplicitBeam(false, nodes, quadrature);
    const api::BodyData body = beam.GetBody(0);
    ok &= Expect(body.node_ids.size() == nodes.size(), "explicit body node count");
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        ok &= Expect(body.node_ids[i] == i, "explicit node " + std::to_string(i) + " id");
        ok &= ExpectClose(body.node_xi[i], (2. * nodes[i].s) - 1., 0.,
                          "explicit node " + std::to_string(i) + " node_xi");
        ok &= Expect(beam.NodeAt(nodes[i].s) == i,
                     "NodeAt(s) did not find explicit node " + std::to_string(i));
        ok &= ExpectClose(beam.GetNode(i).position[0], nodes[i].x0[0], 1.e-15,
                          "explicit node " + std::to_string(i) + " position");
    }

    // GetBeamInput keeps the explicit input for introspection.
    const api::BeamInput& stored = beam.GetBeamInput(0);
    ok &= Expect(stored.nodes.size() == nodes.size(), "GetBeamInput().nodes size");
    ok &= ExpectClose(stored.nodes.front().s, 0., 0., "GetBeamInput().nodes.front().s");
    ok &= ExpectClose(stored.nodes.back().s, 1., 0., "GetBeamInput().nodes.back().s");
    ok &= Expect(stored.quadrature == quadrature,
                 "GetBeamInput() does not return the explicit quadrature verbatim");

    // The fitted-path discretisation knobs are IGNORED in explicit mode: element_order 0 and a
    // section refinement that would generate a completely different rule must not change the model.
    {
        api::InterfaceBuilder knobs;
        ConfigureSolution(knobs.Solution(), true);
        auto& knob_beam = knobs.Beam(0);
        knob_beam.SetElementOrder(0)
            .SetSectionRefinement(9)
            .SetQuadratureRule(api::QuadratureRule::GaussLobatto)
            .SetQuadratureStyle(api::QuadratureStyle::WholeBeam)
            .SetExplicitNodes(nodes)
            .SetExplicitQuadrature(quadrature)
            .FixRoot();
        AddUniformSections(knob_beam);
        api::BeamInterface knob_model = knobs.Build();
        ok &= Expect(knob_model.NumNodes() == nodes.size(),
                     "fitted-path element_order changed the explicit node count");
        ok &= Expect(knob_model.GetBody(0).node_xi == body.node_xi,
                     "fitted-path knobs changed the explicit BodyData::node_xi");
        ok &= Expect(knob_model.GetBeamInput(0).element_order == 0,
                     "the explicit beam did not keep the (ignored) element_order setting");
    }

    // A standalone node added through AddNode keeps ignoring NodeInput::s: the beam path and the
    // standalone path must not contaminate each other's coordinates (a standalone node has none).
    api::InterfaceBuilder mixed;
    ConfigureSolution(mixed.Solution(), false);
    api::NodeInput support;
    support.s = 0.875;  // must be ignored
    support.x0 = {0., 0., 0., 1., 0., 0., 0.};
    const std::size_t support_id = mixed.AddNode(support);
    ok &= Expect(support_id == 0, "standalone node id");
    auto& mixed_beam = mixed.Beam(0);
    mixed_beam.SetExplicitNodes(nodes).SetExplicitQuadrature(quadrature).FixRoot();
    AddUniformSections(mixed_beam);
    api::BeamInterface mixed_model = mixed.Build();
    mixed_model.AddConstraint(api::ConstraintInput::Fixed(support_id));
    ok &= ExpectClose(mixed_model.GetNode(support_id).position[0], 0., 0.,
                      "standalone node position changed by NodeInput::s");
    ok &= Expect(mixed_model.RootNode(0) == 1, "beam root must follow the standalone node");
    return ok;
}

}  // namespace

int main() {
    std::printf(
        "api v1.3 acceptance: explicit geometry (nodes + quadrature supplied by the caller)\n");
    bool ok = true;
    ok &= RunExplicitEqualsFitted();
    ok &= RunExplicitEqualsLowLevel();
    ok &= RunReferenceTwist();
    ok &= RunValidation();
    ok &= RunNodeCoordinates();
    ok &= g_failures == 0;

    std::printf("\napi v1.3 explicit geometry: %s\n", ok ? "ALL OK" : "FAILED");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
