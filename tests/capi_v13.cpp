// Acceptance test for the C ABI v1.3 addition (include/gebt/gebt_c.h): EXPLICIT GEOMETRY.
//
// v1.3 appends `nodes`/`n_nodes` and `quadrature`/`n_quadrature` to gebt_beam_input (384 -> 416
// B) plus the value type gebt_quadrature_point {xi, weight}. n_nodes >= 2 switches a body to the
// explicit path, mirroring the C++ facade's api::BeamInput::nodes / api::BeamInput::quadrature and
// BeamBuilder::SetExplicitNodes / SetExplicitQuadrature: the caller supplies the FINAL
// discretisation (nodes with their element coordinate s, sections in the final material frame and
// a quadrature rule), and the library uses it verbatim -- no reference-line fit, no root
// placement, no section refinement, no GL/GLL generator. n_nodes == 0 keeps the fitted path
// exactly as in v1.2.
//
// Cases:
//   1. C ABI explicit vs C++ facade explicit   the SAME nodes/sections/quadrature through both
//                                              entry points; static and dynamic runs, step by step,
//                                              plus the prescribed-root form (root_kind = 2).
//   2. C ABI explicit vs C ABI fitted          a straight beam expressed both ways (GLL nodes +
//                                              identity q0 + GL rule vs two ref-axis keypoints +
//                                              rule/style/refinement), compared step by step.
//   3. error contract                          n_nodes = 1, missing nodes/quadrature, quadrature
//                                              without nodes, xi outside [-1, 1] (at finalize),
//                                              NaN node / decreasing s (at finalize), rejected
//                                              v1.2 descriptors, and add_beam atomicity.
//   4. version / layout                        GEBT_ABI_VERSION == 0x00010003, the frozen 416 B
//                                              layout with offsets 384/392/400/408, and
//                                              gebt_quadrature_point 16 B (xi @0, weight @8).
//
// The acceptance rule is the same one tests/capi_v12.cpp uses: the C ABI is a thin shell over the
// facade, so a C ABI run and its facade twin must agree to 0.0 (1e-12 is the acceptance bound, not
// a number the implementation needs).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "gebt/api/gebt.hpp"
#include "gebt/gebt_c.h"
#include "gebt/math/quadrature.hpp"

namespace {

namespace api = gebt::api;

int g_failures = 0;

void Check(bool condition, const char* expression, const char* file, int line) {
    if (!condition) {
        std::printf("  FAIL %s:%d: %s\n", file, line, expression);
        ++g_failures;
    }
}

#define CHECK(condition) Check((condition), #condition, __FILE__, __LINE__)

void Section(const char* name) { std::printf("capi v13: %s\n", name); }

// ---------------------------------------------------------------------------------------------
// Case data, matching tests/api_explicit.cpp so both entry points see the same discretisation.
// ---------------------------------------------------------------------------------------------
constexpr double kLength = 10.;
constexpr std::size_t kElementOrder = 4;      // -> 5 GLL nodes
constexpr std::size_t kQuadraturePoints = 5;  // 5-point Gauss-Legendre
constexpr double kTipLoad = 100.;             // N, transverse (-z)
constexpr double kTimeStep = 1.e-2;
constexpr double kDamping = 0.9;
constexpr double kSolveAtol = 1.e-10;
constexpr double kSolveRtol = 1.e-8;
constexpr std::size_t kSolveIterations = 15;
constexpr std::size_t kStaticRetries = 20;
constexpr double kCompareAtol = 1.e-12;  // C ABI vs facade, every case
constexpr std::size_t kSteps = 5;

// ---------------------------------------------------------------------------------------------
// RAII handle wrappers (same shape as tests/capi_v12.cpp)
// ---------------------------------------------------------------------------------------------
struct Model {
    gebt_model* handle{nullptr};
    Model() = default;
    Model(const Model&) = delete;
    Model& operator=(const Model&) = delete;
    ~Model() {
        if (handle != nullptr) gebt_model_destroy(handle);
    }
};

struct System {
    gebt_system* handle{nullptr};
    System() = default;
    System(const System&) = delete;
    System& operator=(const System&) = delete;
    ~System() {
        if (handle != nullptr) gebt_system_destroy(handle);
    }
};

// ---------------------------------------------------------------------------------------------
// POD helpers
// ---------------------------------------------------------------------------------------------
gebt_pose IdentityPose() {
    gebt_pose pose{};
    pose.p[3] = 1.;
    return pose;
}

gebt_pose Pose(double x, double y, double z, double qw = 1., double qx = 0., double qy = 0.,
               double qz = 0.) {
    gebt_pose pose{};
    pose.p[0] = x;
    pose.p[1] = y;
    pose.p[2] = z;
    pose.p[3] = qw;
    pose.p[4] = qx;
    pose.p[5] = qy;
    pose.p[6] = qz;
    return pose;
}

gebt_matrix6 MassMatrix() {
    gebt_matrix6 m{};
    m.m[0][0] = m.m[1][1] = m.m[2][2] = 8.538e-2;
    m.m[3][3] = 1.4433e-2;
    m.m[4][4] = 0.4097e-2;
    m.m[5][5] = 1.0336e-2;
    return m;
}

gebt_matrix6 StiffnessMatrix() {
    gebt_matrix6 c{};
    c.m[0][0] = 1368.17e3;
    c.m[1][1] = 88.56e3;
    c.m[2][2] = 38.78e3;
    c.m[3][3] = 16.9600e3;
    c.m[3][4] = 17.6100e3;
    c.m[3][5] = -0.3510e3;
    c.m[4][3] = 17.6100e3;
    c.m[4][4] = 59.1200e3;
    c.m[4][5] = -0.3700e3;
    c.m[5][3] = -0.3510e3;
    c.m[5][4] = -0.3700e3;
    c.m[5][5] = 141.470e3;
    return c;
}

api::Matrix6 ApiMatrix(const gebt_matrix6& matrix) {
    api::Matrix6 out{};
    for (std::size_t row = 0; row < 6; ++row) {
        for (std::size_t col = 0; col < 6; ++col) out[row][col] = matrix.m[row][col];
    }
    return out;
}

void FillUniformSections(gebt_section sections[2]) {
    const gebt_matrix6 mass = MassMatrix();
    const gebt_matrix6 stiffness = StiffnessMatrix();
    for (int i = 0; i < 2; ++i) {
        sections[i] = gebt_section{};
        sections[i].h.struct_size = sizeof(gebt_section);
        sections[i].h.abi_version = GEBT_ABI_VERSION;
        sections[i].s = static_cast<double>(i);
        sections[i].mass = mass;
        sections[i].stiffness = stiffness;
    }
}

gebt_params MakeParams(bool dynamic) {
    gebt_params params{};
    params.h.struct_size = sizeof params;
    params.h.abi_version = GEBT_ABI_VERSION;
    params.dynamic = dynamic ? 1u : 0u;
    params.dt = kTimeStep;
    params.rho_inf = kDamping;
    params.atol = kSolveAtol;
    params.rtol = kSolveRtol;
    params.max_iter = kSolveIterations;
    params.static_load_retries = kStaticRetries;
    return params;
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
        .SetStaticLoadRetries(kStaticRetries)
        .SetGravity({0., 0., 0.});
}

// ---------------------------------------------------------------------------------------------
// The explicit discretisation under test
// ---------------------------------------------------------------------------------------------
// 5 nodes of a straight 10 m beam along +x: x0 at the GLL positions, q0 = identity (the tangent
// is +x, so the fitted path derives the identity quaternion too), s = 0.5*(xi + 1).
std::vector<gebt_node_input> StraightBeamNodes() {
    const std::vector<double> xi =
        gebt::math::GetGllLocations(static_cast<int>(kElementOrder));
    std::vector<gebt_node_input> nodes(xi.size());
    for (std::size_t i = 0; i < xi.size(); ++i) {
        nodes[i] = gebt_node_input{};
        nodes[i].s = 0.5 * (xi[i] + 1.);
        nodes[i].x0 = Pose(kLength * nodes[i].s, 0., 0.);
    }
    return nodes;
}

// The same quadrature the FITTED path generates for this beam (two user sections at s = 0 and
// s = 1, GaussLegendre + Segmented, section_refinement = order - 1). Repeating the generator's own
// round trip (section location alpha = (x+1)/2, then back to the element domain with the ORIGINAL
// section grid {0, 1}) is what makes case 2 bit-for-bit identical rather than merely close: the map
// is the identity mathematically but costs the last bit of a few abscissas. This is the construction
// tests/api_explicit.cpp documents; see that file for the full explanation.
std::vector<gebt_quadrature_point> FittedGlQuadrature() {
    const std::vector<double> x = gebt::math::GetGlLocations(static_cast<int>(kQuadraturePoints));
    const std::vector<double> w = gebt::math::GetGlWeights(static_cast<int>(kQuadraturePoints));
    std::vector<gebt_quadrature_point> quadrature(kQuadraturePoints);
    for (std::size_t i = 0; i < kQuadraturePoints; ++i) {
        const double alpha = (x[i] + 1.) / 2.;                    // section location created
        const double grid = ((1. - alpha) * 0.) + (alpha * 1.);   // lerp on the section grid
        quadrature[i].xi = (2. * (grid - 0.) / 1.) - 1.;          // back to the element domain
        quadrature[i].weight = w[i] * (1. / 1.);                  // jacobian of the section span
    }
    return quadrature;
}

// Owns the arrays a C explicit-beam descriptor points into, so the descriptor can be handed to
// more than one call (the builder and the rejection sub-checks).
struct CExplicitBeam {
    std::vector<gebt_node_input> nodes;
    std::vector<gebt_quadrature_point> quadrature;
    gebt_section sections[2];
    gebt_beam_input desc{};

    CExplicitBeam(std::vector<gebt_node_input> node_list,
                  std::vector<gebt_quadrature_point> quadrature_list)
        : nodes(std::move(node_list)), quadrature(std::move(quadrature_list)) {
        FillUniformSections(sections);
        desc = gebt_beam_input{};
        desc.h.struct_size = sizeof desc;
        desc.h.abi_version = GEBT_ABI_VERSION;
        desc.root_kind = 1u;  // Fixed
        desc.root_position = IdentityPose();
        desc.root_velocity_sets_acceleration = 1u;
        desc.sections = sections;
        desc.n_sections = 2u;
        desc.nodes = nodes.data();
        desc.n_nodes = nodes.size();
        desc.quadrature = quadrature.data();
        desc.n_quadrature = quadrature.size();
        // Everything else -- element_order, quadrature_rule, quadrature_style,
        // section_refinement, ref_s/ref_pts/n_ref -- is left ZERO/NULL on purpose: in explicit
        // mode those fitted-path fields are ignored, so a valid descriptor must not need them.
    }
};

// Owns the arrays of a C FITTED-beam descriptor (the v1.2 path, unchanged).
struct CFittedBeam {
    double ref_s[2];
    double ref_pts[6];
    gebt_section sections[2];
    gebt_beam_input desc{};

    CFittedBeam() {
        ref_s[0] = 0.;
        ref_s[1] = 1.;
        ref_pts[0] = 0.;
        ref_pts[1] = 0.;
        ref_pts[2] = 0.;
        ref_pts[3] = kLength;
        ref_pts[4] = 0.;
        ref_pts[5] = 0.;
        FillUniformSections(sections);
        desc = gebt_beam_input{};
        desc.h.struct_size = sizeof desc;
        desc.h.abi_version = GEBT_ABI_VERSION;
        desc.element_order = kElementOrder;
        desc.quadrature_rule = 0u;                       // GaussLegendre
        desc.quadrature_style = 0u;                      // Segmented
        desc.section_refinement = kQuadraturePoints - 1; // -> the same 5-point GL rule
        desc.root_kind = 1u;                             // Fixed
        desc.root_position = IdentityPose();
        desc.root_velocity_sets_acceleration = 1u;
        desc.ref_s = ref_s;
        desc.ref_pts = ref_pts;
        desc.n_ref = 2u;
        desc.sections = sections;
        desc.n_sections = 2u;
    }
};

// ---------------------------------------------------------------------------------------------
// Building the C ABI side
// ---------------------------------------------------------------------------------------------
void BuildCModel(const CExplicitBeam& beam, bool dynamic, std::size_t root_kind,
                 const gebt_pose* root_u, Model& model, System& system) {
    const gebt_params params = MakeParams(dynamic);
    CHECK(gebt_model_create(&params, &model.handle) == GEBT_OK);
    CHECK(model.handle != nullptr);
    gebt_beam_input desc = beam.desc;
    desc.root_kind = root_kind;
    if (root_u != nullptr) desc.root_u = *root_u;
    size_t body = 999u;
    CHECK(gebt_model_add_beam(model.handle, &desc, &body) == GEBT_OK);
    CHECK(body == 0u);
    CHECK(gebt_model_finalize(model.handle) == GEBT_OK);
    CHECK(gebt_system_create(model.handle, &system.handle) == GEBT_OK);
    CHECK(system.handle != nullptr);
}

void BuildCFittedModel(const CFittedBeam& beam, bool dynamic, Model& model, System& system) {
    const gebt_params params = MakeParams(dynamic);
    CHECK(gebt_model_create(&params, &model.handle) == GEBT_OK);
    size_t body = 999u;
    CHECK(gebt_model_add_beam(model.handle, &beam.desc, &body) == GEBT_OK);
    CHECK(body == 0u);
    CHECK(gebt_model_finalize(model.handle) == GEBT_OK);
    CHECK(gebt_system_create(model.handle, &system.handle) == GEBT_OK);
}

// ---------------------------------------------------------------------------------------------
// Building the C++ facade side from the same data
// ---------------------------------------------------------------------------------------------
api::Pose ToApiPose(const gebt_pose& pose) {
    return {pose.p[0], pose.p[1], pose.p[2], pose.p[3], pose.p[4], pose.p[5], pose.p[6]};
}

api::NodeInput ToApiNode(const gebt_node_input& node) {
    api::NodeInput out;
    out.x0 = ToApiPose(node.x0);
    out.u0 = ToApiPose(node.u0);
    for (std::size_t c = 0; c < 6; ++c) {
        out.v0[c] = node.v0[c];
        out.vd0[c] = node.vd0[c];
    }
    out.s = node.s;
    return out;
}

std::vector<api::NodeInput> ToApiNodes(const std::vector<gebt_node_input>& nodes) {
    std::vector<api::NodeInput> out;
    out.reserve(nodes.size());
    for (const gebt_node_input& node : nodes) out.push_back(ToApiNode(node));
    return out;
}

std::vector<std::array<double, 2>> ToApiQuadrature(
    const std::vector<gebt_quadrature_point>& quadrature) {
    std::vector<std::array<double, 2>> out;
    out.reserve(quadrature.size());
    for (const gebt_quadrature_point& point : quadrature) out.push_back({point.xi, point.weight});
    return out;
}

// The facade twin: the same explicit data, and the same (ignored) fitted-path knobs the C
// descriptor leaves at zero, so the only difference under test is which entry point was used.
api::BeamInterface BuildExplicitFacade(const CExplicitBeam& beam, bool dynamic,
                                       std::size_t root_kind, const gebt_pose* root_u) {
    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution(), dynamic);
    api::BeamBuilder& facade_beam = builder.Beam(0);
    facade_beam.SetElementOrder(0)
        .SetQuadratureRule(api::QuadratureRule::GaussLobatto)
        .SetQuadratureStyle(api::QuadratureStyle::WholeBeam)
        .SetSectionRefinement(7)
        .SetExplicitNodes(ToApiNodes(beam.nodes))
        .SetExplicitQuadrature(ToApiQuadrature(beam.quadrature));
    if (root_kind == 2u) {
        facade_beam.PrescribeRootMotion(root_u != nullptr ? ToApiPose(*root_u) : api::Pose{
            0., 0., 0., 1., 0., 0., 0.});
    } else if (root_kind == 1u) {
        facade_beam.FixRoot();
    } else {
        facade_beam.FreeRoot();
    }
    facade_beam.AddSection(0., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()))
        .AddSection(1., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()));
    return builder.Build();
}

// ---------------------------------------------------------------------------------------------
// Step / read / compare helpers
// ---------------------------------------------------------------------------------------------
gebt_status StepOnce(gebt_system* system, gebt_step_result* result) {
    *result = gebt_step_result{};
    result->h.struct_size = sizeof *result;
    result->h.abi_version = GEBT_ABI_VERSION;
    return gebt_system_step(system, result);
}

std::vector<gebt_node_data> States(const gebt_system* system) {
    const size_t count = gebt_system_num_nodes(system);
    std::vector<gebt_node_data> states(count);
    if (count != 0 &&
        gebt_system_get_node_states(system, states.data(), 0, count, 0) != GEBT_OK) {
        states.clear();
    }
    return states;
}

std::vector<double> ConstraintLoads(const gebt_system* system) {
    size_t count = 0;
    if (gebt_system_get_constraint_loads(system, nullptr, 0, &count) != GEBT_OK) return {};
    std::vector<double> loads(count);
    size_t written = 0;
    if (gebt_system_get_constraint_loads(system, loads.data(), loads.size(), &written) !=
            GEBT_OK ||
        written != count) {
        return {};
    }
    return loads;
}

std::string SystemError(const gebt_system* system) {
    size_t needed = 0;
    if (gebt_system_last_error(system, nullptr, 0, &needed) != GEBT_OK) return "<query failed>";
    std::string text(needed + 1, '\0');
    size_t written = 0;
    gebt_system_last_error(system, text.data(), text.size(), &written);
    text.resize(written);
    return text;
}

std::string ModelError(const gebt_model* model) {
    size_t needed = 0;
    if (gebt_model_last_error(model, nullptr, 0, &needed) != GEBT_OK) return "<query failed>";
    std::string text(needed + 1, '\0');
    size_t written = 0;
    gebt_model_last_error(model, text.data(), text.size(), &written);
    text.resize(written);
    return text;
}

// Worst ABSOLUTE difference over every field of every node record.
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
};

bool Report(const std::string& label, const Difference& difference, double tolerance) {
    const bool ok = difference.worst <= tolerance;
    std::printf("  %-58s worst |diff| = %.3e  %s\n", label.c_str(), difference.worst,
                ok ? "PASS" : "FAIL");
    if (!ok) {
        std::printf("    first worst at %s\n", difference.where.c_str());
        ++g_failures;
    }
    return ok;
}

void CompareNodeRecord(const gebt_node_data& got, const gebt_node_data& want,
                       const std::string& prefix, Difference& difference) {
    difference.Check(static_cast<double>(got.id), static_cast<double>(want.id), prefix + "id");
    for (std::size_t c = 0; c < 7; ++c) {
        difference.Check(got.position.p[c], want.position.p[c],
                         prefix + "position[" + std::to_string(c) + "]");
        difference.Check(got.displacement.p[c], want.displacement.p[c],
                         prefix + "displacement[" + std::to_string(c) + "]");
    }
    for (std::size_t c = 0; c < 6; ++c) {
        difference.Check(got.velocity[c], want.velocity[c],
                         prefix + "velocity[" + std::to_string(c) + "]");
        difference.Check(got.acceleration[c], want.acceleration[c],
                         prefix + "acceleration[" + std::to_string(c) + "]");
        difference.Check(got.loads[c], want.loads[c], prefix + "loads[" + std::to_string(c) + "]");
    }
}

void CompareNodeRecord(const gebt_node_data& got, const api::NodeData& want,
                       const std::string& prefix, Difference& difference) {
    difference.Check(static_cast<double>(got.id), static_cast<double>(want.id), prefix + "id");
    for (std::size_t c = 0; c < 7; ++c) {
        difference.Check(got.position.p[c], want.position[c],
                         prefix + "position[" + std::to_string(c) + "]");
        difference.Check(got.displacement.p[c], want.displacement[c],
                         prefix + "displacement[" + std::to_string(c) + "]");
    }
    for (std::size_t c = 0; c < 6; ++c) {
        difference.Check(got.velocity[c], want.velocity[c],
                         prefix + "velocity[" + std::to_string(c) + "]");
        difference.Check(got.acceleration[c], want.acceleration[c],
                         prefix + "acceleration[" + std::to_string(c) + "]");
        difference.Check(got.loads[c], want.loads[c], prefix + "loads[" + std::to_string(c) + "]");
    }
}

void CompareStates(const std::vector<gebt_node_data>& got,
                   const std::vector<gebt_node_data>& want, Difference& difference,
                   const std::string& tag = "") {
    difference.Check(static_cast<double>(got.size()), static_cast<double>(want.size()),
                     tag + "node count");
    const std::size_t count = std::min(got.size(), want.size());
    for (std::size_t node = 0; node < count; ++node) {
        CompareNodeRecord(got[node], want[node], tag + "node " + std::to_string(node) + " ",
                          difference);
    }
}

void CompareStates(const std::vector<gebt_node_data>& got, const api::BeamInterface& reference,
                   Difference& difference) {
    difference.Check(static_cast<double>(got.size()), static_cast<double>(reference.NumNodes()),
                     "node count");
    const std::size_t count = std::min(got.size(), reference.NumNodes());
    for (std::size_t node = 0; node < count; ++node) {
        CompareNodeRecord(got[node], reference.GetNode(node),
                          "node " + std::to_string(node) + " ", difference);
    }
}

void CompareMultipliers(const std::vector<double>& got, const std::vector<double>& want,
                        Difference& difference) {
    difference.Check(static_cast<double>(got.size()), static_cast<double>(want.size()),
                     "lambda size");
    const std::size_t count = std::min(got.size(), want.size());
    for (std::size_t row = 0; row < count; ++row) {
        difference.Check(got[row], want[row], "lambda[" + std::to_string(row) + "]");
    }
}

void CompareMultipliers(const std::vector<double>& got, const api::BeamInterface& reference,
                        Difference& difference) {
    std::vector<double> want;
    reference.GetConstraintLoads(want);
    CompareMultipliers(got, want, difference);
}

const double kTransverseLoad[6] = {0., 0., -kTipLoad, 0., 0., 0.};

// ---------------------------------------------------------------------------------------------
// Case 1: C ABI explicit geometry == C++ facade explicit geometry
// ---------------------------------------------------------------------------------------------
bool RunExplicitEqualsFacade() {
    Section("case 1: C ABI explicit geometry == C++ facade explicit geometry");
    const CExplicitBeam c_beam(StraightBeamNodes(), FittedGlQuadrature());

    bool ok = true;
    for (const bool dynamic : {false, true}) {
        Model model;
        System system;
        BuildCModel(c_beam, dynamic, 1u, nullptr, model, system);
        api::BeamInterface facade = BuildExplicitFacade(c_beam, dynamic, 1u, nullptr);

        CHECK(gebt_system_num_nodes(system.handle) == kElementOrder + 1);
        CHECK(facade.NumNodes() == kElementOrder + 1);
        CHECK(gebt_system_num_constraint_rows(system.handle) == 6u);
        CHECK(facade.NumConstraintDofs() == 6u);

        CHECK(gebt_system_set_node_load(system.handle, kElementOrder, kTransverseLoad) == GEBT_OK);
        facade.SetNodeLoad(facade.TipNode(), api::Vector6{0., 0., -kTipLoad, 0., 0., 0.});

        Difference difference;
        const std::size_t steps = dynamic ? kSteps : 2;
        for (std::size_t step = 0; step < steps; ++step) {
            gebt_step_result result{};
            CHECK(StepOnce(system.handle, &result) == GEBT_OK);
            CHECK(result.converged == 1u);
            CHECK(facade.Step());
            CompareStates(States(system.handle), facade, difference);
            CompareMultipliers(ConstraintLoads(system.handle), facade, difference);
        }
        ok &= Report(dynamic ? "dynamic, 5 steps, C explicit vs C++ facade explicit"
                             : "static, 2 steps, C explicit vs C++ facade explicit",
                     difference, kCompareAtol);
    }

    // The prescribed-root form (root_kind = 2) still applies to the FIRST explicit node. A rigid
    // enforced root motion is compared between the C ABI and the facade twin; identical data, so
    // the two runs must agree exactly.
    {
        const gebt_pose root_motion = Pose(0.02, -0.01, 0.03, 0.9999875, 0., 0., 0.005);
        Model model;
        System system;
        BuildCModel(c_beam, false, 2u, &root_motion, model, system);
        api::BeamInterface facade = BuildExplicitFacade(c_beam, false, 2u, &root_motion);
        CHECK(gebt_system_num_constraint_rows(system.handle) == 6u);
        CHECK(facade.NumConstraintDofs() == 6u);

        CHECK(gebt_system_set_node_load(system.handle, kElementOrder, kTransverseLoad) == GEBT_OK);
        facade.SetNodeLoad(facade.TipNode(), api::Vector6{0., 0., -kTipLoad, 0., 0., 0.});

        Difference difference;
        for (std::size_t step = 0; step < 2; ++step) {
            gebt_step_result result{};
            CHECK(StepOnce(system.handle, &result) == GEBT_OK);
            CHECK(result.converged == 1u);
            CHECK(facade.Step());
            CompareStates(States(system.handle), facade, difference);
            CompareMultipliers(ConstraintLoads(system.handle), facade, difference);
        }
        ok &= Report("static, 2 steps, prescribed root (kind 2) in explicit mode", difference,
                     kCompareAtol);

        // The enforced root movement must actually be in the answer, otherwise the comparison
        // above would pass for a dropped PrescribedBC as well.
        const gebt_node_data root = States(system.handle).front();
        const double moved = std::abs(root.displacement.p[0] - root_motion.p[0]) +
                             std::abs(root.displacement.p[1] - root_motion.p[1]) +
                             std::abs(root.displacement.p[2] - root_motion.p[2]);
        CHECK(moved < 1.e-12);
    }
    return ok;
}

// ---------------------------------------------------------------------------------------------
// Case 2: C ABI explicit geometry == the C ABI fitted path for the same straight beam
// ---------------------------------------------------------------------------------------------
bool RunExplicitEqualsFitted() {
    Section("case 2: C ABI explicit (GLL nodes + GL rule) == C ABI fitted (ref axis + refinement)");
    const CExplicitBeam explicit_beam(StraightBeamNodes(), FittedGlQuadrature());
    const CFittedBeam fitted_beam;

    bool ok = true;
    for (const bool dynamic : {false, true}) {
        Model explicit_model;
        System explicit_system;
        BuildCModel(explicit_beam, dynamic, 1u, nullptr, explicit_model, explicit_system);

        Model fitted_model;
        System fitted_system;
        BuildCFittedModel(fitted_beam, dynamic, fitted_model, fitted_system);

        CHECK(gebt_system_num_nodes(explicit_system.handle) == kElementOrder + 1);
        CHECK(gebt_system_num_nodes(fitted_system.handle) == kElementOrder + 1);
        CHECK(gebt_system_num_constraint_rows(explicit_system.handle) ==
              gebt_system_num_constraint_rows(fitted_system.handle));

        CHECK(gebt_system_set_node_load(explicit_system.handle, kElementOrder, kTransverseLoad) ==
              GEBT_OK);
        CHECK(gebt_system_set_node_load(fitted_system.handle, kElementOrder, kTransverseLoad) ==
              GEBT_OK);

        Difference difference;
        const std::size_t steps = dynamic ? kSteps : 2;
        for (std::size_t step = 0; step < steps; ++step) {
            gebt_step_result explicit_result{};
            gebt_step_result fitted_result{};
            CHECK(StepOnce(explicit_system.handle, &explicit_result) == GEBT_OK);
            CHECK(StepOnce(fitted_system.handle, &fitted_result) == GEBT_OK);
            CHECK(explicit_result.converged == 1u);
            CHECK(fitted_result.converged == 1u);
            CompareStates(States(explicit_system.handle), States(fitted_system.handle),
                          difference);
            CompareMultipliers(ConstraintLoads(explicit_system.handle),
                               ConstraintLoads(fitted_system.handle), difference);
        }
        ok &= Report(dynamic ? "dynamic, 5 steps, explicit vs fitted"
                             : "static, 2 steps, explicit vs fitted",
                     difference, kCompareAtol);
    }
    return ok;
}

// ---------------------------------------------------------------------------------------------
// Case 3: the explicit descriptor's error contract
// ---------------------------------------------------------------------------------------------
bool RunErrorContract() {
    Section("case 3: explicit-geometry error contract");
    const CExplicitBeam valid(StraightBeamNodes(), FittedGlQuadrature());
    bool ok = true;

    // A fresh, empty model: every rejection below must be reported by gebt_model_add_beam with -1
    // and leave no body behind (an empty model cannot be finalized).
    const auto rejected_add = [](const gebt_beam_input& desc, const char* needle) {
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        size_t body = 999u;
        const gebt_status status = gebt_model_add_beam(model.handle, &desc, &body);
        CHECK(status == GEBT_INVALID_ARGUMENT);
        CHECK(body == 0u);
        const std::string error = ModelError(model.handle);
        CHECK(!error.empty());
        if (needle != nullptr) CHECK(std::strstr(error.c_str(), needle) != nullptr);
        // Nothing was appended, so finalize reports the empty model.
        CHECK(gebt_model_finalize(model.handle) == GEBT_INVALID_STATE);
        return status == GEBT_INVALID_ARGUMENT;
    };

    // n_nodes == 1: a single node is not a beam element.
    {
        gebt_beam_input desc = valid.desc;
        desc.n_nodes = 1u;
        ok &= rejected_add(desc, "n_nodes");
    }
    // n_nodes > 0 with a NULL nodes pointer.
    {
        gebt_beam_input desc = valid.desc;
        desc.nodes = nullptr;
        ok &= rejected_add(desc, "nodes");
    }
    // Explicit mode requires quadrature: NULL pointer with n_quadrature > 0.
    {
        gebt_beam_input desc = valid.desc;
        desc.quadrature = nullptr;
        ok &= rejected_add(desc, "quadrature");
    }
    // ... and a zero count.
    {
        gebt_beam_input desc = valid.desc;
        desc.n_quadrature = 0u;
        ok &= rejected_add(desc, "quadrature");
    }
    // Quadrature without nodes: self-inconsistent (the fitted path ignores quadrature).
    {
        gebt_beam_input desc = valid.desc;
        desc.nodes = nullptr;
        desc.n_nodes = 0u;
        // quadrature/n_quadrature stay set: this is exactly the "forgot the nodes" mistake
        ok &= rejected_add(desc, "n_quadrature");
    }
    // No sections is rejected on both paths.
    {
        gebt_beam_input desc = valid.desc;
        desc.n_sections = 0u;
        ok &= rejected_add(desc, "section");
    }
    // Missing twist arrays are still caught in explicit mode (twist applies to both paths).
    {
        gebt_beam_input desc = valid.desc;
        desc.n_twist = 1u;  // ref_twist_s/ref_twist are NULL from the zero-initialised descriptor
        ok &= rejected_add(desc, "ref_twist_s");
    }
    // An old (v1.2) caller is rejected instead of mis-read: 384 B / 0x00010002.
    {
        gebt_beam_input desc = valid.desc;
        desc.h.abi_version = 0x00010002u;
        ok &= rejected_add(desc, "abi_version");
    }
    {
        gebt_beam_input desc = valid.desc;
        desc.h.struct_size = 384u;  // the v1.2 gebt_beam_input size
        ok &= rejected_add(desc, "struct_size");
    }

    // VALUE-level validation is the facade's, so it surfaces from finalize as -1: an xi outside
    // [-1, 1], a NaN node and decreasing node s all pass add_beam and fail finalize.
    {
        std::vector<gebt_quadrature_point> bad_quadrature = valid.quadrature;
        bad_quadrature[2].xi = 1.25;
        const CExplicitBeam bad(valid.nodes, bad_quadrature);
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        size_t body = 999u;
        CHECK(gebt_model_add_beam(model.handle, &bad.desc, &body) == GEBT_OK);
        CHECK(gebt_model_finalize(model.handle) == GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(model.handle).c_str(), "quadrature") != nullptr);

        // The same descriptor with the offending abscissa fixed finalizes cleanly, so the
        // rejection above really came from the value and not from the surrounding data.
        const CExplicitBeam good(valid.nodes, valid.quadrature);
        Model good_model;
        CHECK(gebt_model_create(nullptr, &good_model.handle) == GEBT_OK);
        CHECK(gebt_model_add_beam(good_model.handle, &good.desc, &body) == GEBT_OK);
        CHECK(gebt_model_finalize(good_model.handle) == GEBT_OK);
    }
    {
        std::vector<gebt_node_input> bad_nodes = valid.nodes;
        bad_nodes[2].x0.p[0] = std::numeric_limits<double>::quiet_NaN();
        const CExplicitBeam bad(bad_nodes, valid.quadrature);
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        size_t body = 999u;
        CHECK(gebt_model_add_beam(model.handle, &bad.desc, &body) == GEBT_OK);
        CHECK(gebt_model_finalize(model.handle) == GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(model.handle).c_str(), "NaN") != nullptr);
    }
    {
        std::vector<gebt_node_input> bad_nodes = valid.nodes;
        std::swap(bad_nodes[1], bad_nodes[2]);  // decreasing s
        const CExplicitBeam bad(bad_nodes, valid.quadrature);
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        size_t body = 999u;
        CHECK(gebt_model_add_beam(model.handle, &bad.desc, &body) == GEBT_OK);
        CHECK(gebt_model_finalize(model.handle) == GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(model.handle).c_str(), "non-decreasing") != nullptr);
    }

    // add_beam atomicity: a rejected body does not disturb a valid one already in the model.
    {
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        size_t body = 999u;
        CHECK(gebt_model_add_beam(model.handle, &valid.desc, &body) == GEBT_OK);
        CHECK(body == 0u);
        gebt_beam_input rejected = valid.desc;
        rejected.n_nodes = 1u;
        CHECK(gebt_model_add_beam(model.handle, &rejected, &body) == GEBT_INVALID_ARGUMENT);
        CHECK(gebt_model_finalize(model.handle) == GEBT_OK);
        CHECK(gebt_model_num_nodes(model.handle) == kElementOrder + 1);
    }
    return ok;
}

// ---------------------------------------------------------------------------------------------
// Case 4: version, frozen v1.3 layout, and the rejection of a v1.2 descriptor
// ---------------------------------------------------------------------------------------------
void RunVersionAndLayout() {
    Section("case 4: version and v1.3 layout");
    CHECK(gebt_abi_version() == GEBT_ABI_VERSION);
    CHECK(GEBT_ABI_VERSION == 0x00010003u);

    // The new value type.
    CHECK(sizeof(gebt_quadrature_point) == 16);
    CHECK(offsetof(gebt_quadrature_point, xi) == 0);
    CHECK(offsetof(gebt_quadrature_point, weight) == 8);
    CHECK(alignof(gebt_quadrature_point) == 8);

    // The beam descriptor's appended tail.
    CHECK(sizeof(gebt_beam_input) == 416);  // v1.3: 384 -> 416
    CHECK(offsetof(gebt_beam_input, ref_twist_s) == 360);
    CHECK(offsetof(gebt_beam_input, ref_twist) == 368);
    CHECK(offsetof(gebt_beam_input, n_twist) == 376);
    CHECK(offsetof(gebt_beam_input, nodes) == 384);
    CHECK(offsetof(gebt_beam_input, n_nodes) == 392);
    CHECK(offsetof(gebt_beam_input, quadrature) == 400);
    CHECK(offsetof(gebt_beam_input, n_quadrature) == 408);
    CHECK(sizeof(gebt_beam_input) % 8 == 0);

    // Everything else in the frozen v1 layout keeps its size (v1.3 is purely additive).
    CHECK(sizeof(gebt_header) == 16);
    CHECK(sizeof(gebt_vec3) == 24);
    CHECK(sizeof(gebt_vec6) == 48);
    CHECK(sizeof(gebt_pose) == 56);
    CHECK(sizeof(gebt_matrix6) == 288);
    CHECK(sizeof(gebt_node_input) == 216);
    CHECK(sizeof(gebt_node_data) == 264);
    CHECK(sizeof(gebt_node_loads) == 48);
    CHECK(sizeof(gebt_section) == 600);
    CHECK(sizeof(gebt_constraint) == 160);
    CHECK(sizeof(gebt_mass_element) == 312);
    CHECK(sizeof(gebt_spring_element) == 48);
    CHECK(sizeof(gebt_params) == 96);
    CHECK(sizeof(gebt_step_result) == 80);
    CHECK(offsetof(gebt_node_input, s) == 208);
    CHECK(offsetof(gebt_node_input, x0) == 0);
    CHECK(offsetof(gebt_node_input, u0) == 56);
    CHECK(offsetof(gebt_node_input, v0) == 112);
    CHECK(offsetof(gebt_node_input, vd0) == 160);
}

}  // namespace

int main() {
    std::printf(
        "capi v1.3 acceptance: explicit geometry (nodes + quadrature through gebt_beam_input)\n");
    bool ok = true;
    ok &= RunExplicitEqualsFacade();
    ok &= RunExplicitEqualsFitted();
    ok &= RunErrorContract();
    RunVersionAndLayout();
    ok &= g_failures == 0;

    if (!ok) {
        std::printf("capi v1.3: FAILED (%d check%s)\n", g_failures, g_failures == 1 ? "" : "s");
        return EXIT_FAILURE;
    }
    std::printf("capi v1.3: PASS\n");
    return EXIT_SUCCESS;
}
