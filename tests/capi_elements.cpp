// Acceptance test for the C ABI v1.1 additions (include/gebt/gebt_c.h):
//
//   1. standalone nodes        gebt_model_add_node (consumes the frozen gebt_node_input record)
//   2. point masses / springs  gebt_model_add_mass_element / gebt_model_add_spring_element
//   3. RotationControl         gebt_constraint.kind == 4, its `control` field and the run-time
//                              setter gebt_system_set_constraint_control
//   4. initial conditions      gebt_beam_input.root_velocity_sets_acceleration (0 = velocity-only,
//                              nonzero = the full rigid-body field with the centripetal term)
//
// The acceptance rule is the one the C ABI contract test already uses plus one: every model is also
// built through the C++ facade (gebt::api) in this test, both are stepped side by side, and every
// node's whole NodeData record is compared. The C ABI is a thin shell over that same facade, so the
// two runs are expected to agree to 0.0; the tolerances below (1e-12 for trajectories, 1e-14 for the
// initial-condition arithmetic) are the acceptance bounds, not numbers the implementation needs.
//
// The error contract of the new entry points is covered too: a malformed descriptor header is a -1,
// an out-of-range node / unknown model constraint index is a -2, a spring from a node to itself is a
// -1 at finalize (the facade validates mass/spring node ids in Build(), i.e. in our finalize, since
// beam nodes are only numbered there), and an unknown constraint kind (7) is rejected with -1.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

#include "gebt/api/gebt.hpp"
#include "gebt/gebt_c.h"

namespace {

using namespace gebt;

int g_failures = 0;

void Check(bool condition, const char* expression, const char* file, int line) {
    if (!condition) {
        std::printf("  FAIL %s:%d: %s\n", file, line, expression);
        ++g_failures;
    }
}

#define CHECK(condition) Check((condition), #condition, __FILE__, __LINE__)

void Section(const char* name) { std::printf("capi elements: %s\n", name); }

constexpr double kPi = 3.14159265358979323846264338327950288;

// ---------------------------------------------------------------------------------------------
// RAII handle wrappers (same shape as tests/capi_contract.cpp)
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
// Constant case data and POD <-> facade conversion helpers
// ---------------------------------------------------------------------------------------------
gebt_pose IdentityPose() {
    gebt_pose pose{};
    pose.p[3] = 1.;
    return pose;
}

gebt_pose Pose(double x, double y, double z) {
    gebt_pose pose = IdentityPose();
    pose.p[0] = x;
    pose.p[1] = y;
    pose.p[2] = z;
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

api::Matrix6 ToApiMatrix(const gebt_matrix6& matrix) {
    api::Matrix6 out{};
    for (std::size_t row = 0; row < 6; ++row) {
        for (std::size_t col = 0; col < 6; ++col) out[row][col] = matrix.m[row][col];
    }
    return out;
}

api::Pose ToApiPose(const gebt_pose& pose) {
    return api::Pose{pose.p[0], pose.p[1], pose.p[2], pose.p[3],
                     pose.p[4], pose.p[5], pose.p[6]};
}

api::NodeInput ToApiNode(const gebt_node_input& node) {
    api::NodeInput out;
    out.x0 = ToApiPose(node.x0);
    out.u0 = ToApiPose(node.u0);
    out.v0 = api::Vector6{node.v0[0], node.v0[1], node.v0[2],
                          node.v0[3], node.v0[4], node.v0[5]};
    out.vd0 = api::Vector6{node.vd0[0], node.vd0[1], node.vd0[2],
                           node.vd0[3], node.vd0[4], node.vd0[5]};
    return out;
}

gebt_params MakeParams(bool dynamic, double dt, double rho_inf, std::size_t max_iter,
                       double atol, double rtol, std::size_t static_load_retries,
                       double gravity_z) {
    gebt_params params{};
    params.h.struct_size = sizeof params;
    params.h.abi_version = GEBT_ABI_VERSION;
    params.dynamic = dynamic ? 1u : 0u;
    params.dt = dt;
    params.rho_inf = rho_inf;
    params.atol = atol;
    params.rtol = rtol;
    params.max_iter = max_iter;
    params.static_load_retries = static_load_retries;
    params.gravity.v[0] = 0.;
    params.gravity.v[1] = 0.;
    params.gravity.v[2] = gravity_z;
    return params;
}

// A straight two-keypoint, two-section beam whose descriptor points into its own storage.
struct StraightBeam {
    double ref_s[2];
    double ref_pts[6];
    gebt_section sections[2];
    gebt_beam_input desc;

    StraightBeam(double length, std::size_t order, std::size_t root_kind,
                 const gebt_pose& position) {
        ref_s[0] = 0.;
        ref_s[1] = 1.;
        ref_pts[0] = 0.;
        ref_pts[1] = 0.;
        ref_pts[2] = 0.;
        ref_pts[3] = length;
        ref_pts[4] = 0.;
        ref_pts[5] = 0.;
        const gebt_matrix6 mass = MassMatrix();
        const gebt_matrix6 stiffness = StiffnessMatrix();
        for (int i = 0; i < 2; ++i) {
            sections[i].h.struct_size = sizeof(gebt_section);
            sections[i].h.abi_version = GEBT_ABI_VERSION;
            sections[i].s = static_cast<double>(i);
            sections[i].mass = mass;
            sections[i].stiffness = stiffness;
        }
        desc = gebt_beam_input{};
        desc.h.struct_size = sizeof desc;
        desc.h.abi_version = GEBT_ABI_VERSION;
        desc.element_order = order;
        desc.quadrature_rule = 0u;   // GaussLegendre
        desc.quadrature_style = 1u;  // WholeBeam
        desc.section_refinement = order;
        desc.root_kind = root_kind;
        desc.root_position = position;
        desc.root_velocity_sets_acceleration = 1u;  // v1.1: keep the v1.0 rigid-body field
        desc.ref_s = ref_s;
        desc.ref_pts = ref_pts;
        desc.n_ref = 2;
        desc.sections = sections;
        desc.n_sections = 2;
    }
};

// Adds the same beam through the facade, as body 0.
void AddApiStraightBeam(api::InterfaceBuilder& builder, double length, std::size_t order,
                        bool prescribe_root, const api::Pose& position) {
    api::BeamBuilder& beam = builder.Beam(0);
    beam.SetElementOrder(order)
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {length, 0., 0.})
        .AddSection(0., ToApiMatrix(MassMatrix()), ToApiMatrix(StiffnessMatrix()))
        .AddSection(1., ToApiMatrix(MassMatrix()), ToApiMatrix(StiffnessMatrix()));
    if (prescribe_root) {
        beam.FixRoot();
    } else {
        beam.FreeRoot();
    }
    beam.SetRootPosition(position);
}

gebt_status AddStraightBeam(gebt_model* model, const StraightBeam& beam) {
    size_t body = 0;
    return gebt_model_add_beam(model, &beam.desc, &body);
}

// ---------------------------------------------------------------------------------------------
// Step / read helpers, and the state comparison against the facade
// ---------------------------------------------------------------------------------------------
gebt_status StepOnce(gebt_system* system, gebt_step_result* result) {
    *result = gebt_step_result{};
    result->h.struct_size = sizeof *result;
    result->h.abi_version = GEBT_ABI_VERSION;
    return gebt_system_step(system, result);
}

std::vector<gebt_node_data> States(gebt_system* system) {
    const size_t count = gebt_system_num_nodes(system);
    std::vector<gebt_node_data> states(count);
    if (count != 0 && gebt_system_get_node_states(system, states.data(), 0, count, 0) != GEBT_OK) {
        states.clear();
    }
    return states;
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

// Worst absolute difference, plus where it happened, over every field of every node record.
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
    std::printf("  %-58s worst |C ABI - facade| = %.3e  %s\n", label.c_str(), difference.worst,
                ok ? "PASS" : "FAIL");
    if (!ok) {
        std::printf("    first worst at %s\n", difference.where.c_str());
        ++g_failures;
    }
    return ok;
}

void CompareStates(const std::vector<gebt_node_data>& states, const api::BeamInterface& reference,
                   Difference& difference, const std::string& tag = "") {
    difference.Check(static_cast<double>(states.size()),
                     static_cast<double>(reference.NumNodes()), tag + "node count");
    const std::size_t count = std::min(states.size(), reference.NumNodes());
    for (std::size_t node = 0; node < count; ++node) {
        const api::NodeData want = reference.GetNode(node);
        const gebt_node_data& got = states[node];
        const std::string prefix = tag + "node " + std::to_string(node) + " ";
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
            difference.Check(got.loads[c], want.loads[c],
                             prefix + "loads[" + std::to_string(c) + "]");
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Case 1: standalone support node + mass node + spring, dynamic trajectory
//
//   node 0  standalone support at the origin, Fixed
//   node 1  standalone mass at (0, 0, -L0), carrying a diagonal 6x6 MassElement
//   spring  node0 <-> node1, k = 50 N/m, l0 = 1 m
//   gravity (0, 0, -9.81)
//
// The same model is built through the facade and both are stepped together; every node state is
// compared after the initial state and after each of the 20 steps.
// ---------------------------------------------------------------------------------------------
constexpr double kMass = 2.0;
constexpr double kMassInertia = 0.5;
constexpr double kSpringStiffness = 50.;
constexpr double kSpringLength = 1.;
constexpr double kGravity = 9.81;
constexpr double kMassSpringTimeStep = 1.e-3;
constexpr int kMassSpringSteps = 20;

gebt_matrix6 MassElementMatrix() {
    gebt_matrix6 m{};
    m.m[0][0] = m.m[1][1] = m.m[2][2] = kMass;
    m.m[3][3] = m.m[4][4] = m.m[5][5] = kMassInertia;
    return m;
}

void RunMassSpring() {
    Section("standalone node + mass element + spring, dynamic");

    const gebt_params params =
        MakeParams(/*dynamic=*/true, kMassSpringTimeStep, /*rho_inf=*/0.5,
                   /*max_iter=*/15, /*atol=*/1.e-10, /*rtol=*/1.e-8, /*retries=*/1,
                   /*gravity_z=*/-kGravity);
    Model model;
    CHECK(gebt_model_create(&params, &model.handle) == GEBT_OK);

    gebt_node_input support{};
    support.x0 = IdentityPose();
    std::size_t support_id = 99u;
    CHECK(gebt_model_add_node(model.handle, &support, &support_id) == GEBT_OK);
    CHECK(support_id == 0u);

    gebt_node_input mass_node{};
    mass_node.x0 = Pose(0., 0., -kSpringLength);
    std::size_t mass_id = 99u;
    CHECK(gebt_model_add_node(model.handle, &mass_node, &mass_id) == GEBT_OK);
    CHECK(mass_id == 1u);

    gebt_mass_element mass_element{};
    mass_element.h.struct_size = sizeof mass_element;
    mass_element.h.abi_version = GEBT_ABI_VERSION;
    mass_element.node = mass_id;
    mass_element.M_star = MassElementMatrix();
    CHECK(gebt_model_add_mass_element(model.handle, &mass_element) == GEBT_OK);

    gebt_spring_element spring{};
    spring.h.struct_size = sizeof spring;
    spring.h.abi_version = GEBT_ABI_VERSION;
    spring.node0 = support_id;
    spring.node1 = mass_id;
    spring.stiffness = kSpringStiffness;
    spring.undeformed_length = kSpringLength;
    CHECK(gebt_model_add_spring_element(model.handle, &spring) == GEBT_OK);

    gebt_constraint fixed{};
    fixed.h.struct_size = sizeof fixed;
    fixed.h.abi_version = GEBT_ABI_VERSION;
    fixed.kind = 0u;  // Fixed
    fixed.derive_offset = 1u;
    fixed.node_a = support_id;
    fixed.control = 0.;
    std::size_t fixed_id = 99u;
    CHECK(gebt_model_add_constraint(model.handle, &fixed, &fixed_id) == GEBT_OK);
    CHECK(fixed_id == 0u);

    CHECK(gebt_model_finalize(model.handle) == GEBT_OK);
    CHECK(gebt_model_num_nodes(model.handle) == 2u);
    System system;
    CHECK(gebt_system_create(model.handle, &system.handle) == GEBT_OK);
    CHECK(gebt_system_num_nodes(system.handle) == 2u);

    // The facade twin: byte-for-byte the same construction inputs.
    api::InterfaceBuilder builder;
    builder.Solution()
        .EnableDynamicSolve()
        .SetTimeStep(kMassSpringTimeStep)
        .SetDampingFactor(0.5)
        .SetMaximumNonlinearIterations(15)
        .SetTolerances(1.e-10, 1.e-8)
        .SetStaticLoadRetries(1)
        .SetGravity({0., 0., -kGravity});
    builder.AddNode(ToApiNode(support));
    builder.AddNode(ToApiNode(mass_node));
    builder.AddMassElement(mass_id, ToApiMatrix(mass_element.M_star));
    builder.AddSpringElement(support_id, mass_id, kSpringStiffness, kSpringLength);
    api::BeamInterface reference = builder.Build();
    reference.AddConstraint(api::ConstraintInput::Fixed(support_id));
    CHECK(reference.NumNodes() == 2u);
    CHECK(reference.NumBodies() == 0u);

    Difference difference;
    CompareStates(States(system.handle), reference, difference, "initial ");
    for (int step = 1; step <= kMassSpringSteps; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(system.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
        CHECK(reference.Step());
        CompareStates(States(system.handle), reference, difference,
                      "step " + std::to_string(step) + " ");
    }
    Report("mass-spring trajectory, 20 dynamic steps", difference, 1.e-12);

    // Sanity: the mass node actually moved under gravity (a silent no-op would also "match").
    const std::vector<gebt_node_data> states = States(system.handle);
    CHECK(states.size() == 2u);
    if (states.size() == 2u) {
        const double motion = std::sqrt(states[1].displacement.p[0] * states[1].displacement.p[0] +
                                        states[1].displacement.p[1] * states[1].displacement.p[1] +
                                        states[1].displacement.p[2] * states[1].displacement.p[2]);
        CHECK(motion > 1.e-3);
        CHECK(std::isfinite(states[1].acceleration[2]));
        // The support node is clamped: no motion and no velocity.
        for (std::size_t c = 0; c < 3; ++c) {
            CHECK(std::abs(states[0].displacement.p[c]) <= 1.e-12);
            CHECK(std::abs(states[0].velocity[c]) <= 1.e-12);
        }
        CHECK(std::abs(states[0].displacement.p[3] - 1.) <= 1.e-12);
    }
}

// ---------------------------------------------------------------------------------------------
// Case 2: initial-condition decomposition
//
// One straight, free beam along +x with root velocity (0, 0, 0, 0, 0, omega). Every node gets
//     v0  = omega x r
//     vd0 = omega x (omega x r)   flag != 0 (v1.0 behaviour)
//     vd0 = 0                    flag == 0, because the root acceleration is zero
// with r = node reference position minus the root position (the root sits at the origin, u0 = 0, so
// r is simply the node's reference position). The values are read back through
// gebt_system_get_node_states() BEFORE the first step.
// ---------------------------------------------------------------------------------------------
constexpr std::size_t kSpinOrder = 4;
constexpr double kSpinLength = 10.;
constexpr double kSpinOmega = 2.;

struct SpinSampling {
    std::vector<gebt_node_data> nodes;
};

SpinSampling BuildSpinningBeam(bool sets_acceleration) {
    SpinSampling sampling;
    const gebt_params params = MakeParams(/*dynamic=*/true, /*dt=*/1.e-3, /*rho_inf=*/0.,
                                          /*max_iter=*/10, /*atol=*/1.e-8, /*rtol=*/1.e-6,
                                          /*retries=*/1, /*gravity_z=*/0.);
    Model model;
    if (gebt_model_create(&params, &model.handle) != GEBT_OK) return sampling;
    StraightBeam beam(kSpinLength, kSpinOrder, 0u /*Free*/, IdentityPose());
    beam.desc.root_velocity.v[5] = kSpinOmega;  // wz
    beam.desc.root_velocity_sets_acceleration = sets_acceleration ? 1u : 0u;
    if (AddStraightBeam(model.handle, beam) != GEBT_OK) return sampling;
    if (gebt_model_finalize(model.handle) != GEBT_OK) return sampling;
    System system;
    if (gebt_system_create(model.handle, &system.handle) != GEBT_OK) return sampling;
    sampling.nodes = States(system.handle);
    return sampling;
}

void RunInitialConditionModes() {
    Section("initial-condition decomposition (root_velocity_sets_acceleration)");

    const SpinSampling centripetal = BuildSpinningBeam(/*sets_acceleration=*/true);
    const SpinSampling velocity_only = BuildSpinningBeam(/*sets_acceleration=*/false);
    CHECK(centripetal.nodes.size() == kSpinOrder + 1);
    CHECK(velocity_only.nodes.size() == kSpinOrder + 1);
    if (centripetal.nodes.size() != kSpinOrder + 1 ||
        velocity_only.nodes.size() != kSpinOrder + 1) {
        return;
    }

    const double omega = kSpinOmega;
    double worst_velocity = 0.;
    double worst_centripetal = 0.;
    double worst_velocity_only = 0.;
    double tip_acceleration_difference = 0.;
    for (std::size_t node = 0; node < centripetal.nodes.size(); ++node) {
        const double x = centripetal.nodes[node].position.p[0];
        const double y = centripetal.nodes[node].position.p[1];
        // omega = (0, 0, omega): omega x r = (-omega*y, omega*x, 0),
        //                        omega x (omega x r) = (-omega^2*x, -omega^2*y, 0).
        const double velocity[3] = {-omega * y, omega * x, 0.};
        const double acceleration[3] = {-omega * omega * x, -omega * omega * y, 0.};

        for (std::size_t c = 0; c < 3; ++c) {
            worst_velocity = std::max(worst_velocity, std::abs(centripetal.nodes[node].velocity[c] -
                                                               velocity[c]));
            worst_velocity = std::max(worst_velocity, std::abs(velocity_only.nodes[node].velocity[c] -
                                                               velocity[c]));
            worst_centripetal =
                std::max(worst_centripetal,
                         std::abs(centripetal.nodes[node].acceleration[c] - acceleration[c]));
            worst_velocity_only =
                std::max(worst_velocity_only,
                         std::abs(velocity_only.nodes[node].acceleration[c]));
        }
        // The rotational part of v0 is the root angular velocity in both modes; vd0 has no angular
        // part because the root acceleration is zero.
        for (std::size_t c = 0; c < 3; ++c) {
            worst_velocity =
                std::max(worst_velocity,
                         std::abs(centripetal.nodes[node].velocity[3 + c] -
                                  (c == 2 ? omega : 0.)));
            worst_velocity_only =
                std::max(worst_velocity_only,
                         std::abs(velocity_only.nodes[node].acceleration[3 + c]));
            worst_centripetal =
                std::max(worst_centripetal,
                         std::abs(centripetal.nodes[node].acceleration[3 + c]));
        }
        if (node + 1 == centripetal.nodes.size()) {
            tip_acceleration_difference = std::abs(centripetal.nodes[node].acceleration[0] -
                                                   velocity_only.nodes[node].acceleration[0]);
        }
    }

    std::printf("  velocity field        worst error = %.3e (bound 1e-14)\n", worst_velocity);
    std::printf("  flag != 0 centripetal worst error = %.3e (bound 1e-14)\n", worst_centripetal);
    std::printf("  flag == 0 zero vd0    worst error = %.3e (bound 1e-14)\n", worst_velocity_only);
    CHECK(worst_velocity <= 1.e-14);
    CHECK(worst_centripetal <= 1.e-14);
    CHECK(worst_velocity_only <= 1.e-14);
    // The two modes must actually differ (the flag is not silently ignored): the tip sits at x = 10,
    // so the centripetal term is omega^2 * 10 = 40.
    CHECK(std::abs(tip_acceleration_difference - kSpinOmega * kSpinOmega * kSpinLength) <= 1.e-12);
    CHECK(tip_acceleration_difference > 1.);
}

// ---------------------------------------------------------------------------------------------
// Case 3: RotationControl (kind 4) driven through gebt_system_set_constraint_control
//
//   node 0  standalone base node, Fixed
//   beam    two-node beam (element_order 1) rooted at (and connected to) node 0 by the
//           RotationControl, tip free
//
// The commanded angle is an external input: the descriptor's `control` field supplies its initial
// value, and the setter replaces it between steps. The trajectory is compared against the same
// model built through the facade, and the target's relative rotation about +z must follow the
// commanded angle.
// ---------------------------------------------------------------------------------------------
constexpr double kRotationLength = 10.;
constexpr double kRotationTimeStep = 1.e-2;
constexpr int kRotationSteps = 10;

struct RotationCase {
    Model model;
    System system;
    std::size_t control_constraint{0};
    bool ok{false};
};

void MakeRotationCase(double initial_control, RotationCase& test_case) {
    test_case.ok = false;
    const gebt_params params = MakeParams(/*dynamic=*/true, kRotationTimeStep, /*rho_inf=*/0.9,
                                          /*max_iter=*/15, /*atol=*/1.e-10, /*rtol=*/1.e-8,
                                          /*retries=*/1, /*gravity_z=*/0.);
    if (gebt_model_create(&params, &test_case.model.handle) != GEBT_OK) return;

    gebt_node_input base{};
    base.x0 = IdentityPose();
    std::size_t base_id = 99u;
    if (gebt_model_add_node(test_case.model.handle, &base, &base_id) != GEBT_OK ||
        base_id != 0u) {
        return;
    }
    StraightBeam beam(kRotationLength, 1u /*element_order: 2 nodes*/, 0u /*Free*/,
                      IdentityPose());
    // The facade twin below uses the BeamBuilder defaults (GaussLobatto / Segmented / no section
    // refinement); select exactly those so the two models are identical, not merely equivalent.
    beam.desc.quadrature_rule = 1u;     // GaussLobatto
    beam.desc.quadrature_style = 0u;    // Segmented
    beam.desc.section_refinement = 0u;
    if (AddStraightBeam(test_case.model.handle, beam) != GEBT_OK) return;

    // model-level constraint 0: clamp the base node.
    gebt_constraint fixed{};
    fixed.h.struct_size = sizeof fixed;
    fixed.h.abi_version = GEBT_ABI_VERSION;
    fixed.kind = 0u;
    fixed.derive_offset = 1u;
    fixed.node_a = base_id;
    fixed.control = 0.;
    std::size_t fixed_id = 99u;
    if (gebt_model_add_constraint(test_case.model.handle, &fixed, &fixed_id) != GEBT_OK ||
        fixed_id != 0u) {
        return;
    }

    // model-level constraint 1: drive the beam root (node 1) about +z relative to the base.
    gebt_constraint rotation{};
    rotation.h.struct_size = sizeof rotation;
    rotation.h.abi_version = GEBT_ABI_VERSION;
    rotation.kind = 4u;  // RotationControl
    rotation.derive_offset = 1u;
    rotation.node_a = 0u;
    rotation.node_b = 1u;
    rotation.axis = gebt_vec3{};
    rotation.axis.v[2] = 1.;
    rotation.control = initial_control;
    std::size_t rotation_id = 99u;
    if (gebt_model_add_constraint(test_case.model.handle, &rotation, &rotation_id) != GEBT_OK ||
        rotation_id != 1u) {
        return;
    }

    if (gebt_model_finalize(test_case.model.handle) != GEBT_OK) return;
    if (gebt_model_num_nodes(test_case.model.handle) != 3u) return;
    if (gebt_system_create(test_case.model.handle, &test_case.system.handle) != GEBT_OK) return;
    test_case.control_constraint = rotation_id;
    test_case.ok = true;
}

struct RotationReference {
    api::BeamInterface beam;
    std::size_t control{0};
};

RotationReference MakeRotationReference(double initial_control) {
    api::InterfaceBuilder builder;
    builder.Solution()
        .EnableDynamicSolve()
        .SetTimeStep(kRotationTimeStep)
        .SetDampingFactor(0.9)
        .SetMaximumNonlinearIterations(15)
        .SetTolerances(1.e-10, 1.e-8)
        .SetStaticLoadRetries(1)
        .SetGravity({0., 0., 0.});
    api::NodeInput base;
    base.x0 = api::Pose{0., 0., 0., 1., 0., 0., 0.};
    builder.AddNode(base);
    AddApiStraightBeam(builder, kRotationLength, 1u, /*prescribe_root=*/false,
                       api::Pose{0., 0., 0., 1., 0., 0., 0.});
    api::BeamInterface beam = builder.Build();
    beam.AddConstraint(api::ConstraintInput::Fixed(0));
    const std::size_t control =
        beam.AddConstraint(api::ConstraintInput::RotationControl(0, 1, {0., 0., 1.}, initial_control));
    return RotationReference{std::move(beam), control};
}

// Relative rotation angle about +z of the beam root; the base node is clamped, so the target's own
// displacement rotation IS the relative rotation, and q = [cos(a/2), 0, 0, sin(a/2)] for angle a.
double RotationAboutZ(const gebt_node_data& target) {
    return 2. * std::atan2(target.displacement.p[6], target.displacement.p[3]);
}

void RunRotationControl() {
    Section("RotationControl: descriptor control field, run-time setter, error contract");

    // (a) The descriptor's initial `control` value is what the first step obeys.
    {
        RotationCase test_case;
        MakeRotationCase(0.3, test_case);
        CHECK(test_case.ok);
        if (test_case.ok) {
            RotationReference reference = MakeRotationReference(0.3);
            gebt_step_result result{};
            CHECK(StepOnce(test_case.system.handle, &result) == GEBT_OK);
            CHECK(result.converged == 1u);
            CHECK(reference.beam.Step());
            Difference difference;
            CompareStates(States(test_case.system.handle), reference.beam, difference, "initial ");
            Report("initial control = 0.3 after one step", difference, 1.e-12);
            const std::vector<gebt_node_data> states = States(test_case.system.handle);
            CHECK(states.size() == 3u);
            if (states.size() == 3u) {
                CHECK(std::abs(RotationAboutZ(states[1]) - 0.3) <= 1.e-12);
                CHECK(std::abs(states[1].displacement.p[4]) <= 1.e-12);  // qx
                CHECK(std::abs(states[1].displacement.p[5]) <= 1.e-12);  // qy
            }
        }
    }

    // (b) Ramp the angle between steps; the whole trajectory must match the facade twin and the
    // commanded angle must be followed exactly.
    {
        RotationCase test_case;
        MakeRotationCase(0., test_case);
        CHECK(test_case.ok);
        if (test_case.ok) {
            CHECK(gebt_system_set_constraint_control(test_case.system.handle,
                                                     test_case.control_constraint, 0.) == GEBT_OK);
            RotationReference reference = MakeRotationReference(0.);
            Difference difference;
            CompareStates(States(test_case.system.handle), reference.beam, difference, "initial ");
            for (int step = 1; step <= kRotationSteps; ++step) {
                const double angle =
                    kRotationTimeStep * static_cast<double>(step) * kPi / 2.;
                CHECK(gebt_system_set_constraint_control(test_case.system.handle,
                                                         test_case.control_constraint,
                                                         angle) == GEBT_OK);
                reference.beam.SetConstraintControl(reference.control, angle);

                gebt_step_result result{};
                CHECK(StepOnce(test_case.system.handle, &result) == GEBT_OK);
                CHECK(result.converged == 1u);
                CHECK(reference.beam.Step());

                const std::vector<gebt_node_data> states = States(test_case.system.handle);
                CHECK(states.size() == 3u);
                if (states.size() == 3u) {
                    CHECK(std::abs(RotationAboutZ(states[1]) - angle) <= 1.e-12);
                }
                CompareStates(states, reference.beam, difference,
                              "step " + std::to_string(step) + " ");
            }
            Report("RotationControl trajectory, 10 controlled steps", difference, 1.e-12);
            CHECK(test_case.system.handle != nullptr);
            CHECK(gebt_system_time_step_index(test_case.system.handle) ==
                  static_cast<size_t>(kRotationSteps));

            // The beam must actually respond, not just sit at the commanded root angle.
            const std::vector<gebt_node_data> states = States(test_case.system.handle);
            if (states.size() == 3u) {
                const double tip_motion =
                    std::sqrt(states[2].displacement.p[0] * states[2].displacement.p[0] +
                              states[2].displacement.p[1] * states[2].displacement.p[1] +
                              states[2].displacement.p[2] * states[2].displacement.p[2]);
                CHECK(tip_motion > 1.e-4);
            }

            // Error contract: unknown model id -> -2, valid id but wrong kind -> -2, NULL -> -3.
            CHECK(gebt_system_set_constraint_control(test_case.system.handle, 99u, 0.1) ==
                  GEBT_OUT_OF_RANGE);
            CHECK(gebt_system_set_constraint_control(test_case.system.handle, 0u /*Fixed*/, 0.1) ==
                  GEBT_OUT_OF_RANGE);
            CHECK(gebt_system_set_constraint_control(nullptr, 0u, 0.1) == GEBT_INVALID_STATE);
        }
    }

    // (c) An unknown kind (7; 5/6 are the v1.2 spherical / torque kinds) is a descriptor error,
    // rejected by add_constraint with -1.
    {
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        gebt_node_input node{};
        node.x0 = IdentityPose();
        std::size_t node_id = 99u;
        CHECK(gebt_model_add_node(model.handle, &node, &node_id) == GEBT_OK);
        gebt_constraint bad{};
        bad.h.struct_size = sizeof bad;
        bad.h.abi_version = GEBT_ABI_VERSION;
        bad.kind = 7u;
        bad.node_a = node_id;
        std::size_t id = 99u;
        CHECK(gebt_model_add_constraint(model.handle, &bad, &id) == GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(model.handle).c_str(), "kind") != nullptr);
    }
}

// ---------------------------------------------------------------------------------------------
// Case 4: the new / changed descriptors are the frozen v1.3 sizes
// ---------------------------------------------------------------------------------------------
void RunVersionAndLayout() {
    Section("v1.3 version, descriptor sizes and offsets");
    CHECK(gebt_abi_version() == GEBT_ABI_VERSION);
    CHECK(GEBT_ABI_VERSION == 0x00010003u);
    CHECK(sizeof(gebt_header) == 16);
    CHECK(sizeof(gebt_node_input) == 216);
    CHECK(sizeof(gebt_node_data) == 264);
    CHECK(sizeof(gebt_section) == 600);
    CHECK(sizeof(gebt_constraint) == 160);
    CHECK(sizeof(gebt_mass_element) == 312);
    CHECK(sizeof(gebt_spring_element) == 48);
    CHECK(sizeof(gebt_params) == 96);
    CHECK(sizeof(gebt_beam_input) == 416);  // v1.3: 384 -> 416 (explicit nodes/quadrature)
    CHECK(sizeof(gebt_step_result) == 80);

    CHECK(offsetof(gebt_beam_input, root_velocity_sets_acceleration) == 352);
    CHECK(offsetof(gebt_beam_input, ref_twist_s) == 360);
    CHECK(offsetof(gebt_beam_input, ref_twist) == 368);
    CHECK(offsetof(gebt_beam_input, n_twist) == 376);
    CHECK(offsetof(gebt_constraint, control) == 152);
    CHECK(offsetof(gebt_mass_element, node) == 16);
    CHECK(offsetof(gebt_mass_element, M_star) == 24);
    CHECK(offsetof(gebt_spring_element, node0) == 16);
    CHECK(offsetof(gebt_spring_element, node1) == 24);
    CHECK(offsetof(gebt_spring_element, stiffness) == 32);
    CHECK(offsetof(gebt_spring_element, undeformed_length) == 40);
}

// ---------------------------------------------------------------------------------------------
// Case 5: error contract of the new entry points
// ---------------------------------------------------------------------------------------------
void RunElementErrors() {
    Section("new entry points: header / node / frozen error contract");

    // NULL descriptors and out-parameters.
    {
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        std::size_t id = 99u;
        CHECK(gebt_model_add_node(model.handle, nullptr, &id) == GEBT_INVALID_ARGUMENT);
        CHECK(gebt_model_add_node(model.handle, nullptr, nullptr) == GEBT_INVALID_ARGUMENT);
        CHECK(gebt_model_add_mass_element(model.handle, nullptr) == GEBT_INVALID_ARGUMENT);
        CHECK(gebt_model_add_spring_element(model.handle, nullptr) == GEBT_INVALID_ARGUMENT);
        gebt_node_input node{};
        node.x0 = IdentityPose();
        CHECK(gebt_model_add_node(model.handle, &node, &id) == GEBT_OK);
        CHECK(id == 0u);
        CHECK(gebt_model_add_node(nullptr, &node, &id) == GEBT_INVALID_STATE);
    }

    // Malformed mass element header -> -1; the ABI version and the size are both checked.
    {
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        gebt_mass_element mass{};
        mass.node = 0u;
        CHECK(gebt_model_add_mass_element(model.handle, &mass) == GEBT_INVALID_ARGUMENT);  // h = 0
        mass.h.struct_size = sizeof mass;
        mass.h.abi_version = 0x00010000u;  // the v1.0 version
        CHECK(gebt_model_add_mass_element(model.handle, &mass) == GEBT_INVALID_ARGUMENT);
        mass.h.abi_version = GEBT_ABI_VERSION;
        mass.h.struct_size = sizeof mass - 8u;
        CHECK(gebt_model_add_mass_element(model.handle, &mass) == GEBT_INVALID_ARGUMENT);
        mass.h.struct_size = sizeof mass;
        CHECK(gebt_model_add_mass_element(model.handle, &mass) == GEBT_OK);
    }

    // An out-of-range node is reported by finalize (the facade numbers beam nodes there): -2 for a
    // mass element, -2 for a spring, -1 for a spring from a node to itself.
    {
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        gebt_node_input node{};
        node.x0 = IdentityPose();
        std::size_t id = 99u;
        CHECK(gebt_model_add_node(model.handle, &node, &id) == GEBT_OK);
        CHECK(gebt_model_add_node(model.handle, &node, &id) == GEBT_OK);
        CHECK(id == 1u);
        gebt_mass_element mass{};
        mass.h.struct_size = sizeof mass;
        mass.h.abi_version = GEBT_ABI_VERSION;
        mass.node = 5u;
        CHECK(gebt_model_add_mass_element(model.handle, &mass) == GEBT_OK);
        CHECK(gebt_model_finalize(model.handle) == GEBT_OUT_OF_RANGE);
        CHECK(!ModelError(model.handle).empty());
    }
    {
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        gebt_node_input node{};
        node.x0 = IdentityPose();
        std::size_t id = 99u;
        CHECK(gebt_model_add_node(model.handle, &node, &id) == GEBT_OK);
        CHECK(gebt_model_add_node(model.handle, &node, &id) == GEBT_OK);
        gebt_spring_element spring{};
        spring.h.struct_size = sizeof spring;
        spring.h.abi_version = GEBT_ABI_VERSION;
        spring.node0 = 1u;
        spring.node1 = 1u;
        spring.stiffness = 1.;
        spring.undeformed_length = 1.;
        CHECK(gebt_model_add_spring_element(model.handle, &spring) == GEBT_OK);
        CHECK(gebt_model_finalize(model.handle) == GEBT_INVALID_ARGUMENT);
        CHECK(!ModelError(model.handle).empty());
    }

    // Standalone node ids are final even when the node is added AFTER a beam: standalone nodes are
    // numbered first, so the id is 0 and the two beam nodes follow it.
    {
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        StraightBeam beam(1., 1u /*2 nodes*/, 0u /*Free*/, IdentityPose());
        CHECK(AddStraightBeam(model.handle, beam) == GEBT_OK);
        gebt_node_input node{};
        node.x0 = IdentityPose();
        std::size_t id = 99u;
        CHECK(gebt_model_add_node(model.handle, &node, &id) == GEBT_OK);
        CHECK(id == 0u);
        CHECK(gebt_model_finalize(model.handle) == GEBT_OK);
        CHECK(gebt_model_num_nodes(model.handle) == 3u);
    }

    // A mass element may name a BEAM node: the facade validates the element list after the beams
    // have been numbered, which is why the id is not rejected by the add call.
    {
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        gebt_node_input node{};
        node.x0 = IdentityPose();
        std::size_t id = 99u;
        CHECK(gebt_model_add_node(model.handle, &node, &id) == GEBT_OK);
        StraightBeam beam(1., 1u /*2 nodes*/, 0u /*Free*/, IdentityPose());
        CHECK(AddStraightBeam(model.handle, beam) == GEBT_OK);
        gebt_mass_element mass{};
        mass.h.struct_size = sizeof mass;
        mass.h.abi_version = GEBT_ABI_VERSION;
        mass.node = 1u;  // the beam root
        mass.M_star = MassElementMatrix();
        CHECK(gebt_model_add_mass_element(model.handle, &mass) == GEBT_OK);
        CHECK(gebt_model_finalize(model.handle) == GEBT_OK);
        CHECK(gebt_model_num_nodes(model.handle) == 3u);
    }

    // After finalize every add entry point is frozen.
    {
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        gebt_node_input node{};
        node.x0 = IdentityPose();
        std::size_t id = 99u;
        CHECK(gebt_model_add_node(model.handle, &node, &id) == GEBT_OK);
        CHECK(gebt_model_finalize(model.handle) == GEBT_OK);
        CHECK(gebt_model_add_node(model.handle, &node, &id) == GEBT_MODEL_FROZEN);
        gebt_mass_element mass{};
        mass.h.struct_size = sizeof mass;
        mass.h.abi_version = GEBT_ABI_VERSION;
        mass.node = 0u;
        CHECK(gebt_model_add_mass_element(model.handle, &mass) == GEBT_MODEL_FROZEN);
        gebt_spring_element spring{};
        spring.h.struct_size = sizeof spring;
        spring.h.abi_version = GEBT_ABI_VERSION;
        CHECK(gebt_model_add_spring_element(model.handle, &spring) == GEBT_MODEL_FROZEN);
    }
}

}  // namespace

int main() {
    RunVersionAndLayout();
    RunMassSpring();
    RunInitialConditionModes();
    RunRotationControl();
    RunElementErrors();

    if (g_failures != 0) {
        std::printf("capi elements: FAILED (%d check%s)\n", g_failures,
                    g_failures == 1 ? "" : "s");
        return EXIT_FAILURE;
    }
    std::printf("capi elements: PASS\n");
    return EXIT_SUCCESS;
}
