// Acceptance test for the C ABI v1.2 additions (include/gebt/gebt_c.h):
//
//   1. spherical joint           gebt_constraint.kind == 5 -> ConstraintInput::SphericalJoint
//                                (3 position rows; axis/offset/prescribed_*/derive_offset ignored)
//   2. revolute joint with torque kind 6 -> ConstraintInput::RevoluteJointTorque, its `control`
//                                field as the initial torque, and the run-time setter
//                                gebt_system_set_constraint_control (a plain kind-3 revolute must
//                                keep rejecting that call with -2)
//   3. reference twist           gebt_beam_input.ref_twist_s/ref_twist/n_twist ->
//                                BeamBuilder::AddRefAxisTwist (90 deg twisted beam)
//   4. structural matrix export  gebt_system_matrix_dimension and
//                                gebt_system_copy_structural_matrices (two-stage query + fill,
//                                capacity check, row-major dense n x n block)
//   5. node initial conditions   gebt_system_set_node_velocity / set_node_acceleration
//   6. version / sizes / kinds   GEBT_ABI_VERSION == 0x00010003, the frozen v1.3 sizes (v1.2
//                                sizes plus the v1.3 beam tail) and the accepted kind values
//                                (5/6 accepted, 7 rejected)
//
// The acceptance rule is the one tests/capi_elements.cpp uses: every model is ALSO built through
// the C++ facade (gebt::api) in this test, both are stepped side by side, and every node's whole
// NodeData record is compared. The C ABI is a thin shell over that same facade, so the two runs
// are expected to agree to 0.0; 1e-12 is the acceptance bound, not a number the implementation
// needs. The matrix export is compared entry by entry with the same relative bound.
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

namespace api = gebt::api;

int g_failures = 0;

void Check(bool condition, const char* expression, const char* file, int line) {
    if (!condition) {
        std::printf("  FAIL %s:%d: %s\n", file, line, expression);
        ++g_failures;
    }
}

#define CHECK(condition) Check((condition), #condition, __FILE__, __LINE__)

void Section(const char* name) { std::printf("capi v12: %s\n", name); }

constexpr double kPi = 3.14159265358979323846264338327950288;
constexpr double kLength = 10.;
constexpr double kTimeStep = 1.e-2;
constexpr double kDamping = 0.9;
constexpr double kSolveAtol = 1.e-10;
constexpr double kSolveRtol = 1.e-8;
constexpr std::size_t kSolveIterations = 15;
constexpr std::size_t kStaticRetries = 20;
constexpr double kCompareAtol = 1.e-12;  // C ABI vs facade, every case
constexpr std::size_t kSteps = 5;

// ---------------------------------------------------------------------------------------------
// RAII handle wrappers (same shape as tests/capi_elements.cpp)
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
// Case data and POD helpers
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

api::Matrix6 ApiMatrix(const gebt_matrix6& matrix) {
    api::Matrix6 out{};
    for (std::size_t row = 0; row < 6; ++row) {
        for (std::size_t col = 0; col < 6; ++col) out[row][col] = matrix.m[row][col];
    }
    return out;
}

// Solver parameters, identical on both sides of every comparison. The facade's defaults are
// spelled out here rather than relied on so the two builds cannot drift apart silently.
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
    params.gravity.v[0] = 0.;
    params.gravity.v[1] = 0.;
    params.gravity.v[2] = 0.;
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
// The two model descriptions. Every case builds the same physical model twice: once through the C
// ABI (CSpec + gebt_model_*), once through the C++ facade (FacadeSpec + InterfaceBuilder).
// ---------------------------------------------------------------------------------------------
struct CSpec {
    bool dynamic{true};
    bool with_base{false};  ///< prepend one standalone node (id 0), so the beam nodes are 1, 2, ...
    std::size_t order{1};
    std::size_t root_kind{0u};  ///< 0 = Free, 1 = Fixed
    std::size_t rule{1u};       ///< 1 = GaussLobatto
    std::size_t style{0u};      ///< 0 = Segmented
    std::size_t refinement{0u};
    std::vector<double> twist_s{};
    std::vector<double> twist{};
};

// Owns the arrays a C beam descriptor points into, so the descriptor can be handed to more than one
// call (the ordinary builders and the rejection sub-checks both use it).
struct CBeamDescriptor {
    double ref_s[2];
    double ref_pts[6];
    gebt_section sections[2];
    gebt_beam_input desc;

    explicit CBeamDescriptor(const CSpec& spec) {
        ref_s[0] = 0.;
        ref_s[1] = 1.;
        ref_pts[0] = 0.;
        ref_pts[1] = 0.;
        ref_pts[2] = 0.;
        ref_pts[3] = kLength;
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
        desc.element_order = spec.order;
        desc.quadrature_rule = spec.rule;
        desc.quadrature_style = spec.style;
        desc.section_refinement = spec.refinement;
        desc.root_kind = spec.root_kind;
        desc.root_position = IdentityPose();
        desc.root_velocity_sets_acceleration = 1u;
        desc.ref_s = ref_s;
        desc.ref_pts = ref_pts;
        desc.n_ref = 2u;
        desc.sections = sections;
        desc.n_sections = 2u;
        // v1.2: the twist distribution, in the same [0, 1] parametric stations the facade takes.
        // The arrays only have to live until gebt_model_add_beam returns (it copies them).
        desc.ref_twist_s = spec.twist_s.empty() ? nullptr : spec.twist_s.data();
        desc.ref_twist = spec.twist.empty() ? nullptr : spec.twist.data();
        desc.n_twist = spec.twist.size();
    }
};

void AddStraightBeamC(gebt_model* model, const CSpec& spec) {
    const CBeamDescriptor beam(spec);
    size_t body = 999u;
    CHECK(gebt_model_add_beam(model, &beam.desc, &body) == GEBT_OK);
    CHECK(body == 0u);
}

void BuildCModel(const CSpec& spec, Model& model) {
    const gebt_params params = MakeParams(spec.dynamic);
    CHECK(gebt_model_create(&params, &model.handle) == GEBT_OK);
    CHECK(model.handle != nullptr);
    if (spec.with_base) {
        gebt_node_input base{};
        base.x0 = IdentityPose();
        size_t id = 999u;
        CHECK(gebt_model_add_node(model.handle, &base, &id) == GEBT_OK);
        CHECK(id == 0u);  // standalone nodes are numbered first
    }
    AddStraightBeamC(model.handle, spec);
}

void Finish(Model& model, System& system) {
    CHECK(gebt_model_finalize(model.handle) == GEBT_OK);
    CHECK(gebt_system_create(model.handle, &system.handle) == GEBT_OK);
    CHECK(system.handle != nullptr);
}

struct FacadeSpec {
    bool dynamic{true};
    bool with_base{false};
    std::size_t order{1};
    bool fix_root{false};
    api::QuadratureRule rule{api::QuadratureRule::GaussLobatto};
    api::QuadratureStyle style{api::QuadratureStyle::Segmented};
    std::size_t refinement{0u};
    std::vector<std::pair<double, double>> twist{};
};

api::BeamInterface BuildFacade(const FacadeSpec& spec) {
    api::InterfaceBuilder builder;
    ConfigureSolution(builder.Solution(), spec.dynamic);
    if (spec.with_base) {
        api::NodeInput base;
        base.x0 = {0., 0., 0., 1., 0., 0., 0.};
        builder.AddNode(base);
    }
    api::BeamBuilder& beam = builder.Beam(0);
    beam.SetElementOrder(spec.order)
        .SetQuadratureRule(spec.rule)
        .SetQuadratureStyle(spec.style)
        .SetSectionRefinement(spec.refinement)
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {kLength, 0., 0.})
        .AddSection(0., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()))
        .AddSection(1., ApiMatrix(MassMatrix()), ApiMatrix(StiffnessMatrix()));
    if (spec.fix_root) {
        beam.FixRoot();
    } else {
        beam.FreeRoot();
    }
    for (const auto& [s, value] : spec.twist) beam.AddRefAxisTwist(s, value);
    return builder.Build();
}

gebt_constraint CConstraint(std::size_t kind) {
    gebt_constraint constraint{};
    constraint.h.struct_size = sizeof constraint;
    constraint.h.abi_version = GEBT_ABI_VERSION;
    constraint.kind = kind;
    constraint.derive_offset = 1u;
    return constraint;
}

std::size_t AddConstraintC(gebt_model* model, const gebt_constraint& constraint) {
    size_t id = 999u;
    CHECK(gebt_model_add_constraint(model, &constraint, &id) == GEBT_OK);
    return id;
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
};

bool Report(const std::string& label, const Difference& difference, double tolerance) {
    const bool ok = difference.worst <= tolerance;
    std::printf("  %-56s worst |C ABI - facade| = %.3e  %s\n", label.c_str(), difference.worst,
                ok ? "PASS" : "FAIL");
    if (!ok) {
        std::printf("    first worst at %s\n", difference.where.c_str());
        ++g_failures;
    }
    return ok;
}

bool ReportRelative(const std::string& label, const RelativeDifference& difference,
                    double tolerance) {
    const bool ok = difference.worst <= tolerance;
    std::printf("  %-56s worst rel |C ABI - facade| = %.3e  %s\n", label.c_str(),
                difference.worst, ok ? "PASS" : "FAIL");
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
// Case 1: spherical joint (kind 5, 3 rows)
//
//   node 0  standalone base, clamped by a Fixed constraint (6 rows)
//   nodes 1, 2  free-root two-node beam along +x
//   kind 5  SphericalJoint(node_a = 0, node_b = 1): keeps the POSITIONS together, rotations free
//
// The C descriptor deliberately carries a bogus offset/axis/derive_offset = 0 and non-zero
// prescribed fields: kind 5 must ignore every one of them (its core overload has no offset
// argument and always derives X0), so the run must match the facade twin built with the
// ConstraintInput::SphericalJoint factory. A second C model without the joint proves the row
// count increase is exactly 3.
// ---------------------------------------------------------------------------------------------
bool RunSphericalJoint() {
    Section("case 1: spherical joint (kind 5, 3 rows) vs ConstraintInput::SphericalJoint");

    CSpec spec;
    spec.with_base = true;
    spec.order = 1;

    // (a) The model WITH the joint.
    Model model_with;
    System system_with;
    BuildCModel(spec, model_with);
    {
        gebt_constraint fixed = CConstraint(0u);
        fixed.node_a = 0u;
        CHECK(AddConstraintC(model_with.handle, fixed) == 0u);
    }
    {
        gebt_constraint joint = CConstraint(5u);
        joint.node_a = 0u;  // base
        joint.node_b = 1u;  // target
        // Everything below is documented as IGNORED for kind 5; setting it to bogus values is how
        // this test proves the implementation really ignores it.
        joint.derive_offset = 0u;
        joint.offset.v[0] = 7.;
        joint.offset.v[1] = -3.;
        joint.offset.v[2] = 2.;
        joint.axis.v[0] = 0.;
        joint.axis.v[1] = 1.;
        joint.axis.v[2] = 0.;
        joint.prescribed_u.v[0] = 1.;
        joint.prescribed_q[0] = 0.;
        joint.prescribed_q[1] = 1.;
        joint.control = 123.;
        CHECK(AddConstraintC(model_with.handle, joint) == 1u);
    }
    Finish(model_with, system_with);
    CHECK(gebt_system_num_nodes(system_with.handle) == 3u);
    CHECK(gebt_system_num_constraint_rows(system_with.handle) == 9u);  // 6 Fixed + 3

    // (b) The same model WITHOUT the spherical joint: exactly 3 rows fewer.
    Model model_without;
    System system_without;
    BuildCModel(spec, model_without);
    {
        gebt_constraint fixed = CConstraint(0u);
        fixed.node_a = 0u;
        CHECK(AddConstraintC(model_without.handle, fixed) == 0u);
    }
    Finish(model_without, system_without);
    CHECK(gebt_system_num_constraint_rows(system_without.handle) == 6u);
    CHECK(gebt_system_num_constraint_rows(system_with.handle) -
              gebt_system_num_constraint_rows(system_without.handle) ==
          3u);

    // (c) The C++ facade twin.
    FacadeSpec facade_spec;
    facade_spec.with_base = true;
    facade_spec.order = 1;
    api::BeamInterface facade = BuildFacade(facade_spec);
    CHECK(facade.NumNodes() == 3u);
    CHECK(facade.NumBodies() == 1u);
    (void)facade.AddConstraint(api::ConstraintInput::Fixed(0));
    const std::size_t facade_joint =
        facade.AddConstraint(api::ConstraintInput::SphericalJoint(0, 1));
    CHECK(facade_joint == 1u);
    CHECK(facade.NumConstraintDofs() == 9u);
    CHECK(facade.GetConstraintLoads(facade_joint).size() == 3u);

    // (d) The same transverse tip load, then five dynamic steps side by side.
    const double load[6] = {0., 0., 25., 0., 0., 0.};
    CHECK(gebt_system_set_node_load(system_with.handle, 2u, load) == GEBT_OK);
    facade.SetNodeLoad(facade.TipNode(), api::Vector6{0., 0., 25., 0., 0., 0.});

    Difference worst;
    for (std::size_t step = 1; step <= kSteps; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(system_with.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
        CHECK(facade.Step());
        CompareStates(States(system_with.handle), facade, worst);
    }
    Report("spherical joint trajectory", worst, kCompareAtol);
    CHECK(gebt_system_time_step_index(system_with.handle) == kSteps);
    CHECK(facade.TimeStepIndex() == kSteps);

    // The ball joint must actually swing: the tip moves away from the reference line.
    const gebt_node_data tip = States(system_with.handle).back();
    const double tip_motion = std::sqrt(tip.displacement.p[0] * tip.displacement.p[0] +
                                        tip.displacement.p[1] * tip.displacement.p[1] +
                                        tip.displacement.p[2] * tip.displacement.p[2]);
    std::printf("  tip displacement after %zu steps = %.6e\n", kSteps, tip_motion);
    CHECK(tip_motion > 1.e-6);
    return true;
}

// ---------------------------------------------------------------------------------------------
// Case 2: RevoluteJointTorque (kind 6, 5 rows + a torque read from `control`)
//
// A clamped base node hinged to the beam root about +z. The torque is ramped through
// gebt_system_set_constraint_control between steps, so the run only matches the facade twin if the
// C ABI forwarded the control slot correctly. The same model built with a plain kind-3 revolute
// must keep rejecting that setter with -2.
// ---------------------------------------------------------------------------------------------
api::BeamInterface BuildTorqueFacade(double initial_torque, std::size_t* joint) {
    FacadeSpec spec;
    spec.with_base = true;
    spec.order = 1;
    api::BeamInterface facade = BuildFacade(spec);
    (void)facade.AddConstraint(api::ConstraintInput::Fixed(0));
    *joint = facade.AddConstraint(
        api::ConstraintInput::RevoluteJointTorque(0, 1, {0., 0., 1.}, initial_torque));
    return facade;
}

void BuildTorqueCModel(double initial_torque, Model& model, System& system, std::size_t* joint) {
    CSpec spec;
    spec.with_base = true;
    spec.order = 1;
    BuildCModel(spec, model);
    {
        gebt_constraint fixed = CConstraint(0u);
        fixed.node_a = 0u;
        CHECK(AddConstraintC(model.handle, fixed) == 0u);
    }
    {
        gebt_constraint torque = CConstraint(6u);
        torque.node_a = 0u;
        torque.node_b = 1u;
        torque.axis.v[2] = 1.;
        torque.control = initial_torque;  // initial value, as the header documents
        *joint = AddConstraintC(model.handle, torque);
    }
    Finish(model, system);
}

bool RunRevoluteJointTorque() {
    Section("case 2: RevoluteJointTorque (kind 6, 5 rows + torque control)");

    std::size_t c_joint = 999u;
    Model model;
    System system;
    BuildTorqueCModel(0., model, system, &c_joint);
    CHECK(c_joint == 1u);
    CHECK(gebt_system_num_nodes(system.handle) == 3u);
    CHECK(gebt_system_num_constraint_rows(system.handle) == 11u);  // 6 Fixed + 5

    std::size_t facade_joint = 0u;
    api::BeamInterface facade = BuildTorqueFacade(0., &facade_joint);
    CHECK(facade_joint == 1u);
    CHECK(facade.NumConstraintDofs() == 11u);
    CHECK(facade.GetConstraintLoads(facade_joint).size() == 5u);

    const double load[6] = {0., 5., 0., 0., 0., 0.};
    CHECK(gebt_system_set_node_load(system.handle, 2u, load) == GEBT_OK);
    facade.SetNodeLoad(facade.TipNode(), api::Vector6{0., 5., 0., 0., 0., 0.});

    Difference worst;
    for (std::size_t step = 1; step <= kSteps; ++step) {
        const double torque = 40. * static_cast<double>(step);
        // The run-time control path under test: a forward-only initial value, or a dangling
        // control slot, would make the two trajectories diverge here.
        CHECK(gebt_system_set_constraint_control(system.handle, c_joint, torque) == GEBT_OK);
        facade.SetConstraintControl(facade_joint, torque);

        gebt_step_result result{};
        CHECK(StepOnce(system.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
        CHECK(facade.Step());
        CompareStates(States(system.handle), facade, worst);
    }
    Report("revolute torque trajectory", worst, kCompareAtol);

    // The torque must have physically driven the hinge: the base is clamped, so node 1's relative
    // rotation IS the hinge rotation, and a +z revolute joint leaves only the z component free.
    const gebt_node_data target = States(system.handle)[1];
    std::printf("  hinge rotation quaternion after %zu steps = [%.3e, %.3e, %.3e]\n", kSteps,
                target.displacement.p[4], target.displacement.p[5], target.displacement.p[6]);
    CHECK(std::abs(target.displacement.p[4]) < 1.e-8);  // qx: locked by the hinge
    CHECK(std::abs(target.displacement.p[5]) < 1.e-8);  // qy: locked by the hinge
    CHECK(std::abs(target.displacement.p[6]) > 1.e-6);  // qz: driven by the torque

    // Initial torque stored in the descriptor (not only set at run time) is honoured: a one-step
    // run with control = 25 in BOTH builds must still agree.
    {
        std::size_t initial_c_joint = 999u;
        Model initial_model;
        System initial_system;
        BuildTorqueCModel(25., initial_model, initial_system, &initial_c_joint);
        std::size_t initial_facade_joint = 0u;
        api::BeamInterface initial_facade = BuildTorqueFacade(25., &initial_facade_joint);
        CHECK(gebt_system_set_node_load(initial_system.handle, 2u, load) == GEBT_OK);
        initial_facade.SetNodeLoad(initial_facade.TipNode(), api::Vector6{0., 5., 0., 0., 0., 0.});
        gebt_step_result initial_result{};
        CHECK(StepOnce(initial_system.handle, &initial_result) == GEBT_OK);
        CHECK(initial_result.converged == 1u);
        CHECK(initial_facade.Step());
        Difference initial_difference;
        CompareStates(States(initial_system.handle), initial_facade, initial_difference);
        Report("initial torque field of the kind-6 descriptor", initial_difference, kCompareAtol);
    }

    // A plain kind-3 revolute joint has no control slot and must stay rejected with -2.
    {
        CSpec spec;
        spec.with_base = true;
        spec.order = 1;
        Model plain_model;
        System plain_system;
        BuildCModel(spec, plain_model);
        {
            gebt_constraint fixed = CConstraint(0u);
            fixed.node_a = 0u;
            CHECK(AddConstraintC(plain_model.handle, fixed) == 0u);
        }
        {
            gebt_constraint plain = CConstraint(3u);
            plain.node_a = 0u;
            plain.node_b = 1u;
            plain.axis.v[2] = 1.;
            CHECK(AddConstraintC(plain_model.handle, plain) == 1u);
        }
        Finish(plain_model, plain_system);
        CHECK(gebt_system_num_constraint_rows(plain_system.handle) == 11u);
        CHECK(gebt_system_set_constraint_control(plain_system.handle, 1u, 1.) ==
              GEBT_OUT_OF_RANGE);
        CHECK(!SystemError(plain_system.handle).empty());
        CHECK(gebt_system_set_constraint_control(plain_system.handle, 99u, 1.) ==
              GEBT_OUT_OF_RANGE);
        // ... while the kind-6 system keeps accepting it.
        CHECK(gebt_system_set_constraint_control(system.handle, c_joint, 0.) == GEBT_OK);
    }
    return true;
}

// ---------------------------------------------------------------------------------------------
// Case 3: reference twist through ref_twist_s/ref_twist/n_twist
//
// A uniform 90 deg twist about the beam tangent is applied to the SECTION matrices by the facade
// (R C R^T at every refined section), so the C ABI's only job is to hand the arrays to
// BeamBuilder::AddRefAxisTwist in order. The facade twin below is the api_v12 twisted-beam case;
// if the C layer dropped the twist the two runs would disagree by the compliance change between
// the two bending axes (a factor of ~3.5 here), far above the tolerance.
//
// STATIC, like the upstream twisted-bending reference: the comparison is of the converged
// equilibrium, with no initial-condition noise in it.
// ---------------------------------------------------------------------------------------------
constexpr std::size_t kTwistOrder = 5;       // 6 nodes
constexpr std::size_t kTwistRefinement = 5;  // 6-point Gauss-Legendre over the whole beam

bool RunReferenceTwist() {
    Section("case 3: reference twist (ref_twist_s/ref_twist) vs AddRefAxisTwist");
    const double quarter_turn = 0.5 * kPi;

    // C ABI model: 90 deg twist on both ends (a constant twist distribution).
    CSpec twisted;
    twisted.dynamic = false;
    twisted.order = kTwistOrder;
    twisted.root_kind = 1u;  // Fixed
    twisted.rule = 0u;       // GaussLegendre
    twisted.style = 1u;      // WholeBeam
    twisted.refinement = kTwistRefinement;
    twisted.twist_s = {0., 1.};
    twisted.twist = {quarter_turn, quarter_turn};
    Model twisted_model;
    System twisted_system;
    BuildCModel(twisted, twisted_model);
    Finish(twisted_model, twisted_system);
    CHECK(gebt_model_num_nodes(twisted_model.handle) == kTwistOrder + 1);
    CHECK(gebt_system_num_constraint_rows(twisted_system.handle) == 6u);

    // Facade twin: the same beam, with the same twist through AddRefAxisTwist.
    FacadeSpec facade_spec;
    facade_spec.dynamic = false;
    facade_spec.order = kTwistOrder;
    facade_spec.fix_root = true;
    facade_spec.rule = api::QuadratureRule::GaussLegendre;
    facade_spec.style = api::QuadratureStyle::WholeBeam;
    facade_spec.refinement = kTwistRefinement;
    facade_spec.twist = {{0., quarter_turn}, {1., quarter_turn}};
    api::BeamInterface facade = BuildFacade(facade_spec);
    CHECK(facade.NumNodes() == kTwistOrder + 1);
    CHECK(facade.NumConstraintDofs() == 6u);

    const double load[6] = {0., 20., 0., 0., 0., 0.};
    CHECK(gebt_system_set_node_load(twisted_system.handle, kTwistOrder, load) == GEBT_OK);
    facade.SetNodeLoad(facade.TipNode(), api::Vector6{0., 20., 0., 0., 0., 0.});

    Difference worst;
    for (std::size_t step = 1; step <= 3; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(twisted_system.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
        CHECK(facade.Step());
        CompareStates(States(twisted_system.handle), facade, worst);
    }
    Report("reference-twist equilibrium", worst, kCompareAtol);

    // The twist must change the answer: the SAME C model without the twist arrays is much stiffer
    // in the loaded direction (a quarter turn swaps the two bending stiffnesses). If the twist
    // arrays were silently ignored, its response would equal the twisted one.
    CSpec untwisted = twisted;
    untwisted.twist_s.clear();
    untwisted.twist.clear();
    Model untwisted_model;
    System untwisted_system;
    BuildCModel(untwisted, untwisted_model);
    Finish(untwisted_model, untwisted_system);
    CHECK(gebt_system_set_node_load(untwisted_system.handle, kTwistOrder, load) == GEBT_OK);
    for (std::size_t step = 1; step <= 3; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(untwisted_system.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
    }
    const double twisted_tip = States(twisted_system.handle).back().displacement.p[1];
    const double untwisted_tip = States(untwisted_system.handle).back().displacement.p[1];
    std::printf("  tip uy: 90 deg twisted = %.6e, untwisted = %.6e\n", twisted_tip, untwisted_tip);
    CHECK(std::abs(twisted_tip - untwisted_tip) > 1.e-3);

    // ---- descriptor validation --------------------------------------------------------------
    // The C layer checks only that the two arrays are present when n_twist > 0; the station values
    // themselves are the facade's job and therefore surface at finalize, not at add_beam.
    {
        Model invalid;
        CHECK(gebt_model_create(nullptr, &invalid.handle) == GEBT_OK);
        const CSpec valid = twisted;  // valid stations, so only the pointer check can reject

        CBeamDescriptor missing_stations(valid);
        missing_stations.desc.ref_twist_s = nullptr;
        size_t body = 999u;
        CHECK(gebt_model_add_beam(invalid.handle, &missing_stations.desc, &body) ==
              GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(invalid.handle).c_str(), "ref_twist_s") != nullptr);
        CHECK(body == 0u);

        CBeamDescriptor missing_twist(valid);
        missing_twist.desc.ref_twist = nullptr;
        CHECK(gebt_model_add_beam(invalid.handle, &missing_twist.desc, &body) ==
              GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(invalid.handle).c_str(), "ref_twist") != nullptr);

        // A station outside [0, 1] passes add_beam (this layer does not inspect the values) and is
        // reported by finalize, which is where the facade builds and validates the beam.
        CSpec bad_stations = twisted;
        bad_stations.twist_s = {0., 1.5};
        CBeamDescriptor bad(bad_stations);
        CHECK(gebt_model_add_beam(invalid.handle, &bad.desc, &body) == GEBT_OK);
        CHECK(gebt_model_finalize(invalid.handle) == GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(invalid.handle).c_str(), "twist") != nullptr);
    }
    return true;
}

// ---------------------------------------------------------------------------------------------
// Case 4: structural matrix export
//
// A clamped 5-node beam is stepped three times under a tip load, so the exported stiffness is the
// tangent at a deformed state. The C ABI matrices must equal the facade's GetMassMatrix /
// GetStiffnessMatrix / GetDampingMatrix entry by entry. Dimensions: n = n_system_dofs = 30 for
// the 5-node beam (6 * NumNodes), NOT including the 6 constraint rows.
// ---------------------------------------------------------------------------------------------
bool RunStructuralMatrices() {
    Section("case 4: structural matrix export (dimension + copy)");

    CSpec spec;
    spec.dynamic = true;
    spec.order = 4;
    spec.root_kind = 1u;  // Fixed
    spec.rule = 0u;       // GaussLegendre
    spec.style = 1u;      // WholeBeam
    spec.refinement = 4;
    Model model;
    System system;
    BuildCModel(spec, model);
    Finish(model, system);
    CHECK(gebt_system_num_nodes(system.handle) == 5u);
    CHECK(gebt_system_num_constraint_rows(system.handle) == 6u);

    FacadeSpec facade_spec;
    facade_spec.dynamic = true;
    facade_spec.order = 4;
    facade_spec.fix_root = true;
    facade_spec.rule = api::QuadratureRule::GaussLegendre;
    facade_spec.style = api::QuadratureStyle::WholeBeam;
    facade_spec.refinement = 4;
    api::BeamInterface facade = BuildFacade(facade_spec);

    const double load[6] = {0., 0., 10., 0., 0., 0.};
    CHECK(gebt_system_set_node_load(system.handle, 4u, load) == GEBT_OK);
    facade.SetNodeLoad(facade.TipNode(), api::Vector6{0., 0., 10., 0., 0., 0.});
    for (std::size_t step = 1; step <= 3; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(system.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
        CHECK(facade.Step());
    }
    // Both models must still be the same state before their matrices are compared.
    Difference state_difference;
    CompareStates(States(system.handle), facade, state_difference);
    Report("pre-export state", state_difference, kCompareAtol);

    // ---- dimension -------------------------------------------------------------------------
    const std::size_t dimension = gebt_system_matrix_dimension(system.handle);
    CHECK(dimension == 6u * gebt_system_num_nodes(system.handle));
    CHECK(dimension == 6u * facade.NumNodes());
    CHECK(dimension == 30u);
    const api::DenseMatrix facade_mass = facade.GetMassMatrix();
    const api::DenseMatrix facade_stiffness = facade.GetStiffnessMatrix();
    const api::DenseMatrix facade_damping = facade.GetDampingMatrix();
    CHECK(facade_mass.rows == dimension);
    CHECK(facade_stiffness.rows == dimension);
    CHECK(facade_damping.rows == dimension);
    std::printf("  n_system_dofs = %zu (constraint rows = %zu are NOT part of the export)\n",
                dimension, gebt_system_num_constraint_rows(system.handle));

    // ---- two-stage query -------------------------------------------------------------------
    {
        size_t queried = 0u;
        CHECK(gebt_system_copy_structural_matrices(system.handle, nullptr, nullptr, nullptr, 0u,
                                                   &queried) == GEBT_OK);
        CHECK(queried == dimension);
        // The query ignores capacity_each: nothing is written, so it cannot be "too small".
        queried = 0u;
        CHECK(gebt_system_copy_structural_matrices(system.handle, nullptr, nullptr, nullptr, 3u,
                                                   &queried) == GEBT_OK);
        CHECK(queried == dimension);
        // Matrix dimension on a NULL/invalid handle is 0, not a crash.
        CHECK(gebt_system_matrix_dimension(nullptr) == 0u);
    }

    // ---- capacity rule: each buffer needs n * n doubles -------------------------------------
    const std::size_t entries = dimension * dimension;
    {
        const double sentinel = -12345.;
        std::vector<double> mass(entries - 1, sentinel);
        std::vector<double> stiffness(entries - 1, sentinel);
        std::vector<double> damping(entries - 1, sentinel);
        size_t needed = 0u;
        CHECK(gebt_system_copy_structural_matrices(system.handle, mass.data(), stiffness.data(),
                                                   damping.data(), entries - 1, &needed) ==
              GEBT_SIZE_MISMATCH);
        CHECK(needed == dimension);  // *n holds the DIMENSION; the capacity needed is n*n
        CHECK(mass[0] == sentinel);  // nothing was written on the short-buffer path
        CHECK(stiffness[0] == sentinel);
        CHECK(damping[0] == sentinel);
        // A partial buffer triple is a caller error, not a query.
        CHECK(gebt_system_copy_structural_matrices(system.handle, mass.data(), nullptr, nullptr,
                                                   entries, &needed) == GEBT_INVALID_ARGUMENT);
        CHECK(gebt_system_copy_structural_matrices(system.handle, nullptr, nullptr, nullptr, 0u,
                                                   nullptr) == GEBT_INVALID_ARGUMENT);
    }

    // ---- fill and compare with the facade ---------------------------------------------------
    {
        std::vector<double> mass(entries, 0.);
        std::vector<double> stiffness(entries, 0.);
        std::vector<double> damping(entries, 0.);
        size_t needed = 0u;
        CHECK(gebt_system_copy_structural_matrices(system.handle, mass.data(), stiffness.data(),
                                                   damping.data(), entries, &needed) == GEBT_OK);
        CHECK(needed == dimension);

        const auto compare = [dimension](const std::string& label, const std::vector<double>& got,
                                         const api::DenseMatrix& want) {
            CHECK(want.rows == dimension);
            CHECK(want.cols == dimension);
            CHECK(want.values.size() == dimension * dimension);
            RelativeDifference difference;
            for (std::size_t row = 0; row < dimension; ++row) {
                for (std::size_t col = 0; col < dimension; ++col) {
                    difference.Check(got[(row * dimension) + col],
                                     want.values[(row * dimension) + col],
                                     label + "[" + std::to_string(row) + "][" +
                                         std::to_string(col) + "]");
                }
            }
            return ReportRelative(label, difference, 1.e-12);
        };
        compare("mass matrix", mass, facade_mass);
        compare("stiffness matrix", stiffness, facade_stiffness);
        compare("damping matrix", damping, facade_damping);
    }
    return true;
}

// ---------------------------------------------------------------------------------------------
// Case 5: per-node initial velocity / acceleration
//
// The C setters write the CURRENT solver state, exactly like the facade's SetNodeVelocity /
// SetNodeAcceleration. The facade twin is built from the same C ABI-visible model, given the same
// values, and both are compared before the first step and after every step.
// ---------------------------------------------------------------------------------------------
constexpr std::size_t kInitialOrder = 2;  // 3 nodes

api::Vector6 NodeVelocity(std::size_t node) {
    const auto x = static_cast<double>(node);
    return {0.10 * (x + 1.), -0.05 * x, 0.02, 0.01, 0.20 - (0.05 * x), 0.03};
}

api::Vector6 NodeAcceleration(std::size_t node) {
    const auto x = static_cast<double>(node);
    return {-0.50 * (x + 1.), 0.10, 0.25, 0.02 * x, -0.10, 0.05};
}

bool RunNodeInitialConditions() {
    Section("case 5: set_node_velocity / set_node_acceleration");

    CSpec spec;
    spec.dynamic = true;
    spec.order = kInitialOrder;
    spec.root_kind = 1u;  // Fixed root
    Model model;
    System system;
    BuildCModel(spec, model);
    Finish(model, system);
    CHECK(gebt_system_num_nodes(system.handle) == kInitialOrder + 1);
    CHECK(gebt_system_num_constraint_rows(system.handle) == 6u);

    FacadeSpec facade_spec;
    facade_spec.dynamic = true;
    facade_spec.order = kInitialOrder;
    facade_spec.fix_root = true;
    api::BeamInterface facade = BuildFacade(facade_spec);
    CHECK(facade.NumNodes() == kInitialOrder + 1);

    // The same field on both sides: the clamped root stays at zero, the two free nodes are driven.
    for (std::size_t node = 0; node < kInitialOrder + 1; ++node) {
        const api::Vector6 velocity = node == 0 ? api::Vector6{} : NodeVelocity(node);
        const api::Vector6 acceleration = node == 0 ? api::Vector6{} : NodeAcceleration(node);
        const double v[6] = {velocity[0], velocity[1], velocity[2],
                             velocity[3], velocity[4], velocity[5]};
        const double vd[6] = {acceleration[0], acceleration[1], acceleration[2],
                              acceleration[3], acceleration[4], acceleration[5]};
        CHECK(gebt_system_set_node_velocity(system.handle, node, v) == GEBT_OK);
        CHECK(gebt_system_set_node_acceleration(system.handle, node, vd) == GEBT_OK);
        facade.SetNodeVelocity(node, velocity);
        facade.SetNodeAcceleration(node, acceleration);
    }

    // Error contract: an out-of-range node is -2, a NULL vector is -1.
    {
        const double zero[6] = {0., 0., 0., 0., 0., 0.};
        CHECK(gebt_system_set_node_velocity(system.handle, kInitialOrder + 1, zero) ==
              GEBT_OUT_OF_RANGE);
        CHECK(gebt_system_set_node_acceleration(system.handle, kInitialOrder + 1, zero) ==
              GEBT_OUT_OF_RANGE);
        CHECK(gebt_system_set_node_velocity(system.handle, 0u, nullptr) ==
              GEBT_INVALID_ARGUMENT);
        CHECK(gebt_system_set_node_acceleration(system.handle, 0u, nullptr) ==
              GEBT_INVALID_ARGUMENT);
    }

    // The values are visible through the ordinary node view immediately.
    {
        const std::vector<gebt_node_data> states = States(system.handle);
        for (std::size_t node = 0; node < states.size(); ++node) {
            const api::Vector6 velocity = node == 0 ? api::Vector6{} : NodeVelocity(node);
            const api::Vector6 acceleration = node == 0 ? api::Vector6{} : NodeAcceleration(node);
            for (std::size_t c = 0; c < 6; ++c) {
                CHECK(states[node].velocity[c] == velocity[c]);
                CHECK(states[node].acceleration[c] == acceleration[c]);
            }
        }
    }

    // Identical initial states, then identical trajectories under a tip load.
    Difference worst;
    CompareStates(States(system.handle), facade, worst);
    Report("initial v/vd state", worst, kCompareAtol);

    const double load[6] = {0., 20., 0., 0., 0., 0.};
    CHECK(gebt_system_set_node_load(system.handle, kInitialOrder, load) == GEBT_OK);
    facade.SetNodeLoad(facade.TipNode(), api::Vector6{0., 20., 0., 0., 0., 0.});
    Difference trajectory;
    for (std::size_t step = 1; step <= kSteps; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(system.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
        CHECK(facade.Step());
        CompareStates(States(system.handle), facade, trajectory);
    }
    Report("initial-condition trajectory", trajectory, kCompareAtol);

    // SaveState/RestoreState covers the values written through the C setters (they live in the
    // State, not in the model).
    CHECK(gebt_system_save(system.handle) == GEBT_OK);
    const std::vector<gebt_node_data> saved = States(system.handle);
    {
        const double zero[6] = {0., 0., 0., 0., 0., 0.};
        CHECK(gebt_system_set_node_velocity(system.handle, 1u, zero) == GEBT_OK);
        CHECK(gebt_system_set_node_acceleration(system.handle, 1u, zero) == GEBT_OK);
    }
    CHECK(gebt_system_restore(system.handle) == GEBT_OK);
    {
        const std::vector<gebt_node_data> restored = States(system.handle);
        bool identical = restored.size() == saved.size();
        for (std::size_t node = 0; identical && node < restored.size(); ++node) {
            identical = std::memcmp(&restored[node], &saved[node], sizeof(gebt_node_data)) == 0;
        }
        CHECK(identical);
    }
    return true;
}

// ---------------------------------------------------------------------------------------------
// Case 6: version, frozen sizes and the accepted constraint kinds
// ---------------------------------------------------------------------------------------------
void RunVersionSizesAndKinds() {
    Section("case 6: version, v1.3 sizes, kind values");
    CHECK(gebt_abi_version() == GEBT_ABI_VERSION);
    CHECK(GEBT_ABI_VERSION == 0x00010003u);

    // Frozen sizes (64-bit size_t only; the header pins the same numbers with _Static_assert).
    CHECK(sizeof(gebt_header) == 16);
    CHECK(sizeof(gebt_vec3) == 24);
    CHECK(sizeof(gebt_vec6) == 48);
    CHECK(sizeof(gebt_pose) == 56);
    CHECK(sizeof(gebt_matrix6) == 288);
    CHECK(sizeof(gebt_node_input) == 216);
    CHECK(sizeof(gebt_node_data) == 264);
    CHECK(sizeof(gebt_node_loads) == 48);
    CHECK(sizeof(gebt_section) == 600);
    CHECK(sizeof(gebt_constraint) == 160);  // v1.2 kind 5/6 did NOT change the layout
    CHECK(sizeof(gebt_mass_element) == 312);
    CHECK(sizeof(gebt_spring_element) == 48);
    CHECK(sizeof(gebt_params) == 96);
    CHECK(sizeof(gebt_beam_input) == 416);  // v1.3: 384 -> 416 (explicit nodes/quadrature)
    CHECK(sizeof(gebt_step_result) == 80);

    // v1.2 tail fields of the beam descriptor.
    CHECK(offsetof(gebt_beam_input, root_velocity_sets_acceleration) == 352);
    CHECK(offsetof(gebt_beam_input, ref_twist_s) == 360);
    CHECK(offsetof(gebt_beam_input, ref_twist) == 368);
    CHECK(offsetof(gebt_beam_input, n_twist) == 376);
    CHECK(offsetof(gebt_constraint, kind) == 16);
    CHECK(offsetof(gebt_constraint, control) == 152);
    CHECK(offsetof(gebt_node_data, loads) == 216);
    CHECK(offsetof(gebt_section, stiffness) == 312);

    // Kind values: 5 (SphericalJoint) and 6 (RevoluteJointTorque) are accepted; 7 is rejected with
    // -1 and a message naming the field. This model is never finalized: add_constraint validates
    // the descriptor on the spot.
    Model model;
    CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
    {
        gebt_node_input node{};
        node.x0 = IdentityPose();
        size_t node_id = 999u;
        CHECK(gebt_model_add_node(model.handle, &node, &node_id) == GEBT_OK);
        CHECK(node_id == 0u);

        std::size_t next_id = 0u;  // model-level constraint ids are assigned in add order
        const auto accepted = [&](std::size_t kind) {
            gebt_constraint constraint = CConstraint(kind);
            constraint.node_a = node_id;
            constraint.node_b = node_id;
            size_t id = 999u;
            const bool ok =
                gebt_model_add_constraint(model.handle, &constraint, &id) == GEBT_OK &&
                id == next_id;
            ++next_id;
            return ok;
        };
        CHECK(accepted(5u));
        CHECK(accepted(6u));

        gebt_constraint rejected = CConstraint(7u);
        rejected.node_a = node_id;
        size_t id = 999u;
        CHECK(gebt_model_add_constraint(model.handle, &rejected, &id) == GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(model.handle).c_str(), "kind") != nullptr);
    }
}

}  // namespace

int main() {
    std::printf(
        "capi v1.2 acceptance: spherical joint, revolute torque, reference twist, structural "
        "matrices, node initial conditions\n");
    RunSphericalJoint();
    RunRevoluteJointTorque();
    RunReferenceTwist();
    RunStructuralMatrices();
    RunNodeInitialConditions();
    RunVersionSizesAndKinds();

    if (g_failures != 0) {
        std::printf("capi v1.2: FAILED (%d check%s)\n", g_failures,
                    g_failures == 1 ? "" : "s");
        return EXIT_FAILURE;
    }
    std::printf("capi v1.2: PASS\n");
    return EXIT_SUCCESS;
}
