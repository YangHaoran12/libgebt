// Acceptance test 2 for the C ABI: error codes, handle/lifetime semantics and multi-system
// behaviour, all through include/gebt/gebt_c.h only.
//
// Covered here (the single-beam golden test covers the Fixed root + dynamic trajectory):
//   * GEBT_ABI_VERSION and the frozen struct sizes declared next to the header;
//   * the exception -> status-code mapping (invalid_argument -1, out_of_range -2, runtime_error
//     -3, buffer -4, frozen -8, NULL handle -3) and a non-empty last_error for each;
//   * last_error two-stage query, truncation, and "a successful call clears the message";
//   * model freeze: add_beam / add_constraint / set_params after finalize return -8;
//   * node-load and node-state bulk calls, including stride validation and the AoS stride rule;
//   * non-convergence is NOT an error (GEBT_OK + converged == 0);
//   * two systems created from one model: different loads, bitwise-independent results;
//   * save -> mutate -> restore round-trips bit for bit;
//   * all four constraint kinds through the C ABI: Fixed (static solve here), Prescribed updated
//     every step through gebt_system_set_prescribed, RigidJoint and RevoluteJoint in a 4-beam
//     model that has to converge;
//   * the C header is included normally (outside any extern "C" block) and the C11 compile check
//     exists as a separate ctest entry (capi_header_c11).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "gebt/gebt_c.h"

namespace {

int g_failures = 0;

void Check(bool condition, const char* expression, const char* file, int line) {
    if (!condition) {
        std::printf("  FAIL %s:%d: %s\n", file, line, expression);
        ++g_failures;
    }
}

#define CHECK(condition) Check((condition), #condition, __FILE__, __LINE__)

void Section(const char* name) { std::printf("capi contract: %s\n", name); }

// ---------------------------------------------------------------------------------------------
// Small RAII wrappers so an early return cannot leak a handle.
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
// Constant case data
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

gebt_params MakeParams(bool dynamic) {
    gebt_params params{};
    params.h.struct_size = sizeof params;
    params.h.abi_version = GEBT_ABI_VERSION;
    params.dynamic = dynamic ? 1u : 0u;
    params.dt = 0.005;
    params.rho_inf = 0.;
    params.max_iter = 15;
    params.atol = 1e-8;
    params.rtol = 1e-6;
    params.static_load_retries = 20;
    return params;
}

// A straight two-keypoint, two-section beam whose descriptor points into its own storage.
struct StraightBeam {
    double ref_s[2];
    double ref_pts[6];
    gebt_section sections[2];
    gebt_beam_input desc;

    StraightBeam(double length, size_t order, size_t root_kind, const gebt_pose& position) {
        ref_s[0] = 0.;
        ref_s[1] = 1.;
        ref_pts[0] = 0.;
        ref_pts[1] = 0.;
        ref_pts[2] = 0.;
        ref_pts[3] = length;
        ref_pts[4] = 0.;
        ref_pts[5] = 0.;
        for (int i = 0; i < 2; ++i) {
            sections[i].h.struct_size = sizeof(gebt_section);
            sections[i].h.abi_version = GEBT_ABI_VERSION;
            sections[i].s = static_cast<double>(i);
            sections[i].mass = MassMatrix();
            sections[i].stiffness = StiffnessMatrix();
        }
        desc = gebt_beam_input{};
        desc.h.struct_size = sizeof desc;
        desc.h.abi_version = GEBT_ABI_VERSION;
        desc.element_order = order;
        // The same discretisation the cross-validated cases use: an (order+1)-point Gauss-Legendre
        // rule over the whole beam. Section refinement 0 (the facade default) would leave a
        // p = order spectral element under-integrated, and the resulting system is singular --
        // which is exactly what a linear-solve failure looks like from the C ABI.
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

gebt_status AddStraightBeam(gebt_model* model, double length, size_t order, size_t root_kind,
                            const gebt_pose& position, size_t* body = nullptr) {
    StraightBeam beam(length, order, root_kind, position);
    size_t index = 0;
    const gebt_status status = gebt_model_add_beam(model, &beam.desc, &index);
    if (body != nullptr) *body = index;
    return status;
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

std::string SystemError(const gebt_system* system) {
    size_t needed = 0;
    if (gebt_system_last_error(system, nullptr, 0, &needed) != GEBT_OK) return "<query failed>";
    std::string text(needed + 1, '\0');
    size_t written = 0;
    gebt_system_last_error(system, text.data(), text.size(), &written);
    text.resize(written);
    return text;
}

size_t ModelErrorLength(const gebt_model* model) {
    size_t needed = 0;
    if (gebt_model_last_error(model, nullptr, 0, &needed) != GEBT_OK) return static_cast<size_t>(-1);
    return needed;
}

std::vector<gebt_node_data> States(gebt_system* system) {
    const size_t count = gebt_system_num_nodes(system);
    std::vector<gebt_node_data> states(count);
    if (count != 0 && gebt_system_get_node_states(system, states.data(), 0, count, 0) != GEBT_OK) {
        states.clear();
    }
    return states;
}

bool BitwiseEqual(const std::vector<gebt_node_data>& left, const std::vector<gebt_node_data>& right) {
    if (left.size() != right.size()) return false;
    if (left.empty()) return true;
    return std::memcmp(left.data(), right.data(), left.size() * sizeof(gebt_node_data)) == 0;
}

gebt_status StepOnce(gebt_system* system, gebt_step_result* result) {
    *result = gebt_step_result{};
    result->h.struct_size = sizeof *result;
    result->h.abi_version = GEBT_ABI_VERSION;
    return gebt_system_step(system, result);
}

// Builds a model with one straight beam at the given order/root kind, finalized, ready for systems.
// Returns GEBT_OK and the model on success; any failure is returned as-is.
gebt_status MakeSingleBeamModel(const gebt_params& params, size_t order, size_t root_kind,
                                Model& model, bool finalize = true) {
    if (gebt_model_create(&params, &model.handle) != GEBT_OK) return GEBT_INTERNAL;
    if (AddStraightBeam(model.handle, 10., order, root_kind, IdentityPose()) != GEBT_OK) {
        return GEBT_INVALID_ARGUMENT;
    }
    if (finalize && gebt_model_finalize(model.handle) != GEBT_OK) return GEBT_INVALID_ARGUMENT;
    return GEBT_OK;
}

// ---------------------------------------------------------------------------------------------
// 1. version and frozen layout
// ---------------------------------------------------------------------------------------------
void TestVersionAndLayout() {
    Section("version and frozen layout");
    CHECK(gebt_abi_version() == GEBT_ABI_VERSION);
    CHECK(GEBT_ABI_VERSION == 0x00010003u);  // ABI v1.3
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
    CHECK(sizeof(gebt_quadrature_point) == 16);  // v1.3: the explicit quadrature record
    CHECK(sizeof(gebt_beam_input) == 416);  // v1.3: 384 -> 416 (explicit nodes/quadrature)
    CHECK(sizeof(gebt_step_result) == 80);
    CHECK(offsetof(gebt_node_data, id) == 0);
    CHECK(offsetof(gebt_node_data, loads) == 216);
    CHECK(offsetof(gebt_beam_input, root_u) == 104);
    CHECK(offsetof(gebt_beam_input, sections) == 336);
    CHECK(offsetof(gebt_beam_input, root_velocity_sets_acceleration) == 352);
    CHECK(offsetof(gebt_beam_input, ref_twist_s) == 360);
    CHECK(offsetof(gebt_beam_input, ref_twist) == 368);
    CHECK(offsetof(gebt_beam_input, n_twist) == 376);
    CHECK(offsetof(gebt_beam_input, nodes) == 384);
    CHECK(offsetof(gebt_beam_input, n_nodes) == 392);
    CHECK(offsetof(gebt_beam_input, quadrature) == 400);
    CHECK(offsetof(gebt_beam_input, n_quadrature) == 408);
    CHECK(offsetof(gebt_quadrature_point, xi) == 0);
    CHECK(offsetof(gebt_quadrature_point, weight) == 8);
    CHECK(offsetof(gebt_section, stiffness) == 312);
    CHECK(offsetof(gebt_constraint, prescribed_q) == 120);
    CHECK(offsetof(gebt_constraint, control) == 152);
    CHECK(offsetof(gebt_mass_element, node) == 16);
    CHECK(offsetof(gebt_mass_element, M_star) == 24);
    CHECK(offsetof(gebt_spring_element, node0) == 16);
    CHECK(offsetof(gebt_spring_element, undeformed_length) == 40);
    gebt_matrix6 matrix{};
    matrix.m[1][2] = 42.;
    CHECK(gebt_matrix6_at(&matrix, 1, 2) == 42.);  // row major, m[row][col]
    CHECK(gebt_matrix6_at(&matrix, 2, 1) == 0.);
}

// ---------------------------------------------------------------------------------------------
// 2. create validation, NULL handles and the thread-local last_error fallback
// ---------------------------------------------------------------------------------------------
void TestCreateValidationAndNullHandles() {
    Section("create validation and NULL handles");
    {
        gebt_model* model = nullptr;
        gebt_params bad = MakeParams(true);
        bad.h.struct_size = 0;  // caller forgot to fill the version header
        CHECK(gebt_model_create(&bad, &model) == GEBT_INVALID_ARGUMENT);
        CHECK(model == nullptr);
        // The failure is reported through the thread-local fallback: query it with a NULL handle.
        size_t needed = 0;
        CHECK(gebt_model_last_error(nullptr, nullptr, 0, &needed) == GEBT_OK);
        CHECK(needed > 0);
        char text[GEBT_ERROR_MESSAGE_MAX] = {};
        size_t length = 0;
        CHECK(gebt_model_last_error(nullptr, text, sizeof text, &length) == GEBT_OK);
        CHECK(length == needed);
        CHECK(std::strlen(text) == needed);
        CHECK(std::strstr(text, "struct_size") != nullptr);
    }
    {
        // NULL out pointer and NULL handles.
        CHECK(gebt_model_create(nullptr, nullptr) == GEBT_INVALID_ARGUMENT);
        CHECK(gebt_model_num_nodes(nullptr) == 0);
        CHECK(gebt_system_num_nodes(nullptr) == 0);
        CHECK(gebt_system_num_constraint_rows(nullptr) == 0);
        CHECK(gebt_system_time(nullptr) == 0.);
        CHECK(gebt_system_time_step_index(nullptr) == 0u);
        gebt_vec3 gravity{};
        CHECK(gebt_model_set_gravity(nullptr, &gravity) == GEBT_INVALID_STATE);
        CHECK(gebt_model_finalize(nullptr) == GEBT_INVALID_STATE);
        gebt_system* wrong_type = nullptr;
        CHECK(gebt_system_create(nullptr, &wrong_type) == GEBT_INVALID_STATE);
        CHECK(wrong_type == nullptr);
        size_t length = 0;
        CHECK(gebt_model_last_error(nullptr, nullptr, 0, &length) == GEBT_OK);
        CHECK(length > 0);
        CHECK(gebt_model_destroy(nullptr) == GEBT_OK);
        CHECK(gebt_system_destroy(nullptr) == GEBT_OK);
    }
    {
        // A system handle is not a model handle and vice versa (magic cookie check).
        Model model;
        CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
        System system;
        CHECK(gebt_system_create(model.handle, &system.handle) == GEBT_INVALID_STATE);  // not frozen
        CHECK(system.handle == nullptr);
    }
}

// ---------------------------------------------------------------------------------------------
// 3. exception -> code mapping, the two-stage last_error, and the model freeze
// ---------------------------------------------------------------------------------------------
void TestErrorCodesAndFreeze() {
    Section("error codes, last_error two-stage query, model freeze");
    Model model;
    CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);

    // invalid_argument -> -1: element_order 0 is rejected by add_beam itself.
    {
        StraightBeam beam(10., 4, 1, IdentityPose());
        beam.desc.element_order = 0;
        size_t body = 0;
        CHECK(gebt_model_add_beam(model.handle, &beam.desc, &body) == GEBT_INVALID_ARGUMENT);
        const std::string message = ModelError(model.handle);
        CHECK(!message.empty());
        CHECK(std::strstr(message.c_str(), "element_order") != nullptr);
    }
    // Two-stage last_error: query, truncate, exact copy.
    {
        size_t needed = 0;
        CHECK(gebt_model_last_error(model.handle, nullptr, 0, &needed) == GEBT_OK);
        CHECK(needed > 0);
        std::vector<char> small(4, 'x');
        size_t length = 0;
        CHECK(gebt_model_last_error(model.handle, small.data(), small.size(), &length) ==
              GEBT_SIZE_MISMATCH);
        CHECK(length == needed);
        CHECK(small[3] == '\0');  // always NUL terminated
        CHECK(std::strlen(small.data()) <= 3);
        std::vector<char> exact(needed + 1, 'x');
        CHECK(gebt_model_last_error(model.handle, exact.data(), exact.size(), &length) == GEBT_OK);
        CHECK(length == needed);
        CHECK(std::strlen(exact.data()) == needed);

        // invalid_argument on a truncated/odd two-stage call.
        CHECK(gebt_model_last_error(model.handle, nullptr, 4, &length) == GEBT_INVALID_ARGUMENT);
        CHECK(gebt_model_last_error(model.handle, exact.data(), 0, &length) == GEBT_SIZE_MISMATCH);
    }
    // A successful call clears the handle's message.
    {
        const gebt_vec3 gravity{};
        CHECK(gebt_model_set_gravity(model.handle, &gravity) == GEBT_OK);
        CHECK(ModelErrorLength(model.handle) == 0u);
    }

    // More invalid_argument cases.
    {
        StraightBeam beam(10., 4, 1, IdentityPose());
        beam.desc.quadrature_rule = 7u;
        size_t body = 0;
        CHECK(gebt_model_add_beam(model.handle, &beam.desc, &body) == GEBT_INVALID_ARGUMENT);
    }
    {
        StraightBeam beam(10., 4, 1, IdentityPose());
        beam.desc.n_ref = 1;
        size_t body = 0;
        CHECK(gebt_model_add_beam(model.handle, &beam.desc, &body) == GEBT_INVALID_ARGUMENT);
    }
    // v1.3 rejects an older caller instead of mis-reading its smaller descriptor: both the ABI
    // version and struct_size are validated (v1 was never released, so this is the whole migration
    // story -- rebuild against the v1.3 header). A v1.2 caller reports 0x00010002 and a 384-byte
    // gebt_beam_input, a v1.1 caller 0x00010001 and 360 B; all are rejected.
    {
        StraightBeam beam(10., 4, 1, IdentityPose());
        beam.desc.h.abi_version = 0x00010002u;  // the v1.2 ABI version, 416-byte struct
        size_t body = 0;
        CHECK(gebt_model_add_beam(model.handle, &beam.desc, &body) == GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(model.handle).c_str(), "abi_version") != nullptr);
    }
    {
        StraightBeam beam(10., 4, 1, IdentityPose());
        beam.desc.h.struct_size = 384;  // the v1.2 gebt_beam_input size
        size_t body = 0;
        CHECK(gebt_model_add_beam(model.handle, &beam.desc, &body) == GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(model.handle).c_str(), "struct_size") != nullptr);
    }
    {
        StraightBeam beam(10., 4, 1, IdentityPose());
        beam.desc.h.abi_version = 0x00010001u;  // the v1.1 ABI version
        size_t body = 0;
        CHECK(gebt_model_add_beam(model.handle, &beam.desc, &body) == GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(model.handle).c_str(), "abi_version") != nullptr);
    }
    {
        StraightBeam beam(10., 4, 1, IdentityPose());
        beam.desc.h.struct_size = 360;  // the v1.1 gebt_beam_input size
        size_t body = 0;
        CHECK(gebt_model_add_beam(model.handle, &beam.desc, &body) == GEBT_INVALID_ARGUMENT);
        CHECK(std::strstr(ModelError(model.handle).c_str(), "struct_size") != nullptr);
    }
    {
        gebt_constraint constraint{};
        constraint.h.struct_size = sizeof constraint;
        constraint.h.abi_version = GEBT_ABI_VERSION;
        constraint.control = 0.;  // v1.1: ignored for kinds 0..3
        constraint.kind = 9u;
        size_t id = 0;
        CHECK(gebt_model_add_constraint(model.handle, &constraint, &id) == GEBT_INVALID_ARGUMENT);
    }
    // out_of_range -> -2: the params setters reject a non-positive time step.
    {
        gebt_params bad = MakeParams(true);
        bad.dt = -1.;
        CHECK(gebt_model_set_params(model.handle, &bad) == GEBT_OUT_OF_RANGE);
        gebt_params bad_rho = MakeParams(true);
        bad_rho.rho_inf = 2.;
        CHECK(gebt_model_set_params(model.handle, &bad_rho) == GEBT_OUT_OF_RANGE);
    }

    // A valid beam, then a constraint naming a node that does not exist: reported by finalize as
    // an out-of-range error, and the model stays unfrozen.
    size_t body = 0;
    CHECK(AddStraightBeam(model.handle, 10., 4, 1, IdentityPose(), &body) == GEBT_OK);
    CHECK(body == 0u);
    {
        gebt_constraint constraint{};
        constraint.h.struct_size = sizeof constraint;
        constraint.h.abi_version = GEBT_ABI_VERSION;
        constraint.control = 0.;  // v1.1: ignored for kinds 0..3
        constraint.kind = 0u;  // Fixed
        constraint.node_a = 999u;
        constraint.derive_offset = 1u;
        size_t id = 0;
        CHECK(gebt_model_add_constraint(model.handle, &constraint, &id) == GEBT_OK);
        CHECK(id == 0u);
        CHECK(gebt_model_finalize(model.handle) == GEBT_OUT_OF_RANGE);
        CHECK(ModelErrorLength(model.handle) > 0u);
        CHECK(gebt_model_num_nodes(model.handle) == 0u);  // still unfrozen
    }

    // finalize reports a self-inconsistent beam as invalid_argument, and an empty model as a
    // wrong-phase runtime_error.
    {
        Model degenerate;
        CHECK(gebt_model_create(nullptr, &degenerate.handle) == GEBT_OK);
        StraightBeam beam(0., 4, 1, IdentityPose());  // both keypoints at the origin
        size_t body = 0;
        CHECK(gebt_model_add_beam(degenerate.handle, &beam.desc, &body) == GEBT_OK);
        CHECK(gebt_model_finalize(degenerate.handle) == GEBT_INVALID_ARGUMENT);
        CHECK(ModelErrorLength(degenerate.handle) > 0u);
    }
    {
        Model empty;
        CHECK(gebt_model_create(nullptr, &empty.handle) == GEBT_OK);
        CHECK(gebt_model_finalize(empty.handle) == GEBT_INVALID_STATE);  // no beam body
        CHECK(ModelErrorLength(empty.handle) > 0u);
    }

    // Fix the model: rebuild it without the bad constraint (constraints cannot be removed, so use a
    // fresh model), finalize, then check the frozen state.
    Model frozen;
    CHECK(gebt_model_create(nullptr, &frozen.handle) == GEBT_OK);
    CHECK(AddStraightBeam(frozen.handle, 10., 4, 1, IdentityPose()) == GEBT_OK);
    CHECK(gebt_model_finalize(frozen.handle) == GEBT_OK);
    CHECK(gebt_model_num_nodes(frozen.handle) == 5u);
    CHECK(gebt_model_finalize(frozen.handle) == GEBT_OK);  // idempotent
    {
        StraightBeam beam(10., 4, 1, IdentityPose());
        size_t second = 0;
        CHECK(gebt_model_add_beam(frozen.handle, &beam.desc, &second) == GEBT_MODEL_FROZEN);
        CHECK(second == 0u);
        gebt_constraint constraint{};
        constraint.h.struct_size = sizeof constraint;
        constraint.h.abi_version = GEBT_ABI_VERSION;
        constraint.control = 0.;  // v1.1: ignored for kinds 0..3
        constraint.kind = 0u;
        constraint.node_a = 0u;
        size_t id = 0;
        CHECK(gebt_model_add_constraint(frozen.handle, &constraint, &id) == GEBT_MODEL_FROZEN);
        gebt_params params = MakeParams(true);
        CHECK(gebt_model_set_params(frozen.handle, &params) == GEBT_MODEL_FROZEN);
        gebt_vec3 gravity{};
        CHECK(gebt_model_set_gravity(frozen.handle, &gravity) == GEBT_MODEL_FROZEN);
    }

    // Clone is independent and keeps the frozen flag.
    {
        Model clone;
        CHECK(gebt_model_clone(frozen.handle, &clone.handle) == GEBT_OK);
        CHECK(gebt_model_num_nodes(clone.handle) == 5u);
        System cloned_system;
        CHECK(gebt_system_create(clone.handle, &cloned_system.handle) == GEBT_OK);
        CHECK(gebt_system_num_nodes(cloned_system.handle) == 5u);
    }
}

// ---------------------------------------------------------------------------------------------
// 4. system-level loads / states / strides / constraint loads / save-restore preconditions
// ---------------------------------------------------------------------------------------------
void TestSystemDataAccess() {
    Section("node loads, node states, stride rule, constraint loads");
    Model model;
    CHECK(MakeSingleBeamModel(MakeParams(true), 4, 1, model) == GEBT_OK);
    System system;
    CHECK(gebt_system_create(model.handle, &system.handle) == GEBT_OK);
    CHECK(gebt_system_num_nodes(system.handle) == 5u);
    CHECK(gebt_system_num_constraint_rows(system.handle) == 6u);
    CHECK(gebt_system_time(system.handle) == 0.);
    CHECK(gebt_system_time_step_index(system.handle) == 0u);

    // out_of_range -> -2 for a node that does not exist.
    const double load[6] = {1., 2., 3., 4., 5., 6.};
    CHECK(gebt_system_set_node_load(system.handle, 999u, load) == GEBT_OUT_OF_RANGE);
    CHECK(!SystemError(system.handle).empty());
    CHECK(gebt_system_add_node_load(system.handle, 999u, load) == GEBT_OUT_OF_RANGE);

    // Assign then accumulate.
    CHECK(gebt_system_set_node_load(system.handle, 4u, load) == GEBT_OK);
    {
        gebt_node_data tip{};
        CHECK(gebt_system_get_node_states(system.handle, &tip, 4u, 1u, 0u) == GEBT_OK);
        CHECK(tip.id == 4u);
        for (int c = 0; c < 6; ++c) CHECK(tip.loads[c] == load[c]);
    }
    const double extra[6] = {10., 0., 0., 0., 0., 0.};
    CHECK(gebt_system_add_node_load(system.handle, 4u, extra) == GEBT_OK);
    {
        gebt_node_data tip{};
        CHECK(gebt_system_get_node_states(system.handle, &tip, 4u, 1u, 0u) == GEBT_OK);
        CHECK(tip.loads[0] == 11.);
        CHECK(tip.loads[1] == 2.);
    }
    // clear_loads zeroes everything.
    CHECK(gebt_system_clear_loads(system.handle) == GEBT_OK);
    {
        std::vector<gebt_node_data> states = States(system.handle);
        CHECK(states.size() == 5u);
        for (const auto& node : states) {
            for (int c = 0; c < 6; ++c) CHECK(node.loads[c] == 0.);
        }
    }
    // Bulk assignment through the AoS interface.
    {
        std::vector<gebt_node_loads> records(3);
        for (int i = 0; i < 3; ++i) {
            for (int c = 0; c < 6; ++c) records[static_cast<size_t>(i)].loads[c] = 100. * i + c;
        }
        CHECK(gebt_system_set_node_loads(system.handle, records.data(), 1u, 3u, 0u) == GEBT_OK);
        std::vector<gebt_node_data> states = States(system.handle);
        CHECK(states.size() == 5u);
        for (size_t node = 1; node <= 3; ++node) {
            for (int c = 0; c < 6; ++c) {
                CHECK(states[node].loads[c] == 100. * static_cast<double>(node - 1) + c);
            }
        }
        CHECK(states[0].loads[0] == 0.);
        CHECK(states[4].loads[0] == 0.);
        // Out-of-range node range.
        CHECK(gebt_system_set_node_loads(system.handle, records.data(), 3u, 3u, 0u) ==
              GEBT_OUT_OF_RANGE);
        // Bad stride: not a multiple of 8 and smaller than a record.
        CHECK(gebt_system_set_node_loads(system.handle, records.data(), 0u, 1u, 7u) ==
              GEBT_SIZE_MISMATCH);
        CHECK(gebt_system_set_node_loads(system.handle, records.data(), 0u, 1u,
                                         sizeof(gebt_node_loads) - 8u) == GEBT_SIZE_MISMATCH);
    }
    // Reset loads so later checks start clean.
    CHECK(gebt_system_clear_loads(system.handle) == GEBT_OK);

    // get_node_states argument validation + stride semantics.
    {
        gebt_node_data one{};
        CHECK(gebt_system_get_node_states(system.handle, &one, 0u, 0u, 0u) == GEBT_OK);
        CHECK(gebt_system_get_node_states(system.handle, nullptr, 0u, 0u, 0u) == GEBT_OK);
        CHECK(gebt_system_get_node_states(system.handle, nullptr, 0u, 1u, 0u) ==
              GEBT_INVALID_ARGUMENT);
        CHECK(gebt_system_get_node_states(system.handle, &one, 4u, 2u, 0u) == GEBT_OUT_OF_RANGE);
        CHECK(gebt_system_get_node_states(system.handle, &one, 5u, 1u, 0u) == GEBT_OUT_OF_RANGE);
        CHECK(gebt_system_get_node_states(system.handle, &one, 0u, 1u, 7u) == GEBT_SIZE_MISMATCH);
        CHECK(gebt_system_get_node_states(system.handle, &one, 0u, 1u,
                                          sizeof(gebt_node_data) - 8u) == GEBT_SIZE_MISMATCH);

        // A strided write (arr[::2]) must match the compact one element for element.
        std::vector<gebt_node_data> compact(3);
        CHECK(gebt_system_get_node_states(system.handle, compact.data(), 1u, 3u, 0u) == GEBT_OK);
        std::vector<gebt_node_data> strided(6);
        CHECK(gebt_system_get_node_states(system.handle, strided.data(), 1u, 3u,
                                          2u * sizeof(gebt_node_data)) == GEBT_OK);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(strided[2 * i].id == compact[i].id);
            CHECK(strided[2 * i].position.p[0] == compact[i].position.p[0]);
        }
    }

    // get_constraint_loads: two-stage query + short buffer.
    {
        size_t needed = 0;
        CHECK(gebt_system_get_constraint_loads(system.handle, nullptr, 0u, &needed) == GEBT_OK);
        CHECK(needed == 6u);
        std::vector<double> loads(needed + 1, -1.);
        CHECK(gebt_system_get_constraint_loads(system.handle, loads.data(), loads.size(), &needed) ==
              GEBT_OK);
        CHECK(needed == 6u);
        std::vector<double> too_small(2, -1.);
        size_t required = 0;
        CHECK(gebt_system_get_constraint_loads(system.handle, too_small.data(), too_small.size(),
                                               &required) == GEBT_SIZE_MISMATCH);
        CHECK(required == 6u);
        CHECK(gebt_system_get_constraint_loads(system.handle, loads.data(), 6u, nullptr) ==
              GEBT_INVALID_ARGUMENT);
    }

    // restore before save -> runtime_error -> -3.
    CHECK(gebt_system_restore(system.handle) == GEBT_INVALID_STATE);
    CHECK(gebt_system_save(system.handle) == GEBT_OK);
    CHECK(gebt_system_restore(system.handle) == GEBT_OK);

    // The last-error two-stage works on systems too.
    {
        size_t needed = 0;
        CHECK(gebt_system_last_error(system.handle, nullptr, 0, &needed) == GEBT_OK);
        CHECK(needed == 0u);  // the last save/restore pair succeeded and cleared the message
        char text[GEBT_ERROR_MESSAGE_MAX] = {};
        size_t length = 0;
        CHECK(gebt_system_last_error(system.handle, text, sizeof text, &length) == GEBT_OK);
        CHECK(length == needed);
    }
}

// ---------------------------------------------------------------------------------------------
// 5. non-convergence is not an error
// ---------------------------------------------------------------------------------------------
void TestNonConvergenceIsNotAnError() {
    Section("non-convergence is not an error");
    gebt_params params = MakeParams(true);
    params.max_iter = 0;  // no Newton iteration can run -> every step is reported unconverged
    Model model;
    CHECK(MakeSingleBeamModel(params, 4, 1, model) == GEBT_OK);
    System system;
    CHECK(gebt_system_create(model.handle, &system.handle) == GEBT_OK);
    const double load[6] = {0., 0., 1., 0., 0., 0.};
    CHECK(gebt_system_set_node_load(system.handle, 4u, load) == GEBT_OK);
    {
        // A step result whose version header the caller forgot to fill is rejected before the step.
        gebt_step_result unfilled{};
        CHECK(gebt_system_step(system.handle, &unfilled) == GEBT_INVALID_ARGUMENT);
        CHECK(gebt_system_time_step_index(system.handle) == 0u);
        CHECK(gebt_system_step(system.handle, nullptr) == GEBT_INVALID_ARGUMENT);
    }
    gebt_step_result result{};
    CHECK(StepOnce(system.handle, &result) == GEBT_OK);  // not an error
    CHECK(result.converged == 0u);
    CHECK(result.iterations == 0u);
    CHECK(result.solve_attempts == 1u);
    CHECK(result.load_factor == 1.);
    CHECK(result.linear_solve_failed == 0u);
    {
        size_t length = 0;
        char text[GEBT_ERROR_MESSAGE_MAX] = {};
        CHECK(gebt_system_last_error(system.handle, text, sizeof text, &length) == GEBT_OK);
        CHECK(length == 0u);  // a successful call cleared it
    }
}

// ---------------------------------------------------------------------------------------------
// 6. static solve with a Fixed root (exercises the load-bisection branch of Step)
// ---------------------------------------------------------------------------------------------
void TestStaticFixedRoot() {
    Section("static solve with a Fixed root");
    gebt_params params = MakeParams(false);
    params.atol = 1e-10;
    params.rtol = 1e-8;
    params.static_load_retries = 20;
    Model model;
    CHECK(MakeSingleBeamModel(params, 4, 1, model) == GEBT_OK);
    System system;
    CHECK(gebt_system_create(model.handle, &system.handle) == GEBT_OK);
    const double load[6] = {0., 0., 10., 0., 0., 0.};
    CHECK(gebt_system_set_node_load(system.handle, 4u, load) == GEBT_OK);
    for (int step = 0; step < 3; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(system.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
        CHECK(result.load_factor == 1.);
        CHECK(result.iterations > 0u);
        CHECK(result.solve_attempts >= 1u);
        CHECK(result.linear_solve_failed == 0u);
    }
    CHECK(gebt_system_time_step_index(system.handle) == 3u);
    // The static deflection must be finite and nonzero (a sanity check on the solved state).
    std::vector<gebt_node_data> states = States(system.handle);
    CHECK(states.size() == 5u);
    CHECK(std::isfinite(states[4].displacement.p[2]));
    CHECK(states[4].displacement.p[2] != 0.);
}

// ---------------------------------------------------------------------------------------------
// 7. two systems from one model are independent
// ---------------------------------------------------------------------------------------------
void TestSystemIndependence() {
    Section("two systems from one model are independent");
    Model model;
    CHECK(MakeSingleBeamModel(MakeParams(true), 4, 1, model) == GEBT_OK);
    System first;
    System second;
    System reference;
    CHECK(gebt_system_create(model.handle, &first.handle) == GEBT_OK);
    CHECK(gebt_system_create(model.handle, &second.handle) == GEBT_OK);
    CHECK(gebt_system_create(model.handle, &reference.handle) == GEBT_OK);

    const double load_a[6] = {0., 0., 1., 0., 0., 0.};
    const double load_b[6] = {0., 0., 2., 0., 0., 0.};
    CHECK(gebt_system_set_node_load(first.handle, 4u, load_a) == GEBT_OK);
    CHECK(gebt_system_set_node_load(reference.handle, 4u, load_a) == GEBT_OK);
    CHECK(gebt_system_set_node_load(second.handle, 4u, load_b) == GEBT_OK);

    for (int step = 0; step < 3; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(first.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
    }
    const std::vector<gebt_node_data> first_after_three = States(first.handle);
    CHECK(first_after_three.size() == 5u);

    for (int step = 0; step < 3; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(second.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
    }
    const std::vector<gebt_node_data> second_after_three = States(second.handle);
    // Stepping the second system did not touch the first one.
    CHECK(BitwiseEqual(States(first.handle), first_after_three));
    // Different loads must produce different answers (the systems are not sharing loads either).
    CHECK(!BitwiseEqual(first_after_three, second_after_three));

    // Stepping the first system one more time does not touch the second one.
    {
        gebt_step_result result{};
        CHECK(StepOnce(first.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
    }
    CHECK(BitwiseEqual(States(second.handle), second_after_three));
    CHECK(!BitwiseEqual(States(first.handle), first_after_three));

    // A system built later from the same model with the same loads reproduces the first system's
    // three-step result bit for bit.
    for (int step = 0; step < 3; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(reference.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
    }
    CHECK(BitwiseEqual(States(reference.handle), first_after_three));
}

// ---------------------------------------------------------------------------------------------
// 8. save -> mutate -> restore round-trips bit for bit
// ---------------------------------------------------------------------------------------------
void TestSaveRestoreRoundTrip() {
    Section("save / mutate / restore round trip");
    Model model;
    CHECK(MakeSingleBeamModel(MakeParams(true), 4, 1, model) == GEBT_OK);
    System system;
    CHECK(gebt_system_create(model.handle, &system.handle) == GEBT_OK);
    const double load[6] = {0., 0., 1., 0., 0., 0.};
    CHECK(gebt_system_set_node_load(system.handle, 4u, load) == GEBT_OK);
    for (int step = 0; step < 3; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(system.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
    }
    CHECK(gebt_system_time_step_index(system.handle) == 3u);
    CHECK(gebt_system_save(system.handle) == GEBT_OK);
    const std::vector<gebt_node_data> saved = States(system.handle);

    // Mutate: a different load and two more steps.
    const double changed[6] = {0., 0., 50., 0., 0., 0.};
    CHECK(gebt_system_set_node_load(system.handle, 4u, changed) == GEBT_OK);
    for (int step = 0; step < 2; ++step) {
        gebt_step_result result{};
        CHECK(StepOnce(system.handle, &result) == GEBT_OK);
        CHECK(result.converged == 1u);
    }
    CHECK(gebt_system_time_step_index(system.handle) == 5u);
    CHECK(!BitwiseEqual(States(system.handle), saved));

    CHECK(gebt_system_restore(system.handle) == GEBT_OK);
    CHECK(BitwiseEqual(States(system.handle), saved));  // motion, loads and multipliers restored
    CHECK(gebt_system_time_step_index(system.handle) == 3u);

    // Restoring twice is legal and still exact.
    CHECK(gebt_system_restore(system.handle) == GEBT_OK);
    CHECK(BitwiseEqual(States(system.handle), saved));
}

// ---------------------------------------------------------------------------------------------
// 9. all four constraint kinds through the C ABI
//    Fixed     beam 0 root (root_kind = 1)
//    Prescribed beam 1 root, updated every step via gebt_system_set_prescribed
//    RevoluteJoint beam 2 hinged to beam 0's tip
//    RigidJoint    beam 3 welded to beam 1's tip
// ---------------------------------------------------------------------------------------------
void TestFourConstraintKinds() {
    Section("four constraint kinds (Fixed, Prescribed, RigidJoint, RevoluteJoint)");
    Model model;
    CHECK(gebt_model_create(nullptr, &model.handle) == GEBT_OK);
    // Node numbering, in add order: beam0 0..4, beam1 5..9, beam2 10..13, beam3 14..17.
    CHECK(AddStraightBeam(model.handle, 10., 4, 1, IdentityPose()) == GEBT_OK);           // fixed
    CHECK(AddStraightBeam(model.handle, 8., 4, 0, Pose(0., 2., 0.)) == GEBT_OK);          // prescribed
    CHECK(AddStraightBeam(model.handle, 5., 3, 0, Pose(10., 0., 0.)) == GEBT_OK);         // revolute
    CHECK(AddStraightBeam(model.handle, 4., 3, 0, Pose(8., 2., 0.)) == GEBT_OK);          // rigid

    // Prescribed constraint on beam 1's root node (node 5).
    size_t prescribed_id = 99u;
    {
        gebt_constraint constraint{};
        constraint.h.struct_size = sizeof constraint;
        constraint.h.abi_version = GEBT_ABI_VERSION;
        constraint.control = 0.;  // v1.1: ignored for kinds 0..3
        constraint.kind = 1u;  // Prescribed
        constraint.derive_offset = 1u;
        constraint.node_a = 5u;
        constraint.prescribed_q[0] = 1.;
        CHECK(gebt_model_add_constraint(model.handle, &constraint, &prescribed_id) == GEBT_OK);
        CHECK(prescribed_id == 0u);
    }
    // RevoluteJoint: beam 0 tip (node 4) <- beam 2 root (node 10), hinge about global z.
    {
        gebt_constraint constraint{};
        constraint.h.struct_size = sizeof constraint;
        constraint.h.abi_version = GEBT_ABI_VERSION;
        constraint.control = 0.;  // v1.1: ignored for kinds 0..3
        constraint.kind = 3u;
        constraint.derive_offset = 1u;
        constraint.node_a = 4u;
        constraint.node_b = 10u;
        constraint.axis.v[0] = 0.;
        constraint.axis.v[1] = 0.;
        constraint.axis.v[2] = 1.;
        size_t id = 99u;
        CHECK(gebt_model_add_constraint(model.handle, &constraint, &id) == GEBT_OK);
        CHECK(id == 1u);
    }
    // RigidJoint: beam 1 tip (node 9) <- beam 3 root (node 14).
    {
        gebt_constraint constraint{};
        constraint.h.struct_size = sizeof constraint;
        constraint.h.abi_version = GEBT_ABI_VERSION;
        constraint.control = 0.;  // v1.1: ignored for kinds 0..3
        constraint.kind = 2u;
        constraint.derive_offset = 1u;
        constraint.node_a = 9u;
        constraint.node_b = 14u;
        size_t id = 99u;
        CHECK(gebt_model_add_constraint(model.handle, &constraint, &id) == GEBT_OK);
        CHECK(id == 2u);
    }
    CHECK(gebt_model_finalize(model.handle) == GEBT_OK);
    CHECK(gebt_model_num_nodes(model.handle) == 18u);

    System system;
    CHECK(gebt_system_create(model.handle, &system.handle) == GEBT_OK);
    CHECK(gebt_system_num_nodes(system.handle) == 18u);
    // 6 root + 6 prescribed + 5 revolute + 6 rigid rows.
    CHECK(gebt_system_num_constraint_rows(system.handle) == 23u);

    // Small transverse loads on the two distal tips so the step is not a pure zero solution.
    const double load[6] = {0., 0., 1., 0., 0., 0.};
    CHECK(gebt_system_set_node_load(system.handle, 4u, load) == GEBT_OK);
    CHECK(gebt_system_set_node_load(system.handle, 13u, load) == GEBT_OK);

    // set_prescribed: only model-level Prescribed constraints accept it; the joint ids and unknown
    // ids are out of range.
    const gebt_pose start = IdentityPose();
    CHECK(gebt_system_set_prescribed(system.handle, 1u, &start) == GEBT_OUT_OF_RANGE);
    CHECK(gebt_system_set_prescribed(system.handle, 2u, &start) == GEBT_OUT_OF_RANGE);
    CHECK(gebt_system_set_prescribed(system.handle, 99u, &start) == GEBT_OUT_OF_RANGE);

    for (int step = 1; step <= 3; ++step) {
        // Drive the prescribed root: a small growing translation + rotation.
        gebt_pose prescribed = IdentityPose();
        prescribed.p[0] = 0.01 * step;
        prescribed.p[4] = 0.005 * step;  // qx, so the rotation is not zero either
        CHECK(gebt_system_set_prescribed(system.handle, prescribed_id, &prescribed) == GEBT_OK);
        gebt_step_result result{};
        CHECK(StepOnce(system.handle, &result) == GEBT_OK);
        if (result.converged == 0u) {
            std::printf("  note: 4-constraint step %d did not converge (iterations=%llu)\n", step,
                        static_cast<unsigned long long>(result.iterations));
            CHECK(result.converged == 1u);
            break;
        }
    }
    CHECK(gebt_system_time_step_index(system.handle) == 3u);
    {
        size_t rows = 0;
        CHECK(gebt_system_get_constraint_loads(system.handle, nullptr, 0u, &rows) == GEBT_OK);
        CHECK(rows == 23u);
        std::vector<double> loads(rows, 0.);
        CHECK(gebt_system_get_constraint_loads(system.handle, loads.data(), loads.size(), &rows) ==
              GEBT_OK);
        bool any_nonzero = false;
        for (const double value : loads) any_nonzero = any_nonzero || value != 0.;
        CHECK(any_nonzero);  // the joints carry load
    }
}

}  // namespace

int main() {
    TestVersionAndLayout();
    TestCreateValidationAndNullHandles();
    TestErrorCodesAndFreeze();
    TestSystemDataAccess();
    TestNonConvergenceIsNotAnError();
    TestStaticFixedRoot();
    TestSystemIndependence();
    TestSaveRestoreRoundTrip();
    TestFourConstraintKinds();

    if (g_failures != 0) {
        std::printf("capi contract: FAILED (%d check%s)\n", g_failures, g_failures == 1 ? "" : "s");
        return EXIT_FAILURE;
    }
    std::printf("capi contract: PASS\n");
    return EXIT_SUCCESS;
}
