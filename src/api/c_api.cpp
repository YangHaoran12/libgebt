// C ABI v1.3: the thin, exception-free shell over the C++ facade in the <gebt/api> headers.
//
// v1.3 adds the facade's EXPLICIT GEOMETRY entry point, purely additively:
//   * gebt_beam_input gains `nodes` / `n_nodes` and `quadrature` / `n_quadrature` at offsets
//     384/392/400/408 (384 -> 416 B), plus the value type gebt_quadrature_point {xi, weight}.
//     n_nodes >= 2 switches the body to explicit geometry: the C layer copies gebt_node_input
//     records (x0/u0/v0/vd0/s -- api::NodeInput is layout-compatible since v1.3 appended the same
//     `s` at the same offset) and gebt_quadrature_point records and calls
//     BeamBuilder::SetExplicitNodes / SetExplicitQuadrature. The fitted path (n_nodes == 0) is
//     untouched.
//
// v1.2 adds the facade capabilities that landed after v1.1, all purely additive:
//   * the reference twist distribution (gebt_beam_input.ref_twist_s/ref_twist/n_twist, 360 -> 384
//     B) -> BeamBuilder::AddRefAxisTwist (the facade rotates the section matrices itself);
//   * the SphericalJoint (kind 5, 3 rows) and RevoluteJointTorque (kind 6, 5 rows + a torque read
//     from `control`) constraint kinds -> ConstraintInput::SphericalJoint / RevoluteJointTorque,
//     with kind 6 added to the set gebt_system_set_constraint_control accepts;
//   * dense structural matrix export: gebt_system_matrix_dimension and
//     gebt_system_copy_structural_matrices -> BeamInterface::GetMassMatrix/GetStiffnessMatrix/
//     GetDampingMatrix (n_system_dofs square, row major, constraint block excluded);
//   * per-node initial conditions: gebt_system_set_node_velocity / set_node_acceleration ->
//     BeamInterface::SetNodeVelocity / SetNodeAcceleration.
//
// v1.1 added standalone nodes (model_add_node, which consumes the previously unused
// gebt_node_input), point masses and springs (add_mass_element / add_spring_element), the
// RotationControl constraint kind (4) and the initial-condition flag
// gebt_beam_input.root_velocity_sets_acceleration. Nothing that existed in v1.0 or v1.1 changed
// meaning; only tail fields/structs/functions were appended.
//
// DECISIONS IMPLEMENTED HERE (docs/abi_overview.md is the authority):
//   * Two levels of handle. `gebt_model` owns the *definitions* (InterfaceBuilder input, i.e. the
//     SolutionBuilder parameters plus the BeamInput of every body, and the ConstraintInput list)
//     and is frozen by gebt_model_finalize(). `gebt_system` owns a private snapshot of the built
//     model: it calls InterfaceBuilder::Build() afresh and replays the stored constraints through
//     BeamInterface::AddConstraint. Nothing is shared between systems, so stepping one cannot
//     affect another and a system survives gebt_model_destroy().
//   * Exactly one place converts C++ exceptions into status codes: Guard() at the bottom of the
//     anonymous namespace. Every extern "C" entry either calls Guard or is a `noexcept` query that
//     cannot throw. No exception ever crosses the boundary.
//   * Per-handle last_error: a fixed 1024-byte buffer plus a length, written on failure (memcpy
//     only, no allocation) and cleared on success. Two-stage query: buf == NULL / cap == 0 returns
//     only the length; a short buffer is truncated to cap-1 bytes + NUL and returns
//     GEBT_SIZE_MISMATCH. A NULL/invalid handle writes the thread-local fallback slot, so failures
//     of the create* entry points (which have no handle yet) are reportable too.
//   * Model-level constraint ids are the indices into the model's own ConstraintInput list. The
//     facade's BeamInterface::AddConstraint returns a *different* id (its list already contains
//     the prescribed-root constraints built by InterfaceBuilder::Build), so each system keeps the
//     mapping and gebt_system_set_prescribed() / gebt_system_set_constraint_control() translate
//     through it.
//
// DEVIATIONS / FACADE GAPS (reported, not patched -- include/gebt/api and the core are off limits):
//   * gebt_step_result.linear_solve_failed is always 0: api::StepDiagnostics (interface.hpp:81-98)
//     records converged / solve_attempts / load_factor / iterations / convergence_err but not the
//     linear-solve outcome, and gebt::step::StepResult does not carry it either (see
//     docs/abi_error_model.md:50). Filling it would require a field in the facade's diagnostics;
//     rather than invent an approximation it is left 0.
//   * api::StepDiagnostics::solve_attempts is copied verbatim (it is observable and documented:
//     1 for a dynamic step, the observable static-bisection count otherwise).
#include "gebt/gebt_c.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <exception>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "gebt/api/gebt.hpp"

// ---------------------------------------------------------------------------------------------
// Freeze checks for the C++ side (the header pins the same numbers with _Static_assert for C11).
// ---------------------------------------------------------------------------------------------
static_assert(sizeof(size_t) == 8, "C ABI v1 requires a 64-bit platform (sizeof(size_t) == 8)");
static_assert(sizeof(gebt_header) == 16, "gebt_header layout");
static_assert(sizeof(gebt_vec3) == 24, "gebt_vec3 layout");
static_assert(sizeof(gebt_vec6) == 48, "gebt_vec6 layout");
static_assert(sizeof(gebt_pose) == 56, "gebt_pose layout");
static_assert(sizeof(gebt_matrix6) == 288, "gebt_matrix6 layout");
static_assert(sizeof(gebt_node_input) == 216, "gebt_node_input layout");
// v1.3: api::NodeInput grew the `s` field the C record always had, at the same tail offset, so the
// two records are now layout-compatible. That is what lets the explicit-geometry C entry point be a
// straight copy of the motion half instead of a translation table (and it is why the field was
// appended rather than inserted).
static_assert(sizeof(gebt::api::NodeInput) == sizeof(gebt_node_input),
              "api::NodeInput must stay layout-compatible with gebt_node_input");
static_assert(offsetof(gebt::api::NodeInput, s) == offsetof(gebt_node_input, s),
              "api::NodeInput.s offset");
static_assert(sizeof(gebt_node_data) == 264, "gebt_node_data layout");
static_assert(sizeof(gebt_node_loads) == 48, "gebt_node_loads layout");
static_assert(sizeof(gebt_section) == 600, "gebt_section layout");
static_assert(sizeof(gebt_constraint) == 160, "gebt_constraint layout");
static_assert(sizeof(gebt_mass_element) == 312, "gebt_mass_element layout");
static_assert(sizeof(gebt_spring_element) == 48, "gebt_spring_element layout");
static_assert(sizeof(gebt_params) == 96, "gebt_params layout");
static_assert(sizeof(gebt_quadrature_point) == 16, "gebt_quadrature_point layout");
static_assert(sizeof(gebt_beam_input) == 416, "gebt_beam_input layout");
static_assert(sizeof(gebt_step_result) == 80, "gebt_step_result layout");
static_assert(alignof(gebt_header) == 8, "gebt_header alignment");
static_assert(alignof(gebt_vec3) == 8, "gebt_vec3 alignment");
static_assert(alignof(gebt_node_data) == 8, "gebt_node_data alignment");
static_assert(alignof(gebt_constraint) == 8, "gebt_constraint alignment");
static_assert(alignof(gebt_mass_element) == 8, "gebt_mass_element alignment");
static_assert(alignof(gebt_spring_element) == 8, "gebt_spring_element alignment");
static_assert(offsetof(gebt_header, abi_version) == 8, "gebt_header.abi_version offset");
static_assert(offsetof(gebt_node_input, u0) == 56, "gebt_node_input.u0 offset");
static_assert(offsetof(gebt_node_input, v0) == 112, "gebt_node_input.v0 offset");
static_assert(offsetof(gebt_node_input, vd0) == 160, "gebt_node_input.vd0 offset");
static_assert(offsetof(gebt_node_input, s) == 208, "gebt_node_input.s offset");
static_assert(offsetof(gebt_node_data, position) == 8, "gebt_node_data.position offset");
static_assert(offsetof(gebt_node_data, displacement) == 64, "gebt_node_data.displacement offset");
static_assert(offsetof(gebt_node_data, velocity) == 120, "gebt_node_data.velocity offset");
static_assert(offsetof(gebt_node_data, acceleration) == 168, "gebt_node_data.acceleration offset");
static_assert(offsetof(gebt_node_data, loads) == 216, "gebt_node_data.loads offset");
static_assert(offsetof(gebt_section, mass) == 24, "gebt_section.mass offset");
static_assert(offsetof(gebt_section, stiffness) == 312, "gebt_section.stiffness offset");
static_assert(offsetof(gebt_beam_input, element_order) == 16, "gebt_beam_input.element_order offset");
static_assert(offsetof(gebt_beam_input, mu) == 48, "gebt_beam_input.mu offset");
static_assert(offsetof(gebt_beam_input, root_kind) == 96, "gebt_beam_input.root_kind offset");
static_assert(offsetof(gebt_beam_input, root_u) == 104, "gebt_beam_input.root_u offset");
static_assert(offsetof(gebt_beam_input, root_position) == 160, "gebt_beam_input.root_position offset");
static_assert(offsetof(gebt_beam_input, ref_s) == 312, "gebt_beam_input.ref_s offset");
static_assert(offsetof(gebt_beam_input, n_ref) == 328, "gebt_beam_input.n_ref offset");
static_assert(offsetof(gebt_beam_input, sections) == 336, "gebt_beam_input.sections offset");
static_assert(offsetof(gebt_beam_input, n_sections) == 344, "gebt_beam_input.n_sections offset");
static_assert(offsetof(gebt_beam_input, root_velocity_sets_acceleration) == 352,
              "gebt_beam_input.root_velocity_sets_acceleration offset");
static_assert(offsetof(gebt_beam_input, ref_twist_s) == 360, "gebt_beam_input.ref_twist_s offset");
static_assert(offsetof(gebt_beam_input, ref_twist) == 368, "gebt_beam_input.ref_twist offset");
static_assert(offsetof(gebt_beam_input, n_twist) == 376, "gebt_beam_input.n_twist offset");
static_assert(offsetof(gebt_beam_input, nodes) == 384, "gebt_beam_input.nodes offset");
static_assert(offsetof(gebt_beam_input, n_nodes) == 392, "gebt_beam_input.n_nodes offset");
static_assert(offsetof(gebt_beam_input, quadrature) == 400, "gebt_beam_input.quadrature offset");
static_assert(offsetof(gebt_beam_input, n_quadrature) == 408,
              "gebt_beam_input.n_quadrature offset");
static_assert(offsetof(gebt_quadrature_point, xi) == 0, "gebt_quadrature_point.xi offset");
static_assert(offsetof(gebt_quadrature_point, weight) == 8,
              "gebt_quadrature_point.weight offset");
static_assert(offsetof(gebt_params, dynamic) == 16, "gebt_params.dynamic offset");
static_assert(offsetof(gebt_params, max_iter) == 56, "gebt_params.max_iter offset");
static_assert(offsetof(gebt_params, gravity) == 72, "gebt_params.gravity offset");
static_assert(offsetof(gebt_step_result, converged) == 16, "gebt_step_result.converged offset");
static_assert(offsetof(gebt_step_result, iterations) == 32, "gebt_step_result.iterations offset");
static_assert(offsetof(gebt_step_result, err_buf) == 56, "gebt_step_result.err_buf offset");
static_assert(offsetof(gebt_step_result, err_len) == 72, "gebt_step_result.err_len offset");
static_assert(offsetof(gebt_constraint, kind) == 16, "gebt_constraint.kind offset");
static_assert(offsetof(gebt_constraint, node_a) == 32, "gebt_constraint.node_a offset");
static_assert(offsetof(gebt_constraint, offset) == 48, "gebt_constraint.offset offset");
static_assert(offsetof(gebt_constraint, prescribed_q) == 120, "gebt_constraint.prescribed_q offset");
static_assert(offsetof(gebt_constraint, control) == 152, "gebt_constraint.control offset");
static_assert(offsetof(gebt_mass_element, node) == 16, "gebt_mass_element.node offset");
static_assert(offsetof(gebt_mass_element, M_star) == 24, "gebt_mass_element.M_star offset");
static_assert(offsetof(gebt_spring_element, node0) == 16, "gebt_spring_element.node0 offset");
static_assert(offsetof(gebt_spring_element, node1) == 24, "gebt_spring_element.node1 offset");
static_assert(offsetof(gebt_spring_element, stiffness) == 32, "gebt_spring_element.stiffness offset");
static_assert(offsetof(gebt_spring_element, undeformed_length) == 40,
              "gebt_spring_element.undeformed_length offset");
static_assert(std::is_trivially_copyable_v<gebt_node_data>, "output node records are memcpy'd");
static_assert(std::is_standard_layout_v<gebt_node_data>, "output node records are a C layout");
static_assert(std::is_standard_layout_v<gebt_beam_input>, "beam descriptors are a C layout");
static_assert(std::is_standard_layout_v<gebt_constraint>, "constraint descriptors are a C layout");
static_assert(std::is_standard_layout_v<gebt_mass_element>, "mass element descriptors are a C layout");
static_assert(std::is_standard_layout_v<gebt_spring_element>, "spring element descriptors are a C layout");

namespace {

using gebt::api::ConstraintInput;
using gebt::api::InterfaceBuilder;
using gebt::api::Matrix6;
using gebt::api::Pose;
using gebt::api::Vector3;
using gebt::api::Vector6;

// Magic cookies: cheap detection of "wrong handle type" and "use after destroy". They are not a
// substitute for correct lifetime management (reading a freed handle is undefined either way), but
// they turn the common model/system mix-up into GEBT_INVALID_STATE instead of a crash.
constexpr std::size_t kModelMagic = 0x47454254'4D4F4445ull;   // "GEBTMODE"
constexpr std::size_t kSystemMagic = 0x47454254'53595354ull;  // "GEBTSYST"

// ---------------------------------------------------------------------------------------------
// per-handle last_error
// ---------------------------------------------------------------------------------------------
struct LastError {
    char msg[GEBT_ERROR_MESSAGE_MAX]{};
    std::size_t len{0};
};

void ClearError(LastError& slot) noexcept {
    slot.len = 0;
    slot.msg[0] = '\0';
}

// Never allocates: the error path of a C ABI function must not be able to throw its way out.
gebt_status StoreError(LastError& slot, gebt_status code, const char* text) noexcept {
    const char* source = text != nullptr ? text : "";
    std::size_t size = std::strlen(source);
    if (size >= GEBT_ERROR_MESSAGE_MAX) size = GEBT_ERROR_MESSAGE_MAX - 1;
    std::memcpy(slot.msg, source, size);
    slot.msg[size] = '\0';
    slot.len = size;
    return code;
}

// Fallback slot for failures with no handle (create*, NULL/invalid handle). Thread-local, so two
// threads cannot see each other's messages. Documented in docs/abi_error_model.md.
thread_local LastError g_thread_error{};

gebt_status FailNullHandle(const char* entry) noexcept {
    char text[192];
    std::snprintf(text, sizeof text, "%s: NULL handle", entry);
    return StoreError(g_thread_error, GEBT_INVALID_STATE, text);
}

gebt_status FailBadHandle(const char* entry) noexcept {
    char text[192];
    std::snprintf(text, sizeof text, "%s: invalid handle (destroyed or wrong handle type)", entry);
    return StoreError(g_thread_error, GEBT_INVALID_STATE, text);
}

gebt_status FailNullOut(const char* entry, const char* what) noexcept {
    char text[192];
    std::snprintf(text, sizeof text, "%s: NULL %s pointer", entry, what);
    return StoreError(g_thread_error, GEBT_INVALID_ARGUMENT, text);
}

// ---------------------------------------------------------------------------------------------
// The single exception -> status-code translation point (docs/abi_error_model.md "C++ 异常到状态
// 码的映射"). Catch order matters: invalid_argument/out_of_range are siblings under logic_error
// and both must precede std::exception; bad_alloc must precede std::exception too.
// ---------------------------------------------------------------------------------------------
template <class F>
gebt_status Guard(LastError& slot, F&& body) noexcept {
    try {
        std::forward<F>(body)();
        ClearError(slot);
        return GEBT_OK;
    } catch (const std::invalid_argument& error) {
        return StoreError(slot, GEBT_INVALID_ARGUMENT, error.what());
    } catch (const std::out_of_range& error) {
        return StoreError(slot, GEBT_OUT_OF_RANGE, error.what());
    } catch (const std::runtime_error& error) {
        return StoreError(slot, GEBT_INVALID_STATE, error.what());
    } catch (const std::bad_alloc&) {
        return StoreError(slot, GEBT_OOM, "out of memory");
    } catch (const std::exception& error) {
        return StoreError(slot, GEBT_INTERNAL, error.what());
    } catch (...) {
        return StoreError(slot, GEBT_INTERNAL, "unknown exception");
    }
}

// Two-stage last_error copy. `buf == NULL && cap == 0` is the length query; a short buffer is
// truncated to cap-1 bytes plus a NUL and reports GEBT_SIZE_MISMATCH; *out_len is always the
// complete length.
gebt_status CopyLastError(const LastError& slot, char* buf, std::size_t cap,
                          std::size_t* out_len) noexcept {
    const std::size_t complete = slot.len;
    if (out_len != nullptr) *out_len = complete;
    if (buf == nullptr) {
        return cap == 0 ? GEBT_OK : GEBT_INVALID_ARGUMENT;
    }
    if (cap == 0) return GEBT_SIZE_MISMATCH;  // no room even for the NUL
    const std::size_t copied = complete < cap - 1 ? complete : cap - 1;
    std::memcpy(buf, slot.msg, copied);
    buf[copied] = '\0';
    return copied < complete ? GEBT_SIZE_MISMATCH : GEBT_OK;
}

// ---------------------------------------------------------------------------------------------
// POD conversion helpers
// ---------------------------------------------------------------------------------------------
Vector3 ToVector3(const gebt_vec3& value) noexcept {
    return Vector3{value.v[0], value.v[1], value.v[2]};
}

Vector6 ToVector6(const double* value) noexcept {
    return Vector6{value[0], value[1], value[2], value[3], value[4], value[5]};
}

Pose ToPose(const gebt_pose& value) noexcept {
    return Pose{value.p[0], value.p[1], value.p[2], value.p[3],
                value.p[4], value.p[5], value.p[6]};
}

Matrix6 ToMatrix6(const gebt_matrix6& value) noexcept {
    Matrix6 out{};
    for (std::size_t row = 0; row < 6; ++row) {
        for (std::size_t col = 0; col < 6; ++col) out[row][col] = value.m[row][col];
    }
    return out;
}

// v1.3 explicit geometry: gebt_node_input and api::NodeInput are layout-compatible (216 B, x0 @0 /
// u0 @56 / v0 @112 / vd0 @160 / s @208 -- the static_asserts above pin it), so an explicit beam
// node is a straight field copy: the motion half verbatim plus the caller's element coordinate s.
gebt::api::NodeInput ToNodeInput(const gebt_node_input& value) noexcept {
    gebt::api::NodeInput node;
    node.x0 = ToPose(value.x0);
    node.u0 = ToPose(value.u0);
    node.v0 = ToVector6(value.v0);
    node.vd0 = ToVector6(value.vd0);
    node.s = value.s;
    return node;
}

// v1.3 explicit geometry: one {xi, weight} record -> the facade's std::array<double, 2>.
std::array<double, 2> ToQuadraturePoint(const gebt_quadrature_point& value) noexcept {
    return {value.xi, value.weight};
}

// ---------------------------------------------------------------------------------------------
// Descriptor validation + application
// ---------------------------------------------------------------------------------------------
void RequireHeader(const gebt_header& header, std::size_t required_size, const char* what) {
    if (header.abi_version != GEBT_ABI_VERSION) {
        char text[192];
        std::snprintf(text, sizeof text,
                      "%s: abi_version is not GEBT_ABI_VERSION (0x%08zx)", what,
                      static_cast<std::size_t>(GEBT_ABI_VERSION));
        throw std::invalid_argument(text);
    }
    if (header.struct_size < required_size) {
        char text[192];
        std::snprintf(text, sizeof text,
                      "%s: struct_size is smaller than the version-1.3 layout (%zu < %zu)", what,
                      header.struct_size, required_size);
        throw std::invalid_argument(text);
    }
}

// Applies gebt_params to a SolutionBuilder. The caller passes a COPY of the model's builder and
// assigns it back only on success, so a rejected value leaves the model untouched.
void ApplyParams(gebt::api::SolutionBuilder& solution, const gebt_params& params) {
    if (params.dynamic != 0u) {
        solution.EnableDynamicSolve();
    } else {
        solution.EnableStaticSolve();
    }
    // The setters below validate eagerly and throw out_of_range / invalid_argument, matching the
    // facade's own policy (builders.cpp:124-175).
    solution.SetTimeStep(params.dt);
    solution.SetDampingFactor(params.rho_inf);
    solution.SetAbsoluteErrorTolerance(params.atol);
    solution.SetRelativeErrorTolerance(params.rtol);
    solution.SetMaximumNonlinearIterations(params.max_iter);
    solution.SetStaticLoadRetries(params.static_load_retries);
    solution.SetGravity(Vector3{params.gravity.v[0], params.gravity.v[1], params.gravity.v[2]});
}

// Validates the whole descriptor BEFORE touching the builder, then applies it. That keeps
// gebt_model_add_beam atomic: a rejected descriptor never leaves a half-configured body behind.
//
// v1.3: the descriptor selects one of two mutually exclusive geometry paths. Everything BOTH paths
// use (root boundary condition, stiffness-proportional damping, sections, reference twist) is
// validated once and applied once; only the geometry fields are mode-specific.
//
//   n_nodes == 0   fitted path (v1.0..v1.2 contract, unchanged): ref_s/ref_pts, element_order and
//                  the quadrature enums are required and validated here, exactly as before.
//   n_nodes >= 2   explicit geometry: the caller supplies the final node list and quadrature;
//                  ref_s/ref_pts/n_ref and the fitted-path knobs are ignored. This layer checks
//                  the POINTER-level contract only and copies the records; the facade re-validates
//                  the VALUES at Build() (finalize): node s order, NaN/Inf, xi in [-1, 1].
void ApplyBeamInput(gebt::api::BeamBuilder& beam, const gebt_beam_input& desc) {
    if (desc.root_kind > 2u) {
        throw std::invalid_argument(
            "gebt_beam_input: root_kind must be 0 (Free), 1 (Fixed) or 2 (Prescribed)");
    }

    // ---- geometry mode selection and its pointer-level contract -------------------------------
    const bool explicit_geometry = desc.n_nodes != 0u;
    if (explicit_geometry) {
        if (desc.n_nodes < 2) {
            throw std::invalid_argument(
                "gebt_beam_input: n_nodes must be 0 (fitted) or >= 2 (explicit geometry)");
        }
        if (desc.nodes == nullptr) {
            throw std::invalid_argument("gebt_beam_input: nodes is NULL with n_nodes > 0");
        }
        if (desc.n_quadrature == 0) {
            throw std::invalid_argument(
                "gebt_beam_input: explicit geometry requires at least one quadrature point");
        }
        if (desc.quadrature == nullptr) {
            throw std::invalid_argument(
                "gebt_beam_input: quadrature is NULL with n_quadrature > 0");
        }
    } else {
        // Quadrature describes an explicit discretisation; without nodes there is nothing to
        // integrate it over, so the descriptor is self-inconsistent. (A NULL pointer with
        // n_quadrature == 0 is harmless and accepted.)
        if (desc.n_quadrature != 0u) {
            throw std::invalid_argument(
                "gebt_beam_input: n_quadrature > 0 requires n_nodes >= 2 (explicit geometry)");
        }
        if (desc.element_order == 0) {
            throw std::invalid_argument("gebt_beam_input: element_order must be >= 1");
        }
        if (desc.quadrature_rule > 1u) {
            throw std::invalid_argument(
                "gebt_beam_input: quadrature_rule must be 0 (GaussLegendre) or 1 (GaussLobatto)");
        }
        if (desc.quadrature_style > 1u) {
            throw std::invalid_argument(
                "gebt_beam_input: quadrature_style must be 0 (Segmented) or 1 (WholeBeam)");
        }
        if (desc.n_ref < 2) {
            throw std::invalid_argument(
                "gebt_beam_input: at least two reference-axis points are required");
        }
        if (desc.ref_s == nullptr) {
            throw std::invalid_argument("gebt_beam_input: ref_s is NULL");
        }
        if (desc.ref_pts == nullptr) {
            throw std::invalid_argument("gebt_beam_input: ref_pts is NULL");
        }
    }
    if (desc.n_sections == 0) {
        throw std::invalid_argument("gebt_beam_input: at least one section is required");
    }
    if (desc.sections == nullptr) {
        throw std::invalid_argument("gebt_beam_input: sections is NULL");
    }
    // v1.2 reference twist: this layer only checks the pointers; the station values themselves are
    // validated by the facade at Build()/finalize (monotonic, in [0, 1]), exactly like the
    // reference-axis keypoints. The twist applies to BOTH geometry paths: it rotates the section
    // matrices, not the discretisation.
    if (desc.n_twist > 0 && desc.ref_twist_s == nullptr) {
        throw std::invalid_argument("gebt_beam_input: ref_twist_s is NULL with n_twist > 0");
    }
    if (desc.n_twist > 0 && desc.ref_twist == nullptr) {
        throw std::invalid_argument("gebt_beam_input: ref_twist is NULL with n_twist > 0");
    }
    // The fitted path's fit inputs are checked here for the same reason as the sections below: a
    // typo should be reported by add_beam, not at finalize. They do not exist in explicit mode.
    if (!explicit_geometry) {
        const std::size_t n_ref = desc.n_ref;
        for (std::size_t i = 0; i < n_ref; ++i) {
            const double s = desc.ref_s[i];
            if (!(s >= 0. && s <= 1.)) {
                throw std::invalid_argument("gebt_beam_input: ref_s must lie in [0, 1]");
            }
            if (i > 0 && s < desc.ref_s[i - 1]) {
                throw std::invalid_argument("gebt_beam_input: ref_s must be non-decreasing");
            }
        }
        if (desc.ref_s[0] != 0. || desc.ref_s[n_ref - 1] != 1.) {
            throw std::invalid_argument("gebt_beam_input: ref_s must start at 0 and end at 1");
        }
    }
    // Sections exist on both paths, and the facade validates them on both (range + strict order),
    // so the C layer does the same and reports the problem at add_beam.
    const std::size_t n_sections = desc.n_sections;
    for (std::size_t i = 0; i < n_sections; ++i) {
        const double s = desc.sections[i].s;
        if (!(s >= 0. && s <= 1.)) {
            throw std::invalid_argument("gebt_beam_input: section s must lie in [0, 1]");
        }
        if (i > 0 && !(s > desc.sections[i - 1].s)) {
            throw std::invalid_argument("gebt_beam_input: section s must be strictly ascending");
        }
    }

    // ---- from here on only setters that cannot throw are called ----
    beam.SetDampingProperties(ToVector6(desc.mu));

    switch (desc.root_kind) {
        case 0:
            beam.FreeRoot();
            break;
        case 1:
            beam.FixRoot();
            break;
        default:
            beam.PrescribeRootMotion(ToPose(desc.root_u));
            break;
    }
    // Root placement / initial motion belong to the fitted path. In explicit mode the facade
    // IGNORES them (the nodes carry global coordinates and their own v0/vd0), so storing them here
    // is harmless and lets both branches read the same descriptor fields.
    beam.SetRootPosition(ToPose(desc.root_position));
    // v1.1: the flag splits the initial-acceleration field; nonzero keeps the v1.0 rigid-body field
    // (centripetal term included), 0 means "the velocity was all the caller gave".
    beam.SetRootVelocity(ToVector6(desc.root_velocity.v),
                         desc.root_velocity_sets_acceleration != 0u);
    beam.SetRootAcceleration(ToVector6(desc.root_acceleration.v));

    if (explicit_geometry) {
        // v1.3: verbatim discretisation. api::NodeInput is layout-compatible with gebt_node_input
        // (including s), so this is a field copy and not a translation.
        std::vector<gebt::api::NodeInput> nodes;
        nodes.reserve(desc.n_nodes);
        for (std::size_t i = 0; i < desc.n_nodes; ++i) {
            nodes.push_back(ToNodeInput(desc.nodes[i]));
        }
        std::vector<std::array<double, 2>> quadrature;
        quadrature.reserve(desc.n_quadrature);
        for (std::size_t i = 0; i < desc.n_quadrature; ++i) {
            quadrature.push_back(ToQuadraturePoint(desc.quadrature[i]));
        }
        beam.SetExplicitNodes(std::move(nodes));
        beam.SetExplicitQuadrature(std::move(quadrature));
    } else {
        beam.SetElementOrder(desc.element_order);
        beam.SetQuadratureRule(static_cast<gebt::api::QuadratureRule>(desc.quadrature_rule));
        beam.SetQuadratureStyle(static_cast<gebt::api::QuadratureStyle>(desc.quadrature_style));
        beam.SetSectionRefinement(desc.section_refinement);
        for (std::size_t i = 0; i < desc.n_ref; ++i) {
            beam.AddRefAxisPoint(desc.ref_s[i], Vector3{desc.ref_pts[3 * i + 0],
                                                        desc.ref_pts[3 * i + 1],
                                                        desc.ref_pts[3 * i + 2]});
        }
    }

    for (std::size_t i = 0; i < n_sections; ++i) {
        const gebt_section& section = desc.sections[i];
        beam.AddSection(section.s, ToMatrix6(section.mass), ToMatrix6(section.stiffness));
    }
    // v1.2: the facade keeps the twist list in call order and applies the rotation to the section
    // matrices itself (the caller must NOT pre-rotate), so the two arrays map one-to-one.
    for (std::size_t i = 0; i < desc.n_twist; ++i) {
        beam.AddRefAxisTwist(desc.ref_twist_s[i], desc.ref_twist[i]);
    }
}

ConstraintInput ToConstraintInput(const gebt_constraint& desc) {
    if (desc.kind > 6u) {
        throw std::invalid_argument(
            "gebt_constraint: kind must be 0 (Fixed), 1 (Prescribed), 2 (RigidJoint), "
            "3 (RevoluteJoint), 4 (RotationControl), 5 (SphericalJoint) or 6 "
            "(RevoluteJointTorque)");
    }
    // v1.1/v1.2: kinds 4..6 go through the facade factory, which supplies exactly the fields that
    // kind reads (kind/node_a/node_b/axis/control) and leaves derive_offset at its default true.
    // The C descriptor's own offset policy is re-applied next, exactly as for the joint kinds --
    // EXCEPT for the SphericalJoint, whose core overload has no offset argument and always derives
    // X0 (the facade ignores derive_offset/offset for it, matching the header's contract).
    if (desc.kind == 4u) {
        ConstraintInput constraint = ConstraintInput::RotationControl(
            desc.node_a, desc.node_b, ToVector3(desc.axis), desc.control);
        constraint.derive_offset = desc.derive_offset != 0u;
        constraint.offset = ToVector3(desc.offset);
        return constraint;
    }
    if (desc.kind == 5u) {
        // axis/offset/prescribed_* are ignored by design; the factory leaves derive_offset true
        // (what actually happens) and the facade derives X0 from the reference geometry.
        return ConstraintInput::SphericalJoint(desc.node_a, desc.node_b);
    }
    if (desc.kind == 6u) {
        ConstraintInput constraint = ConstraintInput::RevoluteJointTorque(
            desc.node_a, desc.node_b, ToVector3(desc.axis), desc.control);
        constraint.derive_offset = desc.derive_offset != 0u;
        constraint.offset = ToVector3(desc.offset);
        return constraint;
    }
    ConstraintInput constraint;
    constraint.kind = static_cast<gebt::api::ConstraintKind>(desc.kind);
    constraint.node_a = desc.node_a;
    constraint.node_b = desc.node_b;
    constraint.derive_offset = desc.derive_offset != 0u;
    constraint.offset = ToVector3(desc.offset);
    constraint.axis = ToVector3(desc.axis);
    constraint.prescribed_u = ToVector3(desc.prescribed_u);
    constraint.prescribed_q = gebt::api::Quaternion{
        desc.prescribed_q[0], desc.prescribed_q[1], desc.prescribed_q[2], desc.prescribed_q[3]};
    return constraint;
}

// Stride rule shared by the bulk calls (docs/abi_array_layout.md): 0 means "packed", otherwise the
// record spacing must keep 8-byte alignment and must not overlap the records.
bool StrideIsValid(std::size_t stride_bytes, std::size_t record_size) noexcept {
    return stride_bytes == 0 || (stride_bytes % 8 == 0 && stride_bytes >= record_size);
}

std::size_t ResolveStride(std::size_t stride_bytes, std::size_t record_size) noexcept {
    return stride_bytes == 0 ? record_size : stride_bytes;
}

}  // namespace

// ---------------------------------------------------------------------------------------------
// Handle definitions (opaque in the public header)
// ---------------------------------------------------------------------------------------------
struct gebt_model {
    std::size_t magic{kModelMagic};
    LastError err{};
    InterfaceBuilder builder{};
    std::vector<ConstraintInput> constraints{};
    std::size_t num_nodes{0};
    bool frozen{false};
};

struct gebt_system {
    explicit gebt_system(gebt::api::BeamInterface&& built) : beam(std::move(built)) {}

    std::size_t magic{kSystemMagic};
    mutable LastError err{};  // writable even through the const query entries
    gebt::api::BeamInterface beam;
    // Model-level constraint index -> BeamInterface::AddConstraint id. They differ because the
    // facade's constraint list already contains the prescribed-root constraints created by
    // InterfaceBuilder::Build() (interface.cpp:158-171), which have no model-level descriptor.
    std::vector<std::size_t> constraint_ids{};
    std::size_t num_nodes{0};
};

namespace {

gebt_status CheckModel(const gebt_model* model, const char* entry) noexcept {
    if (model == nullptr) return FailNullHandle(entry);
    if (model->magic != kModelMagic) return FailBadHandle(entry);
    return GEBT_OK;
}

gebt_status CheckSystem(const gebt_system* system, const char* entry) noexcept {
    if (system == nullptr) return FailNullHandle(entry);
    if (system->magic != kSystemMagic) return FailBadHandle(entry);
    return GEBT_OK;
}

// The error slot of a const handle: `err` is mutable, so query entries can report failures too.
LastError& Slot(const gebt_system& system) noexcept { return system.err; }

}  // namespace

// =============================================================================================
// Version
// =============================================================================================
extern "C" size_t gebt_abi_version(void) { return GEBT_ABI_VERSION; }

// =============================================================================================
// model
// =============================================================================================
extern "C" gebt_status gebt_model_create(const gebt_params* params, gebt_model** out) {
    if (out == nullptr) return FailNullOut("gebt_model_create", "out");
    *out = nullptr;
    return Guard(g_thread_error, [&] {
        std::unique_ptr<gebt_model> model = std::make_unique<gebt_model>();
        if (params != nullptr) {
            RequireHeader(params->h, sizeof(gebt_params), "gebt_params");
            auto solution = model->builder.Solution();  // copy: atomic apply
            ApplyParams(solution, *params);
            model->builder.Solution() = solution;
        }
        *out = model.release();
    });
}

extern "C" gebt_status gebt_model_destroy(gebt_model* model) {
    if (model == nullptr) return GEBT_OK;  // NULL-safe no-op
    if (model->magic != kModelMagic) return FailBadHandle("gebt_model_destroy");
    model->magic = 0;
    delete model;
    return GEBT_OK;
}

extern "C" gebt_status gebt_model_clone(const gebt_model* model, gebt_model** out) {
    if (out == nullptr) return FailNullOut("gebt_model_clone", "out");
    *out = nullptr;
    if (const auto status = CheckModel(model, "gebt_model_clone"); status != GEBT_OK) return status;
    return Guard(g_thread_error, [&] {
        auto clone = std::make_unique<gebt_model>();
        clone->builder = model->builder;
        clone->constraints = model->constraints;
        clone->num_nodes = model->num_nodes;
        clone->frozen = model->frozen;
        *out = clone.release();
    });
}

extern "C" gebt_status gebt_model_set_params(gebt_model* model, const gebt_params* params) {
    if (const auto status = CheckModel(model, "gebt_model_set_params"); status != GEBT_OK) {
        return status;
    }
    if (model->frozen) {
        return StoreError(model->err, GEBT_MODEL_FROZEN,
                          "gebt_model_set_params: the model is frozen by gebt_model_finalize");
    }
    if (params == nullptr) {
        return StoreError(model->err, GEBT_INVALID_ARGUMENT, "gebt_model_set_params: NULL params");
    }
    return Guard(model->err, [&] {
        RequireHeader(params->h, sizeof(gebt_params), "gebt_params");
        auto solution = model->builder.Solution();
        ApplyParams(solution, *params);
        model->builder.Solution() = solution;
    });
}

extern "C" gebt_status gebt_model_set_gravity(gebt_model* model, const gebt_vec3* gravity) {
    if (const auto status = CheckModel(model, "gebt_model_set_gravity"); status != GEBT_OK) {
        return status;
    }
    if (model->frozen) {
        return StoreError(model->err, GEBT_MODEL_FROZEN,
                          "gebt_model_set_gravity: the model is frozen by gebt_model_finalize");
    }
    if (gravity == nullptr) {
        return StoreError(model->err, GEBT_INVALID_ARGUMENT,
                          "gebt_model_set_gravity: NULL gravity");
    }
    return Guard(model->err, [&] { model->builder.Solution().SetGravity(ToVector3(*gravity)); });
}

extern "C" gebt_status gebt_model_add_beam(gebt_model* model, const gebt_beam_input* desc,
                                           size_t* body) {
    if (const auto status = CheckModel(model, "gebt_model_add_beam"); status != GEBT_OK) {
        return status;
    }
    if (body == nullptr) {
        return StoreError(model->err, GEBT_INVALID_ARGUMENT, "gebt_model_add_beam: NULL body");
    }
    *body = 0u;
    if (model->frozen) {
        return StoreError(model->err, GEBT_MODEL_FROZEN,
                          "gebt_model_add_beam: the model is frozen by gebt_model_finalize");
    }
    if (desc == nullptr) {
        return StoreError(model->err, GEBT_INVALID_ARGUMENT, "gebt_model_add_beam: NULL desc");
    }
    return Guard(model->err, [&] {
        RequireHeader(desc->h, sizeof(gebt_beam_input), "gebt_beam_input");
        // Configure a local builder first: if anything throws, the model is untouched.
        gebt::api::BeamBuilder beam;
        ApplyBeamInput(beam, *desc);
        const std::size_t index = model->builder.BeamCount();
        model->builder.Beam(index) = std::move(beam);  // append (body index == BeamCount())
        *body = index;
    });
}

extern "C" gebt_status gebt_model_add_node(gebt_model* model, const gebt_node_input* desc,
                                           size_t* id) {
    if (const auto status = CheckModel(model, "gebt_model_add_node"); status != GEBT_OK) {
        return status;
    }
    if (id == nullptr) {
        return StoreError(model->err, GEBT_INVALID_ARGUMENT, "gebt_model_add_node: NULL id");
    }
    *id = 0u;
    if (model->frozen) {
        return StoreError(model->err, GEBT_MODEL_FROZEN,
                          "gebt_model_add_node: the model is frozen by gebt_model_finalize");
    }
    if (desc == nullptr) {
        return StoreError(model->err, GEBT_INVALID_ARGUMENT, "gebt_model_add_node: NULL desc");
    }
    return Guard(model->err, [&] {
        // gebt_node_input is a frozen bulk record with no version header. `s` is ignored HERE: a
        // standalone node has no parametric location. (The same record in gebt_beam_input.nodes
        // IS the element coordinate and is copied through by ToNodeInput.) The facade stores the
        // motion verbatim (no rigid-body decomposition, unlike a beam root).
        gebt::api::NodeInput node;
        node.x0 = ToPose(desc->x0);
        node.u0 = ToPose(desc->u0);
        node.v0 = ToVector6(desc->v0);
        node.vd0 = ToVector6(desc->vd0);
        *id = model->builder.AddNode(node);
    });
}

extern "C" gebt_status gebt_model_add_mass_element(gebt_model* model,
                                                   const gebt_mass_element* desc) {
    if (const auto status = CheckModel(model, "gebt_model_add_mass_element"); status != GEBT_OK) {
        return status;
    }
    if (model->frozen) {
        return StoreError(model->err, GEBT_MODEL_FROZEN,
                          "gebt_model_add_mass_element: the model is frozen by "
                          "gebt_model_finalize");
    }
    if (desc == nullptr) {
        return StoreError(model->err, GEBT_INVALID_ARGUMENT,
                          "gebt_model_add_mass_element: NULL desc");
    }
    return Guard(model->err, [&] {
        RequireHeader(desc->h, sizeof(gebt_mass_element), "gebt_mass_element");
        // The facade validates the node id only at Build(), i.e. in gebt_model_finalize(), because
        // beam nodes are numbered by that pass; an out-of-range id therefore surfaces there as
        // GEBT_OUT_OF_RANGE (see the header).
        model->builder.AddMassElement(desc->node, ToMatrix6(desc->M_star));
    });
}

extern "C" gebt_status gebt_model_add_spring_element(gebt_model* model,
                                                     const gebt_spring_element* desc) {
    if (const auto status = CheckModel(model, "gebt_model_add_spring_element");
        status != GEBT_OK) {
        return status;
    }
    if (model->frozen) {
        return StoreError(model->err, GEBT_MODEL_FROZEN,
                          "gebt_model_add_spring_element: the model is frozen by "
                          "gebt_model_finalize");
    }
    if (desc == nullptr) {
        return StoreError(model->err, GEBT_INVALID_ARGUMENT,
                          "gebt_model_add_spring_element: NULL desc");
    }
    return Guard(model->err, [&] {
        RequireHeader(desc->h, sizeof(gebt_spring_element), "gebt_spring_element");
        model->builder.AddSpringElement(desc->node0, desc->node1, desc->stiffness,
                                        desc->undeformed_length);
    });
}

extern "C" gebt_status gebt_model_add_constraint(gebt_model* model,
                                                 const gebt_constraint* constraint,
                                                 size_t* id) {
    if (const auto status = CheckModel(model, "gebt_model_add_constraint"); status != GEBT_OK) {
        return status;
    }
    if (id == nullptr) {
        return StoreError(model->err, GEBT_INVALID_ARGUMENT,
                          "gebt_model_add_constraint: NULL id");
    }
    *id = 0u;
    if (model->frozen) {
        return StoreError(model->err, GEBT_MODEL_FROZEN,
                          "gebt_model_add_constraint: the model is frozen by gebt_model_finalize");
    }
    if (constraint == nullptr) {
        return StoreError(model->err, GEBT_INVALID_ARGUMENT,
                          "gebt_model_add_constraint: NULL constraint");
    }
    return Guard(model->err, [&] {
        RequireHeader(constraint->h, sizeof(gebt_constraint), "gebt_constraint");
        // Validate the kind before the vector grows, so a rejected descriptor changes nothing.
        const ConstraintInput converted = ToConstraintInput(*constraint);
        model->constraints.push_back(converted);
        *id = model->constraints.size() - 1;
    });
}

extern "C" gebt_status gebt_model_finalize(gebt_model* model) {
    if (const auto status = CheckModel(model, "gebt_model_finalize"); status != GEBT_OK) {
        return status;
    }
    if (model->frozen) {
        ClearError(model->err);
        return GEBT_OK;  // idempotent: the layout is already frozen
    }
    return Guard(model->err, [&] {
        // Build the whole discrete model once: this is the validation pass (reference-line fit,
        // sections, quadrature, node numbering). Constraints are replayed on top so an out-of-range
        // node or a degenerate joint is reported here rather than at system_create time. The result
        // is discarded; every system builds its own private copy.
        gebt::api::BeamInterface built = model->builder.Build();
        for (const ConstraintInput& constraint : model->constraints) {
            built.AddConstraint(constraint);
        }
        model->num_nodes = built.NumNodes();
        model->frozen = true;
    });
}

extern "C" size_t gebt_model_num_nodes(const gebt_model* model) {
    if (model == nullptr || model->magic != kModelMagic) return 0;
    return model->num_nodes;
}

extern "C" gebt_status gebt_model_last_error(const gebt_model* model, char* buf, size_t cap,
                                             size_t* len) {
    if (model == nullptr) return CopyLastError(g_thread_error, buf, cap, len);
    if (model->magic != kModelMagic) {
        StoreError(g_thread_error, GEBT_INVALID_STATE,
                   "gebt_model_last_error: invalid handle (destroyed or wrong handle type)");
        return CopyLastError(g_thread_error, buf, cap, len);
    }
    return CopyLastError(model->err, buf, cap, len);
}

// =============================================================================================
// system
// =============================================================================================
extern "C" gebt_status gebt_system_create(const gebt_model* model, gebt_system** out) {
    if (out == nullptr) return FailNullOut("gebt_system_create", "out");
    *out = nullptr;
    if (const auto status = CheckModel(model, "gebt_system_create"); status != GEBT_OK) return status;
    if (!model->frozen) {
        return StoreError(g_thread_error, GEBT_INVALID_STATE,
                          "gebt_system_create: the model must be finalized first");
    }
    return Guard(g_thread_error, [&] {
        // Private snapshot: InterfaceBuilder::Build() is const and repeatable, and every call below
        // constructs an independent Model/Beams/State/lambda/save slot.
        gebt::api::BeamInterface built = model->builder.Build();
        std::vector<std::size_t> constraint_ids;
        constraint_ids.reserve(model->constraints.size());
        for (const ConstraintInput& constraint : model->constraints) {
            constraint_ids.push_back(built.AddConstraint(constraint));
        }
        auto system = std::make_unique<gebt_system>(std::move(built));
        system->constraint_ids = std::move(constraint_ids);
        system->num_nodes = system->beam.NumNodes();
        *out = system.release();
    });
}

extern "C" gebt_status gebt_system_destroy(gebt_system* system) {
    if (system == nullptr) return GEBT_OK;  // NULL-safe no-op
    if (system->magic != kSystemMagic) return FailBadHandle("gebt_system_destroy");
    system->magic = 0;
    delete system;
    return GEBT_OK;
}

extern "C" gebt_status gebt_system_step(gebt_system* system, gebt_step_result* result) {
    if (const auto status = CheckSystem(system, "gebt_system_step"); status != GEBT_OK) {
        return status;
    }
    if (result == nullptr) {
        return StoreError(system->err, GEBT_INVALID_ARGUMENT, "gebt_system_step: NULL result");
    }
    bool truncated = false;
    const gebt_status status = Guard(system->err, [&] {
        RequireHeader(result->h, sizeof(gebt_step_result), "gebt_step_result");
        // Non-convergence is not an error: Step() returns the physical outcome, not a status.
        const bool converged = system->beam.Step();
        const gebt::api::StepDiagnostics& diagnostics = system->beam.LastStep();
        result->converged = converged ? 1u : 0u;
        // The C++ facade does not surface the linear-solve status (see the file header comment);
        // do not invent one.
        result->linear_solve_failed = 0u;
        result->iterations = diagnostics.iterations;
        result->solve_attempts = diagnostics.solve_attempts;
        result->load_factor = diagnostics.load_factor;

        const std::vector<double>& history = diagnostics.convergence_err;
        const std::size_t count = history.size();
        if (result->err_len != nullptr) {
            *result->err_len = count;
        }
        std::size_t copied = 0;
        if (result->err_buf != nullptr && result->err_cap > 0) {
            copied = std::min(count, result->err_cap);
            if (copied > 0) std::memcpy(result->err_buf, history.data(), copied * sizeof(double));
        }
        truncated = result->err_buf != nullptr && result->err_cap > 0 && copied < count;
    });
    if (status != GEBT_OK) return status;
    if (truncated) {
        return StoreError(system->err, GEBT_SIZE_MISMATCH,
                          "gebt_system_step: err_buf is too small; err_len holds the required "
                          "number of doubles (the step itself has been taken)");
    }
    return GEBT_OK;
}

extern "C" gebt_status gebt_system_set_node_load(gebt_system* system, size_t node,
                                                 const double loads[6]) {
    if (const auto status = CheckSystem(system, "gebt_system_set_node_load"); status != GEBT_OK) {
        return status;
    }
    if (loads == nullptr) {
        return StoreError(system->err, GEBT_INVALID_ARGUMENT,
                          "gebt_system_set_node_load: NULL loads");
    }
    const Vector6 value = ToVector6(loads);
    return Guard(system->err, [&] { system->beam.SetNodeLoad(node, value); });
}

extern "C" gebt_status gebt_system_add_node_load(gebt_system* system, size_t node,
                                                 const double loads[6]) {
    if (const auto status = CheckSystem(system, "gebt_system_add_node_load"); status != GEBT_OK) {
        return status;
    }
    if (loads == nullptr) {
        return StoreError(system->err, GEBT_INVALID_ARGUMENT,
                          "gebt_system_add_node_load: NULL loads");
    }
    const Vector6 value = ToVector6(loads);
    return Guard(system->err, [&] { system->beam.AddNodeLoad(node, value); });
}

extern "C" gebt_status gebt_system_set_node_loads(gebt_system* system,
                                                  const gebt_node_loads* loads, size_t first,
                                                  size_t count, size_t stride_bytes) {
    if (const auto status = CheckSystem(system, "gebt_system_set_node_loads"); status != GEBT_OK) {
        return status;
    }
    if (loads == nullptr && count != 0) {
        return StoreError(system->err, GEBT_INVALID_ARGUMENT,
                          "gebt_system_set_node_loads: NULL loads");
    }
    if (count == 0) {
        ClearError(system->err);
        return GEBT_OK;
    }
    if (first > system->num_nodes || count > system->num_nodes - first) {
        return StoreError(system->err, GEBT_OUT_OF_RANGE,
                          "gebt_system_set_node_loads: node range is out of range");
    }
    if (!StrideIsValid(stride_bytes, sizeof(gebt_node_loads))) {
        return StoreError(system->err, GEBT_SIZE_MISMATCH,
                          "gebt_system_set_node_loads: stride_bytes must be 0 or a multiple of 8 "
                          "and at least sizeof(gebt_node_loads)");
    }
    const std::size_t stride = ResolveStride(stride_bytes, sizeof(gebt_node_loads));
    return Guard(system->err, [&] {
        const auto* base = reinterpret_cast<const char*>(loads);
        for (std::size_t i = 0; i < count; ++i) {
            const auto* record = reinterpret_cast<const gebt_node_loads*>(base + i * stride);
            system->beam.SetNodeLoad(first + i, ToVector6(record->loads));
        }
    });
}

extern "C" gebt_status gebt_system_clear_loads(gebt_system* system) {
    if (const auto status = CheckSystem(system, "gebt_system_clear_loads"); status != GEBT_OK) {
        return status;
    }
    return Guard(system->err, [&] { system->beam.ClearLoads(); });
}

// v1.2: per-node initial conditions. These write the CURRENT solver state (State::v / State::vd
// through BeamInterface::SetNodeVelocity / SetNodeAcceleration), not the model: nothing is
// rebuilt, and SaveState()/RestoreState() capture the values like any other state component. An
// out-of-range node is rejected by the facade with std::out_of_range, i.e. GEBT_OUT_OF_RANGE (-2).
extern "C" gebt_status gebt_system_set_node_velocity(gebt_system* system, size_t node,
                                                     const double v[6]) {
    if (const auto status = CheckSystem(system, "gebt_system_set_node_velocity");
        status != GEBT_OK) {
        return status;
    }
    if (v == nullptr) {
        return StoreError(system->err, GEBT_INVALID_ARGUMENT,
                          "gebt_system_set_node_velocity: NULL v");
    }
    const Vector6 value = ToVector6(v);
    return Guard(system->err, [&] { system->beam.SetNodeVelocity(node, value); });
}

extern "C" gebt_status gebt_system_set_node_acceleration(gebt_system* system, size_t node,
                                                         const double vd[6]) {
    if (const auto status = CheckSystem(system, "gebt_system_set_node_acceleration");
        status != GEBT_OK) {
        return status;
    }
    if (vd == nullptr) {
        return StoreError(system->err, GEBT_INVALID_ARGUMENT,
                          "gebt_system_set_node_acceleration: NULL vd");
    }
    const Vector6 value = ToVector6(vd);
    return Guard(system->err, [&] { system->beam.SetNodeAcceleration(node, value); });
}

extern "C" gebt_status gebt_system_get_node_states(const gebt_system* system, gebt_node_data* out,
                                                   size_t first, size_t count,
                                                   size_t stride_bytes) {
    if (const auto status = CheckSystem(system, "gebt_system_get_node_states"); status != GEBT_OK) {
        return status;
    }
    LastError& slot = Slot(*system);
    if (out == nullptr && count != 0) {
        return StoreError(slot, GEBT_INVALID_ARGUMENT,
                          "gebt_system_get_node_states: NULL out");
    }
    if (count == 0) {
        ClearError(slot);
        return GEBT_OK;
    }
    if (first > system->num_nodes || count > system->num_nodes - first) {
        return StoreError(slot, GEBT_OUT_OF_RANGE,
                          "gebt_system_get_node_states: node range is out of range");
    }
    if (!StrideIsValid(stride_bytes, sizeof(gebt_node_data))) {
        return StoreError(slot, GEBT_SIZE_MISMATCH,
                          "gebt_system_get_node_states: stride_bytes must be 0 or a multiple of 8 "
                          "and at least sizeof(gebt_node_data)");
    }
    const std::size_t stride = ResolveStride(stride_bytes, sizeof(gebt_node_data));
    return Guard(slot, [&] {
        char* base = reinterpret_cast<char*>(out);
        for (std::size_t i = 0; i < count; ++i) {
            const gebt::api::NodeData data = system->beam.GetNode(first + i);
            gebt_node_data record{};
            record.id = data.id;
            for (std::size_t c = 0; c < 3; ++c) {
                record.position.p[c] = data.position[c];
                record.displacement.p[c] = data.displacement[c];
            }
            for (std::size_t c = 0; c < 4; ++c) {
                record.position.p[3 + c] = data.position[3 + c];
                record.displacement.p[3 + c] = data.displacement[3 + c];
            }
            for (std::size_t c = 0; c < 6; ++c) {
                record.velocity[c] = data.velocity[c];
                record.acceleration[c] = data.acceleration[c];
                record.loads[c] = data.loads[c];
            }
            std::memcpy(base + i * stride, &record, sizeof record);
        }
    });
}

extern "C" gebt_status gebt_system_set_prescribed(gebt_system* system, size_t constraint,
                                                  const gebt_pose* u) {
    if (const auto status = CheckSystem(system, "gebt_system_set_prescribed"); status != GEBT_OK) {
        return status;
    }
    if (u == nullptr) {
        return StoreError(system->err, GEBT_INVALID_ARGUMENT,
                          "gebt_system_set_prescribed: NULL u");
    }
    if (constraint >= system->constraint_ids.size()) {
        return StoreError(system->err, GEBT_OUT_OF_RANGE,
                          "gebt_system_set_prescribed: no model constraint with that id");
    }
    const Pose value = ToPose(*u);
    return Guard(system->err, [&] {
        system->beam.SetConstraintDisplacement(system->constraint_ids[constraint], value);
    });
}

extern "C" gebt_status gebt_system_set_constraint_control(gebt_system* system, size_t constraint,
                                                          double value) {
    if (const auto status = CheckSystem(system, "gebt_system_set_constraint_control");
        status != GEBT_OK) {
        return status;
    }
    // Model-level id -> facade id; the index check comes first so an unknown id is -2 without the
    // exception machinery. A valid id whose constraint is not a RotationControl also ends up as -2
    // (BeamInterface::SetConstraintControl throws out_of_range -> Guard).
    if (constraint >= system->constraint_ids.size()) {
        return StoreError(system->err, GEBT_OUT_OF_RANGE,
                          "gebt_system_set_constraint_control: no model constraint with that id");
    }
    return Guard(system->err, [&] {
        system->beam.SetConstraintControl(system->constraint_ids[constraint], value);
    });
}

extern "C" gebt_status gebt_system_get_constraint_loads(const gebt_system* system, double* buf,
                                                        size_t cap, size_t* n) {
    if (const auto status = CheckSystem(system, "gebt_system_get_constraint_loads");
        status != GEBT_OK) {
        return status;
    }
    LastError& slot = Slot(*system);
    if (n == nullptr) {
        return StoreError(slot, GEBT_INVALID_ARGUMENT,
                          "gebt_system_get_constraint_loads: NULL n");
    }
    std::vector<double> loads;
    const gebt_status status = Guard(slot, [&] { system->beam.GetConstraintLoads(loads); });
    if (status != GEBT_OK) return status;
    *n = loads.size();
    if (buf == nullptr || cap == 0) {
        ClearError(slot);  // length query
        return GEBT_OK;
    }
    const std::size_t copied = std::min(cap, loads.size());
    if (copied > 0) std::memcpy(buf, loads.data(), copied * sizeof(double));
    if (copied < loads.size()) {
        return StoreError(slot, GEBT_SIZE_MISMATCH,
                          "gebt_system_get_constraint_loads: buffer is too small; n holds the "
                          "required number of doubles");
    }
    return GEBT_OK;
}

// v1.2: structural matrix export.
//
// The exported side length is the facade's n_system_dofs. Model::Finalize numbers one contiguous
// six-dof block per node and every node carries all six dofs, so n_system_dofs == 6 * NumNodes()
// (the identity interface.hpp documents for the DenseMatrix getters). It is computed directly --
// a dimension query must stay O(1), not assemble three sparse matrices to return a scalar.
extern "C" size_t gebt_system_matrix_dimension(const gebt_system* system) {
    if (system == nullptr || system->magic != kSystemMagic) return 0u;
    return 6u * system->beam.NumNodes();
}

extern "C" gebt_status gebt_system_copy_structural_matrices(gebt_system* system, double* mass,
                                                            double* stiffness, double* damping,
                                                            size_t capacity_each, size_t* n) {
    if (const auto status = CheckSystem(system, "gebt_system_copy_structural_matrices");
        status != GEBT_OK) {
        return status;
    }
    if (n == nullptr) {
        return StoreError(system->err, GEBT_INVALID_ARGUMENT,
                          "gebt_system_copy_structural_matrices: NULL n");
    }
    const std::size_t dimension = 6u * system->beam.NumNodes();
    *n = dimension;
    // Two-stage: all three NULL means "report the dimension only". All three must be supplied
    // together, otherwise there is no way to tell which matrices the caller wants.
    if (mass == nullptr && stiffness == nullptr && damping == nullptr) {
        ClearError(system->err);
        return GEBT_OK;
    }
    if (mass == nullptr || stiffness == nullptr || damping == nullptr) {
        return StoreError(system->err, GEBT_INVALID_ARGUMENT,
                          "gebt_system_copy_structural_matrices: pass all three matrix buffers "
                          "(or none, for the dimension-only query)");
    }
    // capacity_each is the capacity of EACH buffer in doubles; every matrix is n x n. Divide
    // instead of multiplying so a huge dimension cannot overflow size_t.
    if (dimension != 0 && capacity_each / dimension < dimension) {
        return StoreError(system->err, GEBT_SIZE_MISMATCH,
                          "gebt_system_copy_structural_matrices: capacity_each is too small; n "
                          "holds the matrix dimension, so each buffer needs n*n doubles");
    }
    return Guard(system->err, [&] {
        const auto copy = [dimension](const gebt::api::DenseMatrix& matrix, double* out) {
            // The facade contract is rows == cols == n_system_dofs and values.size() == rows*cols.
            // Exporting a matrix of any other shape would silently produce a wrong layout, so
            // report an internal inconsistency instead.
            if (matrix.rows != dimension || matrix.cols != dimension ||
                matrix.values.size() != dimension * dimension) {
                throw std::logic_error(
                    "gebt_system_copy_structural_matrices: facade matrix dimension does not match "
                    "6 * NumNodes()");
            }
            if (dimension != 0) {
                std::memcpy(out, matrix.values.data(), dimension * dimension * sizeof(double));
            }
        };
        // The matrices are already row major and dense at the boundary (DenseMatrix::values), so
        // the copy is a flat memcpy; the core assembles them sparsely and the facade densifies the
        // top-left n_system_dofs block (constraint rows/columns excluded, no elimination).
        copy(system->beam.GetMassMatrix(), mass);
        copy(system->beam.GetStiffnessMatrix(), stiffness);
        copy(system->beam.GetDampingMatrix(), damping);
    });
}

extern "C" gebt_status gebt_system_save(gebt_system* system) {
    if (const auto status = CheckSystem(system, "gebt_system_save"); status != GEBT_OK) {
        return status;
    }
    return Guard(system->err, [&] { system->beam.SaveState(); });
}

extern "C" gebt_status gebt_system_restore(gebt_system* system) {
    if (const auto status = CheckSystem(system, "gebt_system_restore"); status != GEBT_OK) {
        return status;
    }
    return Guard(system->err, [&] { system->beam.RestoreState(); });
}

extern "C" size_t gebt_system_num_nodes(const gebt_system* system) {
    if (system == nullptr || system->magic != kSystemMagic) return 0;
    return system->num_nodes;
}

extern "C" size_t gebt_system_num_constraint_rows(const gebt_system* system) {
    if (system == nullptr || system->magic != kSystemMagic) return 0;
    return system->beam.NumConstraintDofs();
}

extern "C" double gebt_system_time(const gebt_system* system) {
    if (system == nullptr || system->magic != kSystemMagic) return 0.;
    return system->beam.Time();
}

extern "C" size_t gebt_system_time_step_index(const gebt_system* system) {
    if (system == nullptr || system->magic != kSystemMagic) return 0u;
    return system->beam.TimeStepIndex();
}

extern "C" gebt_status gebt_system_last_error(const gebt_system* system, char* buf, size_t cap,
                                              size_t* len) {
    if (system == nullptr) return CopyLastError(g_thread_error, buf, cap, len);
    if (system->magic != kSystemMagic) {
        StoreError(g_thread_error, GEBT_INVALID_STATE,
                   "gebt_system_last_error: invalid handle (destroyed or wrong handle type)");
        return CopyLastError(g_thread_error, buf, cap, len);
    }
    return CopyLastError(system->err, buf, cap, len);
}
