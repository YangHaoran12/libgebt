#ifndef GEBT_GEBT_C_H
#define GEBT_GEBT_C_H
/* =============================================================================================
 * libgebt C ABI -- version 1 (beams + Fixed/Prescribed/RigidJoint/RevoluteJoint constraints)
 * =============================================================================================
 *
 * This header is the ONLY C surface of libgebt. It is a thin, exception-free shell over the C++
 * facade in the <gebt/api> headers: every entry point returns a `gebt_status` and never lets a C++
 * exception cross the boundary. The authoritative design documents are
 *
 *     docs/abi_overview.md        naming, handle granularity, frozen decisions
 *     docs/abi_error_model.md     status codes, last_error, exception -> code mapping
 *     docs/abi_array_layout.md    struct layouts, row-major matrices, AoS node arrays, stride
 *     docs/abi_handle_design.md   model vs system lifetime and ownership
 *
 * ---------------------------------------------------------------------------------------------
 * TWO-LEVEL HANDLES
 * ---------------------------------------------------------------------------------------------
 *   gebt_model   geometry / topology / constraint DEFINITIONS. Can be built with model_add_* and
 *                is frozen by a successful gebt_model_finalize(). Any later model_add_* returns
 *                GEBT_MODEL_FROZEN. A model owns no solver state.
 *
 *   gebt_system  one simulation: a private snapshot of the model (built with its own Model, Beams,
 *                State, multipliers, step parameters and save slot). Create as many as you want
 *                from one finalized model; they share nothing, so stepping one never changes
 *                another. A system stays valid after gebt_model_destroy().
 *
 * Usage sketch:
 *
 *     gebt_params params = {0};
 *     params.h.struct_size = sizeof params;
 *     params.h.abi_version = GEBT_ABI_VERSION;
 *     params.dynamic = 1; params.dt = 0.005; ...
 *
 *     gebt_model* model = NULL;
 *     if (gebt_model_create(&params, &model) != GEBT_OK) { ... }
 *     gebt_beam_input beam = {0};
 *     beam.h.struct_size = sizeof beam;
 *     beam.h.abi_version = GEBT_ABI_VERSION;
 *     ...
 *     size_t body = 0;
 *     if (gebt_model_add_beam(model, &beam, &body) != GEBT_OK) { ... }
 *     if (gebt_model_finalize(model) != GEBT_OK) { ... }
 *
 *     gebt_system* system = NULL;
 *     if (gebt_system_create(model, &system) != GEBT_OK) { ... }
 *     for (int step = 0; step < 200; ++step) {
 *         gebt_step_result result = {0};
 *         result.h.struct_size = sizeof result;
 *         result.h.abi_version = GEBT_ABI_VERSION;
 *         if (gebt_system_step(system, &result) != GEBT_OK) { ... }
 *         if (!result.converged) { ... }  // NOT an error: see below
 *     }
 *     gebt_node_data nodes[5];
 *     gebt_system_get_node_states(system, nodes, 0, 5, 0);
 *     ...
 *     gebt_system_destroy(system);
 *     gebt_model_destroy(model);
 *
 * ---------------------------------------------------------------------------------------------
 * CONVENTIONS (frozen, violating one is the usual way to get a wrong answer)
 * ---------------------------------------------------------------------------------------------
 *   quaternion        [w, x, y, z], scalar FIRST, unit norm.
 *   pose              7 doubles: [x, y, z, qw, qx, qy, qz].
 *   matrix6           36 doubles, ROW major: m[row][col] == flat[6*row + col]. Not 21 values:
 *                     the solver uses full 6x6 matrices and one of them (stiffness-proportional
 *                     damping D = diag(mu)*C) is genuinely non-symmetric.
 *   vectors           6 doubles; motion order [vx, vy, vz, wx, wy, wz], section order
 *                     [axial, shear1, shear2, bend1, bend2, torsion].
 *   loads             global frame; a positive component pulls the node towards +component.
 *   positions         metres. `s` is PARAMETRIC in [0, 1], never arc length.
 *   angles            radians.
 *   node arrays       AoS, one record per node, packed; a stride between records may be given.
 *
 * ---------------------------------------------------------------------------------------------
 * ERROR MODEL
 * ---------------------------------------------------------------------------------------------
 *   GEBT_OK (0)                        call completed; numeric conclusions are in out params.
 *   values < 0                         error.
 *   values > 0                         non-error status (reserved in v1).
 *
 * Non-convergence is NOT an error: gebt_system_step() returns GEBT_OK and reports it through
 * gebt_step_result.converged.
 *
 * Every failing call stores a human-readable message in the handle's last_error slot (a fixed
 * 1024-byte buffer owned by the handle, no allocation on the error path); a successful call
 * clears it. Read it with the two-stage pair
 *
 *     size_t needed = 0;
 *     gebt_model_last_error(model, NULL, 0, &needed);          // query only
 *     char* text = malloc(needed + 1);
 *     gebt_model_last_error(model, text, needed + 1, &needed); // full copy
 *
 *     *len always receives the complete message length (excluding the NUL).
 *     A short buffer is filled with cap-1 bytes plus a NUL and returns GEBT_SIZE_MISMATCH (-4);
 *     the buffer is still printable.
 *     A NULL handle reads/writes the thread-local fallback slot; see abi_error_model.md.
 *
 * Handles are NOT thread safe (their last_error and internal state are written). Different
 * handles created from the same model are independent and may be stepped concurrently.
 *
 * ---------------------------------------------------------------------------------------------
 * INTEGER TYPES / PLATFORM (v1)
 * ---------------------------------------------------------------------------------------------
 *   There is exactly one integer type on this surface: every integer FIELD of every struct is
 *   `size_t`, and every integer argument / out-parameter of every function is `size_t` (ids,
 *   counts, enum-like selectors, iteration counters, capacities). Nothing else is mixed in: no
 *   uint32_t, no uint64_t, no int fields. Sizes, indices and counts are what these fields hold, so
 *   malloc/offsetof/vector::size all agree with the ABI without casts.
 *
 *   The one deliberate exception is the STATUS of a call: `gebt_status` is a plain C `int`
 *   (0 == success, < 0 == error, > 0 == non-error status). The error model depends on signedness
 *   and must stay that way; see ERROR MODEL below.
 *
 *   Consequence: the layout depends on the width of size_t. ABI v1 is therefore frozen for
 *   64-bit platforms only (sizeof(size_t) == 8, i.e. LP64/LLP64). The header refuses to compile
 *   where that does not hold (static assertion at the bottom; the library asserts the same in
 *   src/api/c_api.cpp). There is no 32-bit variant of ABI v1, and adding one would be an ABI
 *   version bump, not a layout tweak.
 *
 * ---------------------------------------------------------------------------------------------
 * VERSIONING / LAYOUT FREEZE
 * ---------------------------------------------------------------------------------------------
 *   GEBT_ABI_VERSION 0x00010000. Descriptor structs start with gebt_header {struct_size,
 *   abi_version}; the CALLER fills both fields with sizeof and GEBT_ABI_VERSION. The library
 *   rejects a descriptor whose abi_version differs or whose struct_size is smaller than the
 *   version-1 size. New fields may only be appended at the tail.
 *
 *   Bulk record types (gebt_node_input / gebt_node_data / gebt_node_loads) carry NO version
 *   header: their layout is frozen for ABI v1; extending them means a new struct plus a new
 *   function name, never an in-place change. The single-constraint descriptor (gebt_constraint)
 *   DOES carry a gebt_header, like the other descriptors.
 *
 *   All structures below are 8-byte aligned with no implicit padding. Every integer field is
 *   size_t and v1 requires a 64-bit host, so the sizes are unconditional (they do not depend on
 *   pointer width beyond that requirement). Static assertions near the bottom pin the sizes.
 * ============================================================================================= */

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------------------------
 * ABI version and status codes
 * ------------------------------------------------------------------------------------------- */

#define GEBT_ABI_VERSION 0x00010000u

/** Return the ABI version this library was compiled against: always GEBT_ABI_VERSION. */
size_t gebt_abi_version(void);

/**
 * Status code. Always a plain C `int`: `0` success, `< 0` error, `> 0` non-error status. The
 * values are frozen: they never change meaning and are never reused; new error codes are
 * appended from -9 and new non-error statuses from +2.
 */
typedef int gebt_status;

enum {
    GEBT_OK = 0,                   /**< call completed; check out params for the numeric result */
    GEBT_NOT_CONVERGED = 1,        /**< non-error: solve finished without convergence (reserved for
                                        a future single-value convenience entry point; in v1
                                        convergence is reported in gebt_step_result.converged) */
    GEBT_INVALID_ARGUMENT = -1,    /**< caller input is self-inconsistent (element order 0, fewer
                                        than two reference-axis points, no section, bad enum, ...) */
    GEBT_OUT_OF_RANGE = -2,        /**< index or numeric domain out of range (node id, constraint
                                        id, first/count, a non-positive time step or tolerance) */
    GEBT_INVALID_STATE = -3,       /**< call is legal but the object is in the wrong phase (NULL
                                        handle, model not finalized, restore without save) */
    GEBT_SIZE_MISMATCH = -4,       /**< caller buffer too small (message truncated, array too
                                        short); the required length is reported */
    GEBT_LINEAR_SOLVE_FAILED = -5, /**< reserved: a linear solve failed. v1 has no reliable signal
                                        for it (gebt_step_result.linear_solve_failed is always 0:
                                        the C++ facade does not expose the factorization flag yet) */
    GEBT_OOM = -6,                 /**< std::bad_alloc (out of memory) */
    GEBT_INTERNAL = -7,            /**< unexpected internal exception */
    GEBT_MODEL_FROZEN = -8         /**< model_add_* after a successful gebt_model_finalize() */
};

/** Size of the per-handle last_error buffer, including the terminating NUL. */
#define GEBT_ERROR_MESSAGE_MAX 1024

/* ---------------------------------------------------------------------------------------------
 * Descriptor / value structs
 * ------------------------------------------------------------------------------------------- */

/** Version header for descriptor structs. First field of every descriptor. 16 B. */
typedef struct {
    size_t struct_size; /**< @0 sizeof(the enclosing struct); filled by the caller */
    size_t abi_version; /**< @8 GEBT_ABI_VERSION; filled by the caller */
} gebt_header;

/** 3-vector: position, direction, or offset. 24 B. */
typedef struct {
    double v[3];
} gebt_vec3;

/** 6-vector. 48 B. */
typedef struct {
    double v[6];
} gebt_vec6;

/** 7-component pose [x, y, z, qw, qx, qy, qz]. 56 B. */
typedef struct {
    double p[7];
} gebt_pose;

/** 6x6 matrix, ROW major: m[row][col] == flat[6*row + col]. 288 B. */
typedef struct {
    double m[6][6];
} gebt_matrix6;

/** Element of a 6x6 matrix (row, column), no bounds checking. */
static __inline double gebt_matrix6_at(const gebt_matrix6* matrix, int row, int col) {
    return matrix->m[row][col];
}

/**
 * One node of a beam's initial displacement field. 216 B.
 *
 * v1 beam construction (gebt_beam_input) derives every node from the reference axis, so this
 * struct is not consumed by any v1 entry point; it is declared because it is part of the frozen
 * v1 layout and is the record a future explicit node-batch entry point will take.
 */
typedef struct {
    gebt_pose x0;    /**< @0   reference pose [x, y, z, qw, qx, qy, qz] (geometry, not state) */
    gebt_pose u0;    /**< @56  initial displacement + rotation, w first */
    double v0[6];    /**< @112 [vx, vy, vz, wx, wy, wz] */
    double vd0[6];   /**< @160 [ax, ay, az, alpha_x, alpha_y, alpha_z] */
    double s;        /**< @208 parametric location in [0, 1] */
} gebt_node_input;

/**
 * One node of state output. 264 B. Written by gebt_system_get_node_states().
 */
typedef struct {
    size_t id;               /**< @0   node index */
    gebt_pose position;      /**< @8   global absolute pose [x, y, z, qw, qx, qy, qz] */
    gebt_pose displacement;  /**< @64  displacement + rotation relative to the reference, w first */
    double velocity[6];      /**< @120 */
    double acceleration[6];  /**< @168 */
    double loads[6];         /**< @216 global [Fx, Fy, Fz, Mx, My, Mz] currently applied to the node */
} gebt_node_data;

/**
 * External load of one node, global frame. 48 B.
 * gebt_system_set_node_loads() ASSIGNS (it does not accumulate).
 */
typedef struct {
    double loads[6];
} gebt_node_loads;

/**
 * One user section: material-frame 6x6 mass (per unit length) and stiffness matrices at s. 600 B.
 * Supplied through gebt_beam_input; v1 has no separate add-section entry point.
 */
typedef struct {
    gebt_header h;          /**< @0   struct_size = 600, abi_version = GEBT_ABI_VERSION */
    double s;               /**< @16  parametric location in [0, 1] */
    gebt_matrix6 mass;      /**< @24  M*, material frame, per unit length */
    gebt_matrix6 stiffness; /**< @312 C*, material frame */
} gebt_section;

/**
 * One beam body. Describes the reference axis (sparse keypoints are fitted by the library), the
 * sections, the quadrature, stiffness-proportional damping and the root boundary condition.
 * 352 B.
 */
typedef struct {
    gebt_header h;                /**< @0   struct_size = 352, abi_version = GEBT_ABI_VERSION */

    size_t element_order;         /**< @16  spectral order p -> p + 1 nodes; must be >= 1 */

    size_t quadrature_rule;       /**< @24  0 = GaussLegendre, 1 = GaussLobatto */
    size_t quadrature_style;      /**< @32  0 = Segmented, 1 = WholeBeam */

    size_t section_refinement;    /**< @40  extra quadrature points between user sections */

    double mu[6];                 /**< @48  stiffness-proportional damping coefficients */

    size_t root_kind;             /**< @96  0 = Free, 1 = Fixed, 2 = Prescribed */

    gebt_pose root_u;             /**< @104 root_kind == 2: enforced root displacement
                                       [dx, dy, dz, qw, qx, qy, qz]; identity == clamped */
    gebt_pose root_position;      /**< @160 whole-beam placement: translate + rotate the fitted
                                       reference line; [x, y, z, qw, qx, qy, qz] */
    gebt_vec6 root_velocity;      /**< @216 initial root velocity [vx, vy, vz, wx, wy, wz] */
    gebt_vec6 root_acceleration;  /**< @264 initial root acceleration [ax, ay, az, ax, ay, az] */

    const double* ref_s;          /**< @312 n_ref parametric keypoint locations, non-decreasing,
                                       first 0, last 1 */
    const double* ref_pts;        /**< @320 n_ref * 3 global keypoint coordinates (x, y, z) */
    size_t n_ref;                 /**< @328 number of reference-axis keypoints; must be >= 2 */

    const gebt_section* sections; /**< @336 n_sections section descriptors, s strictly
                                       ascending */
    size_t n_sections;            /**< @344 number of sections; must be >= 1 */
} gebt_beam_input;

/**
 * Solver / analysis parameters. 96 B.
 *
 * v1 applies these to a model (gebt_model_create / gebt_model_set_params) before
 * gebt_model_finalize; every system created from that model snapshots them.
 */
typedef struct {
    gebt_header h;               /**< @0  struct_size = 96, abi_version = GEBT_ABI_VERSION */
    size_t dynamic;              /**< @16 0 = static (quasi-static) solve, nonzero = dynamic
                                      (generalized-alpha) solve */
    double dt;                   /**< @24 time step, seconds; must be finite and > 0 */
    double rho_inf;              /**< @32 generalized-alpha damping parameter in [0, 1] */
    double atol;                 /**< @40 absolute convergence tolerance, >= 0 */
    double rtol;                 /**< @48 relative convergence tolerance, >= 0 */
    size_t max_iter;             /**< @56 maximum Newton iterations per step */
    size_t static_load_retries;  /**< @64 static load-bisection attempts; must be >= 1 */
    gebt_vec3 gravity;           /**< @72 gravity vector, m/s^2 (default zero) */
} gebt_params;

/**
 * Result of the most recent gebt_system_step(). 80 B.
 *
 * The caller fills h.struct_size = sizeof(gebt_step_result) and h.abi_version = GEBT_ABI_VERSION.
 * `converged == 0` is a PHYSICAL outcome, not an error: the call still returns GEBT_OK.
 */
typedef struct {
    gebt_header h;               /**< @0  struct_size = 80, abi_version = GEBT_ABI_VERSION */
    size_t converged;            /**< @16 1 = converged at full load, 0 = not converged */
    size_t linear_solve_failed;  /**< @24 v1: always 0 -- the C++ facade does not expose the
                                      linear-solve status (see docs/abi_overview.md) */
    size_t iterations;           /**< @32 Newton iterations of the last attempt */
    size_t solve_attempts;       /**< @40 number of Newton solves attempted by the static
                                      bisection (always 1 for a dynamic step) */
    double load_factor;          /**< @48 load factor the returned state corresponds to (1.0 on
                                      success) */
    double* err_buf;             /**< @56 caller buffer for the convergence-error history; may be
                                      NULL to query only */
    size_t err_cap;              /**< @64 capacity of err_buf in doubles */
    size_t* err_len;             /**< @72 receives the full number of convergence-error entries;
                                      may be NULL */
} gebt_step_result;

/**
 * One constraint. 152 B. Descriptor: carries the gebt_header like the other descriptors (the
 * header is validated by gebt_model_add_constraint).
 *
 * kind 0 = Fixed, 1 = Prescribed, 2 = RigidJoint, 3 = RevoluteJoint.
 *
 *   Fixed, Prescribed   use node_a only (node_b is ignored).
 *   RigidJoint          welds node_b onto node_a; the reference offset X0 is derived from the
 *                       reference node positions unless derive_offset == 0.
 *   RevoluteJoint       hinge between node_a and node_b about `axis`, expressed in the base
 *                       node's reference frame (need not be normalised); X0 is derived the same
 *                       way.
 *
 * All members are 8-byte aligned, so there is no padding.
 */
typedef struct {
    gebt_header h;             /**< @0    struct_size = 152, abi_version = GEBT_ABI_VERSION */
    size_t kind;               /**< @16   0..3 */
    size_t derive_offset;      /**< @24   nonzero (default) = derive X0 from reference geometry,
                                    0 = use `offset` verbatim */
    size_t node_a;             /**< @32   Fixed/Prescribed node; joint base node */
    size_t node_b;             /**< @40   joint target node (ignored for Fixed/Prescribed) */
    gebt_vec3 offset;          /**< @48   global-frame reference offset X0 */
    gebt_vec3 axis;            /**< @72   hinge axis, base node reference frame */
    gebt_vec3 prescribed_u;    /**< @96   Prescribed: enforced relative displacement */
    double prescribed_q[4];    /**< @120  Prescribed: enforced relative rotation, [w, x, y, z] */
} gebt_constraint;

/* ---------------------------------------------------------------------------------------------
 * Opaque handles
 * ------------------------------------------------------------------------------------------- */

typedef struct gebt_model gebt_model;   /**< geometry/topology/constraint definitions */
typedef struct gebt_system gebt_system; /**< one simulation; snapshot of a finalized model */

/* ---------------------------------------------------------------------------------------------
 * model: build once, then finalize and freeze
 * ------------------------------------------------------------------------------------------- */

/**
 * Creates an empty model.
 *
 * @param params  solver parameters for the model; NULL selects the documented defaults
 *                (dynamic, dt = 0.01, rho_inf = 0, max_iter = 10, atol = 1e-5, rtol = 1e-3,
 *                static_load_retries = 20, gravity = {0, 0, 0}).
 * @param out     receives the new handle; set to NULL on failure.
 * @return GEBT_OK, GEBT_INVALID_ARGUMENT (bad params descriptor), GEBT_OOM, GEBT_INTERNAL.
 */
gebt_status gebt_model_create(const gebt_params* params, gebt_model** out);

/** Destroys a model. NULL is a no-op; systems already created from it stay valid. */
gebt_status gebt_model_destroy(gebt_model* model);

/**
 * Deep-copies a model (including its frozen flag and constraint list). The clone is independent
 * of the original.
 */
gebt_status gebt_model_clone(const gebt_model* model, gebt_model** out);

/**
 * Replaces all solver/analysis parameters of a writable model.
 * @return GEBT_OK, GEBT_INVALID_ARGUMENT, GEBT_OUT_OF_RANGE (bad dt/rho_inf/tolerance),
 *         GEBT_MODEL_FROZEN after finalize.
 */
gebt_status gebt_model_set_params(gebt_model* model, const gebt_params* params);

/** Sets the model gravity vector. @return GEBT_MODEL_FROZEN after finalize. */
gebt_status gebt_model_set_gravity(gebt_model* model, const gebt_vec3* gravity);

/**
 * Appends one beam body (bodies must be added in order).
 *
 * @param desc the beam descriptor; h.struct_size = sizeof(gebt_beam_input) and
 *             h.abi_version = GEBT_ABI_VERSION are required.
 * @param body receives the body index (0-based, in add order).
 * @return GEBT_OK, GEBT_INVALID_ARGUMENT (malformed descriptor: element_order 0, < 2 reference
 *         points, no sections, unknown enum value, NULL array pointer), GEBT_MODEL_FROZEN.
 */
gebt_status gebt_model_add_beam(gebt_model* model, const gebt_beam_input* desc,
                                size_t* body);

/**
 * Appends one constraint. Node ids refer to the full model numbering, which is only known after
 * all beams have been added, so out-of-range nodes are reported by gebt_model_finalize().
 *
 * The descriptor header is validated: h.struct_size = sizeof(gebt_constraint) and
 * h.abi_version = GEBT_ABI_VERSION are required.
 *
 * @param id receives the model-level constraint index (0-based, in add order); this is the id
 *           accepted by gebt_system_set_prescribed().
 * @return GEBT_OK, GEBT_INVALID_ARGUMENT (malformed descriptor: bad header or unknown kind),
 *         GEBT_MODEL_FROZEN.
 */
gebt_status gebt_model_add_constraint(gebt_model* model, const gebt_constraint* constraint,
                                      size_t* id);

/**
 * Freezes the model: builds the whole discrete model once (reference-line fit, sections,
 * quadrature, node numbering, constraints) for validation and records the node count. After a
 * successful call every model_add_* and model_set_* returns GEBT_MODEL_FROZEN, and
 * gebt_system_create() may be called any number of times. Calling it again is a no-op returning
 * GEBT_OK.
 *
 * @return GEBT_OK, GEBT_INVALID_ARGUMENT (any beam is self-inconsistent), GEBT_OUT_OF_RANGE (a
 *         constraint names a node that does not exist), GEBT_INVALID_STATE (no beam body),
 *         GEBT_OOM, GEBT_INTERNAL.
 */
gebt_status gebt_model_finalize(gebt_model* model);

/** Number of nodes in the finalized model; 0 if the model is not finalized (or is NULL). */
size_t gebt_model_num_nodes(const gebt_model* model);

/**
 * Copies the model's last error message (see the ERROR MODEL section).
 * @param buf  destination; NULL with cap == 0 queries the length only.
 * @param cap  destination capacity in bytes.
 * @param len  receives the complete message length excluding the NUL; may be NULL.
 * @return GEBT_OK, GEBT_SIZE_MISMATCH (truncated to cap-1 bytes, still NUL terminated),
 *         GEBT_INVALID_ARGUMENT (buf NULL with cap != 0, or cap == 0 with buf non-NULL).
 */
gebt_status gebt_model_last_error(const gebt_model* model, char* buf, size_t cap, size_t* len);

/* ---------------------------------------------------------------------------------------------
 * system: one simulation, private snapshot of a finalized model
 * ------------------------------------------------------------------------------------------- */

/**
 * Builds a system from a finalized model. The system deep-copies the model, so later
 * gebt_model_destroy() is safe and systems never share state.
 *
 * @return GEBT_OK, GEBT_INVALID_STATE (NULL or invalid model handle, model not finalized),
 *         GEBT_OUT_OF_RANGE / GEBT_INVALID_ARGUMENT (a stored constraint cannot be applied),
 *         GEBT_OOM, GEBT_INTERNAL.
 */
gebt_status gebt_system_create(const gebt_model* model, gebt_system** out);

/** Destroys a system. NULL is a no-op. */
gebt_status gebt_system_destroy(gebt_system* system);

/**
 * Advances the solution by one step.
 *
 * Non-convergence is not an error: the status is GEBT_OK and result->converged == 0 (for a static
 * step the state is then rolled back to the last converged configuration, as documented in the
 * C++ facade).
 *
 * result->err_buf/err_cap receive the convergence-error history of the last attempt (may be NULL
 * to query only; err_len always receives the full count). A short err_buf returns
 * GEBT_SIZE_MISMATCH after the step has been taken; result remains fully populated.
 *
 * @return GEBT_OK, GEBT_INVALID_STATE, GEBT_INVALID_ARGUMENT (bad result descriptor / NULL),
 *         GEBT_SIZE_MISMATCH, GEBT_OOM, GEBT_INTERNAL.
 */
gebt_status gebt_system_step(gebt_system* system, gebt_step_result* result);

/**
 * Assigns (replaces) the external load of one node. `loads` is global [Fx, Fy, Fz, Mx, My, Mz].
 * @return GEBT_OUT_OF_RANGE if node is not a node of this system.
 */
gebt_status gebt_system_set_node_load(gebt_system* system, size_t node, const double loads[6]);

/** Adds to (accumulates) the external load of one node. Same conventions as set_node_load. */
gebt_status gebt_system_add_node_load(gebt_system* system, size_t node, const double loads[6]);

/**
 * Bulk ASSIGNMENT of node loads.
 *
 * @param loads        first record; records are packed internally.
 * @param first        index of the first node to write.
 * @param count        number of nodes to write.
 * @param stride_bytes distance between consecutive records; 0 means sizeof(gebt_node_loads).
 *                     Non-zero must be a multiple of 8 and at least sizeof(gebt_node_loads).
 * @return GEBT_OK, GEBT_OUT_OF_RANGE (node range), GEBT_SIZE_MISMATCH (bad stride),
 *         GEBT_INVALID_ARGUMENT (NULL buffer with count != 0).
 */
gebt_status gebt_system_set_node_loads(gebt_system* system, const gebt_node_loads* loads,
                                       size_t first, size_t count, size_t stride_bytes);

/** Zeroes every node's external load. */
gebt_status gebt_system_clear_loads(gebt_system* system);

/**
 * Copies the current node states into a caller-supplied AoS buffer.
 *
 * @param out          destination; must hold `count` records of stride `stride_bytes`.
 * @param first        index of the first node to read.
 * @param count        number of nodes to read (may be 0).
 * @param stride_bytes distance between consecutive records; 0 means sizeof(gebt_node_data).
 *                     Non-zero must be a multiple of 8 and at least sizeof(gebt_node_data), so
 *                     `stride == 2*sizeof(record)` writes arr[::2].
 * @return GEBT_OK, GEBT_OUT_OF_RANGE (node range), GEBT_SIZE_MISMATCH (bad stride),
 *         GEBT_INVALID_ARGUMENT (NULL buffer with count != 0).
 */
gebt_status gebt_system_get_node_states(const gebt_system* system, gebt_node_data* out,
                                        size_t first, size_t count, size_t stride_bytes);

/**
 * Updates a Prescribed constraint's enforced relative displacement at run time.
 *
 * @param constraint model-level constraint id (the value returned by
 *                   gebt_model_add_constraint).
 * @param u          [dx, dy, dz, qw, qx, qy, qz] relative to the reference configuration.
 * @return GEBT_OK, GEBT_OUT_OF_RANGE (no such constraint, or it is not Prescribed).
 */
gebt_status gebt_system_set_prescribed(gebt_system* system, size_t constraint,
                                       const gebt_pose* u);

/**
 * Copies the constraint multipliers (constraint-row loads).
 *
 * Two-stage: call with buf == NULL / cap == 0 to query the row count in *n, then with a buffer of
 * at least *n doubles. Rows are ordered root boundary conditions first (in body order), then the
 * model-level constraints in add order; use gebt_system_num_constraint_rows() for the total.
 *
 * @param n receives the complete row count; may be NULL only when buf != NULL (a pure query
 *          needs it).
 * @return GEBT_OK, GEBT_SIZE_MISMATCH (cap too small; *n holds the required count),
 *         GEBT_INVALID_ARGUMENT.
 */
gebt_status gebt_system_get_constraint_loads(const gebt_system* system, double* buf, size_t cap,
                                             size_t* n);

/** Saves the complete state (motion, multipliers, prescribed values) for a later restore. */
gebt_status gebt_system_save(gebt_system* system);

/** Restores the state saved by the last gebt_system_save(). @return GEBT_INVALID_STATE if never
 *  saved. */
gebt_status gebt_system_restore(gebt_system* system);

/** Number of nodes in this system (0 for NULL/invalid handle). */
size_t gebt_system_num_nodes(const gebt_system* system);

/** Number of constraint rows (= size of the multiplier vector) in this system. */
size_t gebt_system_num_constraint_rows(const gebt_system* system);

/** Simulation time = time_step_index * dt, seconds. */
double gebt_system_time(const gebt_system* system);

/** Number of steps taken so far. */
size_t gebt_system_time_step_index(const gebt_system* system);

/** Copies this system's last error message. Same contract as gebt_model_last_error(). */
gebt_status gebt_system_last_error(const gebt_system* system, char* buf, size_t cap, size_t* len);

#ifdef __cplusplus
} /* extern "C" */
#endif

/* =============================================================================================
 * Layout freeze checks. `_Static_assert` is C11; C++ users (and the library itself) assert the
 * same numbers in src/api/c_api.cpp.
 *
 * Every integer field is `size_t`, so the sizes below are the frozen ABI v1 layout on the only
 * platform v1 supports: 64-bit (sizeof(size_t) == 8). The first assertion states that
 * requirement; on any other platform this header does not compile, on purpose.
 * ============================================================================================= */
#if defined(__STDC_VERSION__) && (__STDC_VERSION__ >= 201112L)
_Static_assert(sizeof(size_t) == 8, "libgebt C ABI v1 requires a 64-bit platform (sizeof(size_t) == 8)");

_Static_assert(sizeof(gebt_header) == 16, "gebt_header must be 16 bytes");
_Static_assert(sizeof(gebt_vec3) == 24, "gebt_vec3 must be 24 bytes");
_Static_assert(sizeof(gebt_vec6) == 48, "gebt_vec6 must be 48 bytes");
_Static_assert(sizeof(gebt_pose) == 56, "gebt_pose must be 56 bytes");
_Static_assert(sizeof(gebt_matrix6) == 288, "gebt_matrix6 must be 288 bytes");
_Static_assert(sizeof(gebt_node_input) == 216, "gebt_node_input must be 216 bytes");
_Static_assert(sizeof(gebt_node_data) == 264, "gebt_node_data must be 264 bytes");
_Static_assert(sizeof(gebt_node_loads) == 48, "gebt_node_loads must be 48 bytes");
_Static_assert(sizeof(gebt_section) == 600, "gebt_section must be 600 bytes");
_Static_assert(sizeof(gebt_constraint) == 152, "gebt_constraint must be 152 bytes");
_Static_assert(sizeof(gebt_params) == 96, "gebt_params must be 96 bytes");
_Static_assert(sizeof(gebt_beam_input) == 352, "gebt_beam_input must be 352 bytes");
_Static_assert(sizeof(gebt_step_result) == 80, "gebt_step_result must be 80 bytes");

_Static_assert(_Alignof(gebt_header) == 8, "gebt_header alignment");
_Static_assert(_Alignof(gebt_vec3) == 8, "gebt_vec3 alignment");
_Static_assert(_Alignof(gebt_node_data) == 8, "gebt_node_data alignment");
_Static_assert(_Alignof(gebt_constraint) == 8, "gebt_constraint alignment");

_Static_assert(offsetof(gebt_header, abi_version) == 8, "gebt_header.abi_version offset");
_Static_assert(offsetof(gebt_node_input, x0) == 0, "gebt_node_input.x0 offset");
_Static_assert(offsetof(gebt_node_input, u0) == 56, "gebt_node_input.u0 offset");
_Static_assert(offsetof(gebt_node_input, v0) == 112, "gebt_node_input.v0 offset");
_Static_assert(offsetof(gebt_node_input, vd0) == 160, "gebt_node_input.vd0 offset");
_Static_assert(offsetof(gebt_node_input, s) == 208, "gebt_node_input.s offset");
_Static_assert(offsetof(gebt_node_data, id) == 0, "gebt_node_data.id offset");
_Static_assert(offsetof(gebt_node_data, position) == 8, "gebt_node_data.position offset");
_Static_assert(offsetof(gebt_node_data, displacement) == 64, "gebt_node_data.displacement offset");
_Static_assert(offsetof(gebt_node_data, velocity) == 120, "gebt_node_data.velocity offset");
_Static_assert(offsetof(gebt_node_data, acceleration) == 168, "gebt_node_data.acceleration offset");
_Static_assert(offsetof(gebt_node_data, loads) == 216, "gebt_node_data.loads offset");

_Static_assert(offsetof(gebt_section, s) == 16, "gebt_section.s offset");
_Static_assert(offsetof(gebt_section, mass) == 24, "gebt_section.mass offset");
_Static_assert(offsetof(gebt_section, stiffness) == 312, "gebt_section.stiffness offset");

_Static_assert(offsetof(gebt_beam_input, element_order) == 16, "gebt_beam_input.element_order offset");
_Static_assert(offsetof(gebt_beam_input, quadrature_rule) == 24, "gebt_beam_input.quadrature_rule offset");
_Static_assert(offsetof(gebt_beam_input, quadrature_style) == 32, "gebt_beam_input.quadrature_style offset");
_Static_assert(offsetof(gebt_beam_input, section_refinement) == 40, "gebt_beam_input.section_refinement offset");
_Static_assert(offsetof(gebt_beam_input, mu) == 48, "gebt_beam_input.mu offset");
_Static_assert(offsetof(gebt_beam_input, root_kind) == 96, "gebt_beam_input.root_kind offset");
_Static_assert(offsetof(gebt_beam_input, root_u) == 104, "gebt_beam_input.root_u offset");
_Static_assert(offsetof(gebt_beam_input, root_position) == 160, "gebt_beam_input.root_position offset");
_Static_assert(offsetof(gebt_beam_input, root_velocity) == 216, "gebt_beam_input.root_velocity offset");
_Static_assert(offsetof(gebt_beam_input, root_acceleration) == 264, "gebt_beam_input.root_acceleration offset");
_Static_assert(offsetof(gebt_beam_input, ref_s) == 312, "gebt_beam_input.ref_s offset");
_Static_assert(offsetof(gebt_beam_input, ref_pts) == 320, "gebt_beam_input.ref_pts offset");
_Static_assert(offsetof(gebt_beam_input, n_ref) == 328, "gebt_beam_input.n_ref offset");
_Static_assert(offsetof(gebt_beam_input, sections) == 336, "gebt_beam_input.sections offset");
_Static_assert(offsetof(gebt_beam_input, n_sections) == 344, "gebt_beam_input.n_sections offset");

_Static_assert(offsetof(gebt_params, dynamic) == 16, "gebt_params.dynamic offset");
_Static_assert(offsetof(gebt_params, dt) == 24, "gebt_params.dt offset");
_Static_assert(offsetof(gebt_params, rho_inf) == 32, "gebt_params.rho_inf offset");
_Static_assert(offsetof(gebt_params, atol) == 40, "gebt_params.atol offset");
_Static_assert(offsetof(gebt_params, rtol) == 48, "gebt_params.rtol offset");
_Static_assert(offsetof(gebt_params, max_iter) == 56, "gebt_params.max_iter offset");
_Static_assert(offsetof(gebt_params, static_load_retries) == 64, "gebt_params.static_load_retries offset");
_Static_assert(offsetof(gebt_params, gravity) == 72, "gebt_params.gravity offset");

_Static_assert(offsetof(gebt_step_result, converged) == 16, "gebt_step_result.converged offset");
_Static_assert(offsetof(gebt_step_result, linear_solve_failed) == 24, "gebt_step_result.linear_solve_failed offset");
_Static_assert(offsetof(gebt_step_result, iterations) == 32, "gebt_step_result.iterations offset");
_Static_assert(offsetof(gebt_step_result, solve_attempts) == 40, "gebt_step_result.solve_attempts offset");
_Static_assert(offsetof(gebt_step_result, load_factor) == 48, "gebt_step_result.load_factor offset");
_Static_assert(offsetof(gebt_step_result, err_buf) == 56, "gebt_step_result.err_buf offset");
_Static_assert(offsetof(gebt_step_result, err_cap) == 64, "gebt_step_result.err_cap offset");
_Static_assert(offsetof(gebt_step_result, err_len) == 72, "gebt_step_result.err_len offset");

_Static_assert(offsetof(gebt_constraint, kind) == 16, "gebt_constraint.kind offset");
_Static_assert(offsetof(gebt_constraint, derive_offset) == 24, "gebt_constraint.derive_offset offset");
_Static_assert(offsetof(gebt_constraint, node_a) == 32, "gebt_constraint.node_a offset");
_Static_assert(offsetof(gebt_constraint, node_b) == 40, "gebt_constraint.node_b offset");
_Static_assert(offsetof(gebt_constraint, offset) == 48, "gebt_constraint.offset offset");
_Static_assert(offsetof(gebt_constraint, axis) == 72, "gebt_constraint.axis offset");
_Static_assert(offsetof(gebt_constraint, prescribed_u) == 96, "gebt_constraint.prescribed_u offset");
_Static_assert(offsetof(gebt_constraint, prescribed_q) == 120, "gebt_constraint.prescribed_q offset");
#endif /* C11 */

#endif /* GEBT_GEBT_C_H */
