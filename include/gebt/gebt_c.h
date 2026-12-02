#ifndef GEBT_GEBT_C_H
#define GEBT_GEBT_C_H
/* =============================================================================================
 * libgebt C ABI -- version 1.3
 *   beams (fitted reference axis or EXPLICIT nodes + quadrature, with reference twist),
 *   standalone nodes, point masses, springs,
 *   Fixed / Prescribed / RigidJoint / RevoluteJoint / RotationControl / SphericalJoint /
 *   RevoluteJointTorque constraints,
 *   structural (mass / stiffness / damping) matrix export, per-node initial velocity/acceleration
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
 *   GEBT_ABI_VERSION 0x00010003 (ABI v1.3). Descriptor structs start with gebt_header {struct_size,
 *   abi_version}; the CALLER fills both fields with sizeof and GEBT_ABI_VERSION. The library
 *   rejects a descriptor whose abi_version differs or whose struct_size is smaller than the
 *   current version's size. New fields may only be appended at the tail.
 *
 *   v1.3 APPENDS to v1.2, it does not renumber anything: gebt_beam_input gains `nodes`, `n_nodes`,
 *   `quadrature` and `n_quadrature` at offsets 384/392/400/408 (384 -> 416 B), and the new value
 *   type gebt_quadrature_point {xi, weight} (16 B) is the explicit-geometry quadrature record. A
 *   non-zero `n_nodes` (>= 2) switches that beam body to EXPLICIT GEOMETRY: the caller supplies
 *   the final discretisation and the library uses it verbatim instead of fitting a reference
 *   axis. This mirrors the C++ facade's api::BeamInput::nodes / api::BeamInput::quadrature and
 *   BeamBuilder::SetExplicitNodes / SetExplicitQuadrature; no function is added or renamed.
 *
 *   v1.2 APPENDS to v1.1, it does not renumber anything: gebt_beam_input gains `ref_twist_s`,
 *   `ref_twist` and `n_twist` at offsets 360/368/376 (360 -> 384 B); gebt_constraint.kind accepts
 *   the appended values 5 (SphericalJoint, 3 rows) and 6 (RevoluteJointTorque, 5 rows + a torque
 *   signal) with NO layout change; and four entry points are added: gebt_system_matrix_dimension,
 *   gebt_system_copy_structural_matrices, gebt_system_set_node_velocity and
 *   gebt_system_set_node_acceleration.
 *
 *   v1.1 APPENDED to v1.0: gebt_beam_input gained `root_velocity_sets_acceleration` at offset 352
 *   (352 -> 360 B) and gebt_constraint gained `control` at offset 152 (152 -> 160 B); two
 *   descriptors (gebt_mass_element, gebt_spring_element) and four entry points were added. The
 *   bulk record type gebt_node_input (216 B), which v1.0 declared but no entry point consumed, is
 *   the input of gebt_model_add_node() and (v1.3) of the explicit beam node list.
 *
 *   A v1.0 / v1.1 / v1.2 caller must be rebuilt against this header: its descriptor structs are
 *   smaller and it reports an older abi_version, which every gebt_*_add_* / gebt_model_set_* /
 *   gebt_system_step entry point rejects with GEBT_INVALID_ARGUMENT. ABI v1 was never released, so
 *   there is no compatibility burden to carry: recompile against this header.
 *
 *   Bulk record types (gebt_node_input / gebt_node_data / gebt_node_loads) carry NO version
 *   header: their layout is frozen for ABI v1; extending them means a new struct plus a new
 *   function name, never an in-place change. Every descriptor (gebt_section, gebt_beam_input,
 *   gebt_constraint, gebt_mass_element, gebt_spring_element, gebt_params, gebt_step_result)
 *   carries a gebt_header.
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

#define GEBT_ABI_VERSION 0x00010003u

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
 * One node: the input of gebt_model_add_node() (a STANDALONE node, v1.1) and one record of
 * gebt_beam_input.nodes (an EXPLICIT beam node, v1.3). 216 B, no gebt_header.
 *
 * The motion half is stored verbatim in both uses -- no rigid-body field is derived from a root,
 * because a standalone node has no root and an explicit beam node carries the caller's final
 * discretisation:
 *
 *     x0    reference pose [x, y, z, qw, qx, qy, qz]  (geometry, not state)
 *     u0    initial displacement + rotation relative to x0, w first
 *     v0    initial velocity [vx, vy, vz, wx, wy, wz], global frame
 *     vd0   initial acceleration [ax, ay, az, alpha_x, alpha_y, alpha_z], global frame
 *     s     parametric coordinate, in [0, 1], meaning depends on the use:
 *             gebt_model_add_node()        IGNORED (a standalone node belongs to no element; set 0)
 *             gebt_beam_input.nodes        the node's ELEMENT parameter coordinate, xi = 2 s - 1
 *                                          (the list must be non-decreasing; equal neighbours are
 *                                          accepted). The C record has always carried it at the
 *                                          same offset as api::NodeInput::s, which is why the
 *                                          explicit path can copy the record straight through.
 *
 * A zero-initialised u0 is the identity rotation on input (see api::NodeInput); v0/vd0 are used as
 * given. This record carries NO gebt_header: its layout is frozen (see VERSIONING above).
 */
typedef struct {
    gebt_pose x0;    /**< @0   reference pose [x, y, z, qw, qx, qy, qz] (geometry, not state) */
    gebt_pose u0;    /**< @56  initial displacement + rotation, w first */
    double v0[6];    /**< @112 [vx, vy, vz, wx, wy, wz] */
    double vd0[6];   /**< @160 [ax, ay, az, alpha_x, alpha_y, alpha_z] */
    double s;        /**< @208 standalone node: ignored; explicit beam node: element coordinate in
                          [0, 1] (xi = 2s - 1), non-decreasing across gebt_beam_input.nodes */
} gebt_node_input;

/**
 * One EXPLICIT quadrature point (v1.3): {abscissa in the element domain [-1, 1], weight}. 16 B.
 *
 * The element of gebt_beam_input.quadrature, i.e. the C form of api::BeamInput::quadrature's
 * std::array<double, 2>. The points are used verbatim, in the order given: no GL/GLL generator
 * runs, nothing is reordered or scaled. This is why a numpy (N, 2) float64 array can be pointed at
 * directly (see docs/abi_array_layout.md).
 */
typedef struct {
    double xi;     /**< @0 abscissa in [-1, 1] (the element's own coordinate) */
    double weight; /**< @8 integration weight */
} gebt_quadrature_point;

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
 * One beam body. Describes either the reference axis (sparse keypoints are fitted by the library)
 * or an EXPLICIT node/quadrature discretisation (v1.3), plus the reference twist, the sections,
 * the quadrature rule, stiffness-proportional damping and the root boundary condition.
 * 416 B (v1.3; 384 B in v1.2, 360 B in v1.1).
 */
typedef struct {
    gebt_header h;                /**< @0   struct_size = 416, abi_version = GEBT_ABI_VERSION */

    size_t element_order;         /**< @16  spectral order p -> p + 1 nodes; must be >= 1
                                       (fitted path; IGNORED when n_nodes >= 2) */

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
    gebt_vec6 root_acceleration;  /**< @264 initial root acceleration
                                       [ax, ay, az, alpha_x, alpha_y, alpha_z] */

    const double* ref_s;          /**< @312 n_ref parametric keypoint locations, non-decreasing,
                                       first 0, last 1 */
    const double* ref_pts;        /**< @320 n_ref * 3 global keypoint coordinates (x, y, z) */
    size_t n_ref;                 /**< @328 number of reference-axis keypoints; must be >= 2 */

    const gebt_section* sections; /**< @336 n_sections section descriptors, s strictly
                                       ascending */
    size_t n_sections;            /**< @344 number of sections; must be >= 1 */

    /**
     * @352 v1.1: how root_velocity translates into every node's INITIAL ACCELERATION.
     *
     *   0 (velocity-only)      v0 = root_velocity + w x r;  vd0 = root_acceleration + alpha x r
     *                           (no centripetal term). With a zero root_acceleration the whole
     *                           nodal acceleration starts at exactly zero.
     *   nonzero (v1.0 field)    v0 = root_velocity + w x r;  vd0 = root_acceleration + alpha x r
     *                           + w x (w x r)   -- the full rigid-body field
     *
     * r = node reference position minus the root position, w/alpha are the root angular
     * velocity/acceleration from root_velocity/root_acceleration. The velocity field is the same in
     * both modes; only the acceleration decomposition differs.
     *
     * The C record has no in-struct initialiser, so a zero-initialised gebt_beam_input selects
     * velocity-only; a caller that wants the v1.0 acceleration field must set this field nonzero
     * (this is exactly what the C++ facade's `true` default means).
     */
    size_t root_velocity_sets_acceleration;

    /**
     * @360 v1.2: reference twist distribution about the material 1-axis (the beam tangent).
     *
     * `ref_twist_s[i]` is the parametric station of twist value `ref_twist[i]`, in [0, 1];
     * `ref_twist[i]` is the twist angle in RADIANS at that station. The pair is the C form of
     * BeamBuilder::AddRefAxisTwist, i.e. exactly api::BeamInput::twist.
     *
     * The twist rotates the SECTION matrices (M_star, C_star) by R C R^T about the tangent, at
     * every refined section actually used for integration; it is never written into a node's
     * reference orientation. Values are piecewise-linear in s between the supplied stations.
     *
     * The stations must lie in [0, 1] and be STRICTLY ascending; the FACADE validates that at
     * finalize/build time, exactly like the reference-axis keypoints (this C layer only checks
     * that the pointers are non-NULL when n_twist > 0). The interpolation is piecewise linear
     * between stations and holds the end values outside them, so the usual complete distribution
     * is {0, 1}. Like ref_s/ref_pts, the arrays are COPIED by gebt_model_add_beam; the caller may
     * free them as soon as the call returns.
     */
    const double* ref_twist_s;    /**< @360 n_twist parametric twist stations; NULL if n_twist == 0 */
    const double* ref_twist;      /**< @368 n_twist twist angles (rad) about the material 1-axis */
    size_t n_twist;               /**< @376 number of twist stations; 0 = no reference twist */

    /**
     * @384 v1.3: EXPLICIT GEOMETRY. `n_nodes` is the length of `nodes`; the pair switches this
     * beam body from the fitted path to the explicit one.
     *
     *   n_nodes == 0 (and nodes == NULL)  fitted path: ref_s/ref_pts/n_ref define the reference
     *                                     axis and the library derives the nodes from it.
     *   n_nodes >= 2                      EXPLICIT path: the caller supplies the final
     *                                     discretisation. The library does not fit, place, refine
     *                                     or generate anything:
     *                                       * every record of `nodes` is used verbatim, motion AND
     *                                         s (the element parameter coordinate, xi = 2s - 1;
     *                                         non-decreasing across the list, equal neighbours are
     *                                         accepted);
     *                                       * `sections` are used as given, with NO refinement and
     *                                         NO interpolation. They are already in the final
     *                                         material frame; if `n_twist > 0` the facade still
     *                                         rotates each supplied matrix at its own s (the twist
     *                                         is a section-frame property, not a discretisation
     *                                         one);
     *                                       * `quadrature` is used as given, in order, verbatim
     *                                         (n_quadrature >= 1, every xi in [-1, 1]); no GL/GLL
     *                                         generator runs;
     *                                       * `element_order`, `quadrature_rule`,
     *                                         `quadrature_style`, `section_refinement`, `ref_s`,
     *                                         `ref_pts` and `n_ref` are IGNORED;
     *                                       * `root_kind` still applies, to the FIRST explicit node
     *                                         (root_u is the enforced displacement for Prescribed);
     *                                       * `root_position`, `root_velocity`,
     *                                         `root_velocity_sets_acceleration` and
     *                                         `root_acceleration` are IGNORED: explicit nodes are
     *                                         already in global coordinates with their own initial
     *                                         motion.
     *
     * n_nodes == 1 is rejected by gebt_model_add_beam() with GEBT_INVALID_ARGUMENT: one node is
     * not a beam element. In explicit mode `nodes` and `quadrature` must both be non-NULL with
     * their counts >= 2 and >= 1 respectively; the VALUE validation the facade performs (node s
     * order, NaN/Inf, xi in [-1, 1], section/twist station ranges) surfaces from
     * gebt_model_finalize() as GEBT_INVALID_ARGUMENT, exactly like the fitted-path fit/twist
     * validation. `n_quadrature > 0` with `n_nodes == 0` is rejected by gebt_model_add_beam():
     * quadrature describes an explicit discretisation, so supplying it on the fitted path is a
     * self-inconsistent descriptor.
     *
     * The arrays are COPIED by gebt_model_add_beam; the caller may free them as soon as the call
     * returns. Like the fitted path, a body added in explicit mode may still carry a reference
     * twist, and bodies of both kinds may be mixed in one model.
     */
    const gebt_node_input* nodes; /**< @384 n_nodes explicit nodes; NULL if n_nodes == 0 */
    size_t n_nodes;               /**< @392 explicit node count; >= 2 enables explicit geometry */
    const gebt_quadrature_point* quadrature; /**< @400 n_quadrature points; required (n_quadrature
                                                  >= 1) in explicit mode */
    size_t n_quadrature;          /**< @408 explicit quadrature point count; 0 on the fitted path */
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
 * One constraint. 160 B. Descriptor: carries the gebt_header like the other descriptors (the
 * header is validated by gebt_model_add_constraint).
 *
 * kind 0 = Fixed, 1 = Prescribed, 2 = RigidJoint, 3 = RevoluteJoint, 4 = RotationControl,
 *      5 = SphericalJoint, 6 = RevoluteJointTorque (5 and 6 were appended in v1.2; the layout is
 *      unchanged, and 0..4 keep their meaning).
 *
 *   Fixed, Prescribed    use node_a only (node_b is ignored).
 *   RigidJoint           welds node_b onto node_a; the reference offset X0 is derived from the
 *                        reference node positions unless derive_offset == 0.
 *   RevoluteJoint        hinge between node_a and node_b about `axis`, expressed in the base
 *                        node's reference frame (need not be normalised); X0 is derived the same
 *                        way. A free hinge: no control signal (set_constraint_control rejects it).
 *   RotationControl      as RigidJoint (6 rows), but the relative rotation about `axis` is driven
 *                        to `control` radians. The angle is an EXTERNAL input, not part of the
 *                        saved state: update it between steps with
 *                        gebt_system_set_constraint_control(). A zero axis is not rejected (the
 *                        constraint normalises it when it evaluates the residual).
 *   SphericalJoint       ball joint (3 rows): keeps the two node POSITIONS together and leaves all
 *                        three rotations free. node_a = base, node_b = target; `axis`, `offset`,
 *                        `prescribed_*` and derive_offset are IGNORED -- the core always derives
 *                        X0 = x0_target - x0_base, because its 6-DOFs-to-3-DOFs overload has no
 *                        offset argument.
 *   RevoluteJointTorque  hinge like RevoluteJoint (5 rows) plus an applied torque read from
 *                        `control` on every residual evaluation, about `axis` and written into the
 *                        TARGET node's rotational residual. `axis` and `control` are the INITIAL
 *                        values; update the torque between steps with
 *                        gebt_system_set_constraint_control(). derive_offset/offset mean the same
 *                        as for RevoluteJoint.
 *
 * All members are 8-byte aligned, so there is no padding.
 */
typedef struct {
    gebt_header h;             /**< @0    struct_size = 160, abi_version = GEBT_ABI_VERSION */
    size_t kind;               /**< @16   0..6 (Fixed / Prescribed / RigidJoint / RevoluteJoint /
                                     RotationControl / SphericalJoint / RevoluteJointTorque) */
    size_t derive_offset;      /**< @24   nonzero (default) = derive X0 from reference geometry,
                                    0 = use `offset` verbatim */
    size_t node_a;             /**< @32   Fixed/Prescribed node; joint base node */
    size_t node_b;             /**< @40   joint target node (ignored for Fixed/Prescribed) */
    gebt_vec3 offset;          /**< @48   global-frame reference offset X0 */
    gebt_vec3 axis;            /**< @72   hinge axis, base node reference frame */
    gebt_vec3 prescribed_u;    /**< @96   Prescribed: enforced relative displacement */
    double prescribed_q[4];    /**< @120  Prescribed: enforced relative rotation, [w, x, y, z] */
    double control;            /**< @152  drive signal for the kinds that have one:
                                    RotationControl   commanded relative rotation about `axis`, rad;
                                    RevoluteJointTorque  applied torque about `axis`, N m.
                                    The INITIAL value; drive it at run time with
                                    gebt_system_set_constraint_control(). Ignored for kinds 0..3
                                    and 5. */
} gebt_constraint;

/**
 * One point mass / rigid body attached to a node. 312 B. v1.1 descriptor; the header is validated
 * by gebt_model_add_mass_element().
 *
 * `M_star` is the 6x6 mass matrix in the MATERIAL frame, row major, in the same
 * [axial, shear1, shear2, bend1, bend2, torsion] layout as gebt_section.mass. The solver rotates it
 * into the inertial frame with the node's total orientation. The mass is M_star[0][0], the first
 * moment is read out of rows/columns 3..5, and the 3x3 block 3..5 is the inertia.
 *
 * `node` may be a standalone node (gebt_model_add_node) or a beam node. Because beam nodes are only
 * numbered once every beam has been added and the model is finalized, an out-of-range node is
 * reported by gebt_model_finalize() (GEBT_OUT_OF_RANGE), not by the add call.
 */
typedef struct {
    gebt_header h;        /**< @0  struct_size = 312, abi_version = GEBT_ABI_VERSION */
    size_t node;          /**< @16 node the mass is attached to */
    gebt_matrix6 M_star;  /**< @24 6x6 mass matrix, material frame, row major */
} gebt_mass_element;

/**
 * One axial spring between two nodes. 48 B. v1.1 descriptor; the header is validated by
 * gebt_model_add_spring_element().
 *
 * The spring acts on the translational dofs only; its force is
 * k * (l0 / l - 1) * (x1 - x0 + u1 - u0) with l = |x1 - x0 + u1 - u0|, so `undeformed_length` is
 * the natural length, not a slack. Node ids follow the same rule as gebt_mass_element: an
 * out-of-range id, or node0 == node1 (a spring from a node to itself has no direction), is
 * reported by gebt_model_finalize() (GEBT_OUT_OF_RANGE / GEBT_INVALID_ARGUMENT).
 */
typedef struct {
    gebt_header h;                 /**< @0  struct_size = 48, abi_version = GEBT_ABI_VERSION */
    size_t node0;                  /**< @16 first node */
    size_t node1;                  /**< @24 second node */
    double stiffness;              /**< @32 spring constant k */
    double undeformed_length;      /**< @40 natural length l0 */
} gebt_spring_element;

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
 * The reference twist distribution (`ref_twist_s` / `ref_twist` / `n_twist`, v1.2) is applied to
 * the SECTION matrices at every refined section; n_twist == 0 means zero twist everywhere. The
 * twist stations are validated by the facade exactly like the reference-axis keypoints; this entry
 * point only checks that the two pointers are non-NULL when n_twist > 0.
 *
 * v1.3: `nodes` + `n_nodes` (>= 2) select EXPLICIT GEOMETRY and `quadrature` + `n_quadrature`
 * (>= 1) supply the integration rule. The descriptor is then a final discretisation that the
 * facade copies verbatim instead of fitting: no reference-line fit, no root placement, no section
 * refinement and no GL/GLL generator (see gebt_beam_input for the full contract). `n_nodes == 0`
 * keeps the fitted path unchanged. `n_nodes == 1`, a NULL `nodes` with `n_nodes > 0`, a missing
 * or empty `quadrature` in explicit mode, and `n_quadrature > 0` with `n_nodes == 0` are rejected
 * here with GEBT_INVALID_ARGUMENT.
 *
 * @param desc the beam descriptor; h.struct_size = sizeof(gebt_beam_input) and
 *             h.abi_version = GEBT_ABI_VERSION are required.
 * @param body receives the body index (0-based, in add order).
 * @return GEBT_OK, GEBT_INVALID_ARGUMENT (malformed descriptor: on the fitted path element_order
 *         0, < 2 reference points, unknown quadrature enum value, NULL array pointer; on the
 *         explicit path n_nodes 1, NULL nodes/quadrature, n_quadrature 0, quadrature without
 *         nodes; in both modes no sections, or n_twist > 0 with a NULL ref_twist_s/ref_twist),
 *         GEBT_MODEL_FROZEN. Value-level input is validated by the facade at Build(), i.e. by
 *         gebt_model_finalize() (GEBT_INVALID_ARGUMENT): the reference-axis fit, the twist
 *         stations, and in explicit mode the node s order / NaN / Inf, the xi range and the
 *         sections.
 */
gebt_status gebt_model_add_beam(gebt_model* model, const gebt_beam_input* desc,
                                size_t* body);

/**
 * Appends one STANDALONE node: a node that belongs to no beam element (v1.1).
 *
 * Numbering: standalone nodes come FIRST, in call order -- 0, 1, ... -- and every beam node follows
 * in body order. The returned id is the node's FINAL global id, so it is safe to store immediately
 * even though the beams may be added afterwards.
 *
 * The descriptor is a frozen bulk record (no gebt_header): x0, u0, v0 and vd0 are stored as given,
 * unlike a beam root whose nodes inherit a rigid-body field. `s` is ignored (set it to 0).
 *
 * A model may consist of standalone nodes alone (for a mass/spring or constraint-only model).
 *
 * @param id receives the node's global id.
 * @return GEBT_OK, GEBT_INVALID_ARGUMENT (NULL desc / id), GEBT_MODEL_FROZEN.
 */
gebt_status gebt_model_add_node(gebt_model* model, const gebt_node_input* desc, size_t* id);

/**
 * Appends one point mass / rigid body on an existing node (v1.1).
 *
 * The descriptor header is validated (struct_size = sizeof(gebt_mass_element) or larger,
 * abi_version = GEBT_ABI_VERSION); M_star is row major, material frame.
 *
 * @return GEBT_OK, GEBT_INVALID_ARGUMENT (malformed header), GEBT_MODEL_FROZEN. A node id that does
 *         not exist is reported by gebt_model_finalize() as GEBT_OUT_OF_RANGE, because beam nodes
 *         are only numbered by the finalize pass.
 */
gebt_status gebt_model_add_mass_element(gebt_model* model, const gebt_mass_element* desc);

/**
 * Appends one axial spring between two existing nodes (v1.1).
 *
 * The descriptor header is validated like the mass element's.
 *
 * @return GEBT_OK, GEBT_INVALID_ARGUMENT (malformed header), GEBT_MODEL_FROZEN. An out-of-range
 *         node is reported by gebt_model_finalize() as GEBT_OUT_OF_RANGE, and a spring from a node
 *         to itself as GEBT_INVALID_ARGUMENT.
 */
gebt_status gebt_model_add_spring_element(gebt_model* model, const gebt_spring_element* desc);

/**
 * Appends one constraint. Node ids refer to the full model numbering, which is only known after
 * all beams have been added, so out-of-range nodes are reported by gebt_model_finalize().
 *
 * The descriptor header is validated: h.struct_size = sizeof(gebt_constraint) and
 * h.abi_version = GEBT_ABI_VERSION are required. kind 0..6 selects the constraint (unknown values
 * are rejected with GEBT_INVALID_ARGUMENT). Kind 3/4/6 use node_a, node_b and `axis`; kind 4 and 6
 * also use `control` as their initial drive signal; kind 5 (SphericalJoint) uses node_a as the base
 * and node_b as the target and ignores axis, offset, the prescribed_* fields and derive_offset.
 *
 * @param id receives the model-level constraint index (0-based, in add order); this is the id
 *           accepted by gebt_system_set_prescribed() and gebt_system_set_constraint_control().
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
 * @return GEBT_OK, GEBT_INVALID_ARGUMENT (any beam is self-inconsistent, a spring connects a node
 *         to itself, or no beam body and no standalone node is configured), GEBT_OUT_OF_RANGE (a
 *         constraint, mass element or spring names a node that does not exist), GEBT_INVALID_STATE
 *         (empty model), GEBT_OOM, GEBT_INTERNAL.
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
 * Overwrites one node's current initial velocity (v1.2).
 *
 * Writes the solver state directly (like api::BeamInterface::SetNodeVelocity), so it is meant to
 * be called after gebt_system_create() and BEFORE the first step, to set an initial condition the
 * rigid-body root field cannot express (e.g. a modal or otherwise non-rigid velocity field). It
 * edits the STATE, not the model: gebt_system_save()/restore() cover it like any other state
 * component, and calling it after a step changes the state the next step starts from.
 *
 * @param node node id (0 .. gebt_system_num_nodes()-1)
 * @param v    [vx, vy, vz, wx, wy, wz] in the GLOBAL frame.
 * @return GEBT_OK, GEBT_OUT_OF_RANGE (node >= the node count), GEBT_INVALID_ARGUMENT (NULL v).
 */
gebt_status gebt_system_set_node_velocity(gebt_system* system, size_t node, const double v[6]);

/**
 * Overwrites one node's current initial acceleration (v1.2). Same contract as
 * gebt_system_set_node_velocity(), which see; writes the same state the solver integrates.
 *
 * @param node node id
 * @param vd   [ax, ay, az, alpha_x, alpha_y, alpha_z] in the GLOBAL frame.
 * @return GEBT_OK, GEBT_OUT_OF_RANGE (node >= the node count), GEBT_INVALID_ARGUMENT (NULL vd).
 */
gebt_status gebt_system_set_node_acceleration(gebt_system* system, size_t node,
                                             const double vd[6]);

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
 * Updates a constraint's drive signal at run time (v1.1; v1.2 adds kind 6).
 *
 * The value is an EXTERNAL input, not part of the solver state: gebt_system_save()/restore() does
 * NOT roll it back, and the next step obeys the last value written here. The core reads it through
 * a pointer on every residual evaluation, so no model rebuild is involved.
 *
 * @param constraint model-level constraint id (the value returned by
 *                   gebt_model_add_constraint) of a kind-4 (RotationControl) or kind-6
 *                   (RevoluteJointTorque) constraint.
 * @param value for kind 4: the commanded relative rotation about the constraint's axis, RADIANS;
 *              for kind 6: the applied torque about the constraint's axis, N m.
 * @return GEBT_OK, GEBT_OUT_OF_RANGE (no such constraint, or it is neither RotationControl nor
 *         RevoluteJointTorque -- a plain RevoluteJoint, a SphericalJoint and every other kind are
 *         rejected here).
 */
gebt_status gebt_system_set_constraint_control(gebt_system* system, size_t constraint,
                                               double value);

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

/**
 * Dimension of the STRUCTURAL system at the current state: n_system_dofs (v1.2).
 *
 * This is the side length of each matrix exported by gebt_system_copy_structural_matrices(), and
 * it equals 6 * gebt_system_num_nodes() -- every node carries all six dofs. It is NOT the solver's
 * full system size: the constraint rows (gebt_system_num_constraint_rows()) are assembled in a
 * separate block and are excluded from these exports.
 *
 * @return n_system_dofs, or 0 for a NULL/invalid handle.
 */
size_t gebt_system_matrix_dimension(const gebt_system* system);

/**
 * Copies the structural mass, stiffness and damping matrices (v1.2).
 *
 * Each matrix is n x n, ROW MAJOR, with n = gebt_system_matrix_dimension() =
 * gebt_system_copy_structural_matrices()'s *n, so element (row, column) is
 * `mass[row * n + column]` (and likewise for stiffness/damping). They are the STRUCTURAL operator
 * at the current state -- beam elements plus point masses/springs -- exactly as the C++ facade's
 * BeamInterface::GetMassMatrix/GetStiffnessMatrix/GetDampingMatrix:
 *
 *   * Constraint blocks are NOT included: the core matrices are (n + n_constraint_rows) square and
 *     only the top-left n x n block is exported here.
 *   * The rows/columns of CONSTRAINED nodes keep their original values -- no elimination is
 *     performed. A caller that wants the reduced operator applies its own boundary conditions.
 *   * The stiffness matrix is the tangent at the CURRENT state (geometric/initial-stress terms
 *     included), not a linearisation about the reference configuration; call it before stepping
 *     for the reference-configuration one.
 *   * The matrices are dense in the output even though the solver stores them sparsely.
 *
 * TWO-STAGE USE, and the capacity rule: `capacity_each` is the number of doubles available in
 * EACH of mass/stiffness/damping, so it must be at least n * n. Call once with all three pointers
 * NULL (and any capacity) to query *n only, then allocate three n*n buffers and call again:
 *
 *     size_t n = 0;
 *     gebt_system_copy_structural_matrices(system, NULL, NULL, NULL, 0, &n);
 *     double* mass = malloc(n*n*sizeof *mass); ... // three buffers
 *     gebt_system_copy_structural_matrices(system, mass, stiffness, damping, n*n, &n);
 *
 * The three matrix pointers are ALL-NULL (pure query) or ALL-NON-NULL; a partial set is rejected.
 * On GEBT_SIZE_MISMATCH nothing is written to the buffers, and *n always receives the complete
 * dimension, so the required capacity is *n * *n.
 *
 * @param mass/stiffness/damping destination buffers, or all three NULL for the dimension query.
 * @param capacity_each       capacity of EACH buffer in doubles; must be >= n*n.
 * @param n                   receives n_system_dofs; required (the query needs it).
 * @return GEBT_OK, GEBT_SIZE_MISMATCH (capacity_each < n*n; *n holds the dimension),
 *         GEBT_INVALID_ARGUMENT (NULL n, or a partially NULL buffer triple),
 *         GEBT_INVALID_STATE (NULL/invalid handle), GEBT_OOM, GEBT_INTERNAL.
 */
gebt_status gebt_system_copy_structural_matrices(gebt_system* system, double* mass,
                                                 double* stiffness, double* damping,
                                                 size_t capacity_each, size_t* n);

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
_Static_assert(sizeof(gebt_constraint) == 160, "gebt_constraint must be 160 bytes");
_Static_assert(sizeof(gebt_mass_element) == 312, "gebt_mass_element must be 312 bytes");
_Static_assert(sizeof(gebt_spring_element) == 48, "gebt_spring_element must be 48 bytes");
_Static_assert(sizeof(gebt_params) == 96, "gebt_params must be 96 bytes");
_Static_assert(sizeof(gebt_quadrature_point) == 16, "gebt_quadrature_point must be 16 bytes");
_Static_assert(sizeof(gebt_beam_input) == 416, "gebt_beam_input must be 416 bytes");
_Static_assert(sizeof(gebt_step_result) == 80, "gebt_step_result must be 80 bytes");

_Static_assert(_Alignof(gebt_header) == 8, "gebt_header alignment");
_Static_assert(_Alignof(gebt_vec3) == 8, "gebt_vec3 alignment");
_Static_assert(_Alignof(gebt_node_data) == 8, "gebt_node_data alignment");
_Static_assert(_Alignof(gebt_constraint) == 8, "gebt_constraint alignment");
_Static_assert(_Alignof(gebt_mass_element) == 8, "gebt_mass_element alignment");
_Static_assert(_Alignof(gebt_spring_element) == 8, "gebt_spring_element alignment");
_Static_assert(_Alignof(gebt_quadrature_point) == 8, "gebt_quadrature_point alignment");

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
_Static_assert(offsetof(gebt_beam_input, root_velocity_sets_acceleration) == 352,
               "gebt_beam_input.root_velocity_sets_acceleration offset");
_Static_assert(offsetof(gebt_beam_input, ref_twist_s) == 360,
               "gebt_beam_input.ref_twist_s offset");
_Static_assert(offsetof(gebt_beam_input, ref_twist) == 368, "gebt_beam_input.ref_twist offset");
_Static_assert(offsetof(gebt_beam_input, n_twist) == 376, "gebt_beam_input.n_twist offset");
_Static_assert(offsetof(gebt_beam_input, nodes) == 384, "gebt_beam_input.nodes offset");
_Static_assert(offsetof(gebt_beam_input, n_nodes) == 392, "gebt_beam_input.n_nodes offset");
_Static_assert(offsetof(gebt_beam_input, quadrature) == 400, "gebt_beam_input.quadrature offset");
_Static_assert(offsetof(gebt_beam_input, n_quadrature) == 408,
               "gebt_beam_input.n_quadrature offset");
_Static_assert(offsetof(gebt_quadrature_point, xi) == 0, "gebt_quadrature_point.xi offset");
_Static_assert(offsetof(gebt_quadrature_point, weight) == 8,
               "gebt_quadrature_point.weight offset");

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
_Static_assert(offsetof(gebt_constraint, control) == 152, "gebt_constraint.control offset");

_Static_assert(offsetof(gebt_mass_element, h) == 0, "gebt_mass_element.h offset");
_Static_assert(offsetof(gebt_mass_element, node) == 16, "gebt_mass_element.node offset");
_Static_assert(offsetof(gebt_mass_element, M_star) == 24, "gebt_mass_element.M_star offset");
_Static_assert(offsetof(gebt_spring_element, h) == 0, "gebt_spring_element.h offset");
_Static_assert(offsetof(gebt_spring_element, node0) == 16, "gebt_spring_element.node0 offset");
_Static_assert(offsetof(gebt_spring_element, node1) == 24, "gebt_spring_element.node1 offset");
_Static_assert(offsetof(gebt_spring_element, stiffness) == 32, "gebt_spring_element.stiffness offset");
_Static_assert(offsetof(gebt_spring_element, undeformed_length) == 40,
               "gebt_spring_element.undeformed_length offset");
#endif /* C11 */

#endif /* GEBT_GEBT_C_H */
