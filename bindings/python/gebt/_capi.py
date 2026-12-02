"""ctypes layer over the libgebt C ABI (``include/gebt/gebt_c.h``).

This module owns everything layout-related:

* the ctypes structs and the frozen ABI v1.3 sizes (asserted at import time);
* :data:`NODE_DTYPE`, the numpy structured dtype that matches ``gebt_node_data`` (264 B);
* the shared-library loader (``GEBT_LIB`` -> package ``_libs/`` -> repo ``build/`` ->
  ``find_library``);
* the status-code -> exception mapping, including the two-stage ``last_error`` read.

Importing this module does **not** load ``libgebt.so``: the library is loaded lazily on the
first :func:`load_library` / :func:`abi_version` call (``import gebt`` therefore works on a
machine where the library has not been built yet).

Handles are **not thread safe**: every handle owns a mutable ``last_error`` slot and the
solver state behind a system handle is unsynchronised.  Use one handle per thread; separate
system handles created from the same model are independent and safe to step concurrently.
"""

from __future__ import annotations

import ctypes
import ctypes.util
import os

import numpy as np

__all__ = [
    "ABI_VERSION",
    "GEBT_ABI_VERSION",
    "GEBT_ERROR_MESSAGE_MAX",
    "CONSTRAINT_KINDS",
    "CONSTRAINT_KIND_NAMES",
    "NODE_DTYPE",
    "NODE_COLUMNS",
    "NODE_FIELD_ID",
    "NODE_FIELD_POSITION",
    "NODE_FIELD_DISPLACEMENT",
    "NODE_FIELD_VELOCITY",
    "NODE_FIELD_ACCELERATION",
    "NODE_FIELD_LOADS",
    "NODE_FIELDS",
    "QuadraturePoint",
    "GebtError",
    "GebtInvalidArgumentError",
    "GebtRangeError",
    "GebtStateError",
    "GebtSizeError",
    "GebtLinearSolveError",
    "GebtMemoryError",
    "GebtInternalError",
    "GebtModelFrozenError",
    "load_library",
    "loaded_library_path",
    "abi_version",
    "make_pose",
]

# ---------------------------------------------------------------------------------------------
# Version, status codes and error-message size (frozen by include/gebt/gebt_c.h)
# ---------------------------------------------------------------------------------------------
GEBT_ABI_VERSION = 0x00010003
ABI_VERSION = GEBT_ABI_VERSION  # convenience alias
_ABI_MAJOR = (GEBT_ABI_VERSION >> 16) & 0xFFFF
GEBT_ERROR_MESSAGE_MAX = 1024

#: ``gebt_constraint.kind`` values, by the name the Python descriptors use.
CONSTRAINT_KINDS = {
    "fixed": 0,
    "prescribed": 1,
    "rigid_joint": 2,
    "revolute_joint": 3,
    "rotation_control": 4,
    "spherical_joint": 5,
    "revolute_joint_torque": 6,
}
#: Inverse of :data:`CONSTRAINT_KINDS` (0..6 -> name).
CONSTRAINT_KIND_NAMES = {value: name for name, value in CONSTRAINT_KINDS.items()}

GEBT_OK = 0
GEBT_NOT_CONVERGED = 1  # non-error status, reserved in v1
GEBT_INVALID_ARGUMENT = -1
GEBT_OUT_OF_RANGE = -2
GEBT_INVALID_STATE = -3
GEBT_SIZE_MISMATCH = -4
GEBT_LINEAR_SOLVE_FAILED = -5
GEBT_OOM = -6
GEBT_INTERNAL = -7
GEBT_MODEL_FROZEN = -8

# ---------------------------------------------------------------------------------------------
# Exceptions: every failure is a GebtError, and also the matching builtin exception so the
# usual `except ValueError` / `except RuntimeError` idioms keep working.
# ---------------------------------------------------------------------------------------------
class GebtError(Exception):
    """Base class for every error raised by the gebt Python API."""


class GebtInvalidArgumentError(GebtError, ValueError):
    """Status -1: the caller's input is self-inconsistent (bad enum, element_order 0, ...)."""


class GebtRangeError(GebtError, IndexError, ValueError):
    """Status -2: an index or numeric domain is out of range."""


class GebtStateError(GebtError, RuntimeError):
    """Status -3: the call is legal but the object is in the wrong phase."""


class GebtSizeError(GebtError, RuntimeError):
    """Status -4: a caller-supplied buffer is too small."""


class GebtLinearSolveError(GebtError, RuntimeError):
    """Status -5: reserved; a linear solve failed (v1 has no reliable signal for it)."""


class GebtMemoryError(GebtError, MemoryError):
    """Status -6: out of memory."""


class GebtInternalError(GebtError, RuntimeError):
    """Status -7: an unexpected internal exception crossed the C++ facade."""


class GebtModelFrozenError(GebtError, RuntimeError):
    """Status -8: ``model_add_*`` / ``model_set_*`` after a successful ``finalize()``."""


class NotConverged(GebtError):
    """Raised by ``System.step(strict=True)`` when the step did not converge.

    Non-convergence is a physical outcome, not an error: the default ``step()`` reports it
    through :class:`StepResult` and does not raise.  The step result is attached as
    ``.result``.
    """

    def __init__(self, message: str, result=None) -> None:
        super().__init__(message)
        self.result = result


_STATUS_EXCEPTIONS = {
    GEBT_INVALID_ARGUMENT: GebtInvalidArgumentError,
    GEBT_OUT_OF_RANGE: GebtRangeError,
    GEBT_INVALID_STATE: GebtStateError,
    GEBT_SIZE_MISMATCH: GebtSizeError,
    GEBT_LINEAR_SOLVE_FAILED: GebtLinearSolveError,
    GEBT_OOM: GebtMemoryError,
    GEBT_INTERNAL: GebtInternalError,
    GEBT_MODEL_FROZEN: GebtModelFrozenError,
}

# ---------------------------------------------------------------------------------------------
# ctypes structs.  Sizes are the frozen ABI v1 numbers from gebt_c.h; they are asserted below.
# ---------------------------------------------------------------------------------------------
class Header(ctypes.Structure):
    """Version header of the descriptor structs. 16 B."""

    _fields_ = [
        ("struct_size", ctypes.c_size_t),
        ("abi_version", ctypes.c_size_t),
    ]


class Vec3(ctypes.Structure):
    """3-vector. 24 B."""

    _fields_ = [("v", ctypes.c_double * 3)]


class Vec6(ctypes.Structure):
    """6-vector. 48 B."""

    _fields_ = [("v", ctypes.c_double * 6)]


class Pose(ctypes.Structure):
    """Pose ``[x, y, z, qw, qx, qy, qz]``. 56 B."""

    _fields_ = [("p", ctypes.c_double * 7)]


class Matrix6(ctypes.Structure):
    """6x6 matrix, 36 doubles, ROW major (``m[6*row + col]``). 288 B.

    The C header spells this ``double m[6][6]``; a flat 36-double array has the same layout
    and size, and row/column order stays visible in the accessor helpers.
    """

    _fields_ = [("m", ctypes.c_double * 36)]


class NodeInput(ctypes.Structure):
    """One node of a beam's initial displacement field, and the input of ``gebt_model_add_node``.

    216 B.  As a **standalone** node (ABI v1.1) ``x0``/``u0``/``v0``/``vd0`` are stored verbatim
    (no rigid-body decomposition) and ``s`` is ignored; the record carries no version header.
    As one record of ``gebt_beam_input.nodes`` (ABI v1.3 explicit geometry) every field is used
    verbatim, ``s`` included: it is the node's element parameter coordinate in ``[0, 1]``
    (``xi = 2 s - 1``), non-decreasing across the array.
    """

    _fields_ = [
        ("x0", Pose),
        ("u0", Pose),
        ("v0", ctypes.c_double * 6),
        ("vd0", ctypes.c_double * 6),
        ("s", ctypes.c_double),
    ]


class QuadraturePoint(ctypes.Structure):
    """One explicit quadrature point (ABI v1.3). 16 B.

    The element of ``gebt_beam_input.quadrature``: ``xi`` is the abscissa in the element domain
    ``[-1, 1]`` and ``weight`` the integration weight.  A C-contiguous ``(N, 2)`` float64 numpy
    array has the same layout (``xi = points[:, 0]``, ``weight = points[:, 1]``), so it can be
    pointed at directly.
    """

    _fields_ = [
        ("xi", ctypes.c_double),
        ("weight", ctypes.c_double),
    ]


class NodeData(ctypes.Structure):
    """One node of state output. 264 B; also the record of :data:`NODE_DTYPE`."""

    _fields_ = [
        ("id", ctypes.c_size_t),
        ("position", Pose),
        ("displacement", Pose),
        ("velocity", ctypes.c_double * 6),
        ("acceleration", ctypes.c_double * 6),
        ("loads", ctypes.c_double * 6),
    ]


class NodeLoads(ctypes.Structure):
    """External load of one node, global frame. 48 B (assignment, not accumulation)."""

    _fields_ = [("loads", ctypes.c_double * 6)]


class Section(ctypes.Structure):
    """One user section: material-frame mass and stiffness matrices. 600 B."""

    _fields_ = [
        ("h", Header),
        ("s", ctypes.c_double),
        ("mass", Matrix6),
        ("stiffness", Matrix6),
    ]


class BeamInput(ctypes.Structure):
    """One beam body descriptor. 416 B.

    ABI v1.2 appended ``ref_twist_s``/``ref_twist``/``n_twist`` (360 -> 384 B) and ABI v1.3
    appended the explicit-geometry fields ``nodes``/``n_nodes``/``quadrature``/``n_quadrature``
    (384 -> 416 B).  ``n_nodes >= 2`` selects explicit geometry: the caller supplies the final
    node list (``s`` included), the final sections and the quadrature points, and the library
    uses them verbatim.
    """

    _fields_ = [
        ("h", Header),
        ("element_order", ctypes.c_size_t),
        ("quadrature_rule", ctypes.c_size_t),
        ("quadrature_style", ctypes.c_size_t),
        ("section_refinement", ctypes.c_size_t),
        ("mu", ctypes.c_double * 6),
        ("root_kind", ctypes.c_size_t),
        ("root_u", Pose),
        ("root_position", Pose),
        ("root_velocity", Vec6),
        ("root_acceleration", Vec6),
        ("ref_s", ctypes.POINTER(ctypes.c_double)),
        ("ref_pts", ctypes.POINTER(ctypes.c_double)),
        ("n_ref", ctypes.c_size_t),
        ("sections", ctypes.POINTER(Section)),
        ("n_sections", ctypes.c_size_t),
        # v1.1: 0 = root_velocity only sets v0 (vd0 has no centripetal term),
        # nonzero = the full v1.0 rigid-body field (centripetal w x (w x r) included).
        ("root_velocity_sets_acceleration", ctypes.c_size_t),
        # v1.2: reference twist distribution about the material 1-axis (the beam tangent).
        # ``ref_twist_s`` holds ``n_twist`` parametric stations in [0, 1], ``ref_twist`` the twist
        # angle in radians at each station (piecewise linear in between).  The facade validates the
        # stations at finalize; ``n_twist == 0`` means no reference twist.  The arrays are copied
        # by ``gebt_model_add_beam``; both pointers must be NULL when ``n_twist == 0``.
        ("ref_twist_s", ctypes.POINTER(ctypes.c_double)),
        ("ref_twist", ctypes.POINTER(ctypes.c_double)),
        ("n_twist", ctypes.c_size_t),
        # v1.3: explicit geometry.  ``n_nodes >= 2`` switches this body from the fitted path to
        # the explicit one: the ``n_nodes`` records of ``nodes`` (AoS ``NodeInput``, ``s``
        # included) and the ``n_quadrature`` records of ``quadrature`` (``xi`` in [-1, 1]) are
        # copied and used verbatim; ``element_order``/``quadrature_rule``/``quadrature_style``/
        # ``section_refinement``/``ref_s``/``ref_pts``/``n_ref`` are ignored.  ``n_nodes == 0``
        # (and ``nodes`` NULL) keeps the fitted path; ``n_quadrature > 0`` on that path is
        # rejected by ``gebt_model_add_beam``.  ``root_kind`` still applies (Prescribed -> the
        # first explicit node).
        ("nodes", ctypes.POINTER(NodeInput)),
        ("n_nodes", ctypes.c_size_t),
        ("quadrature", ctypes.POINTER(QuadraturePoint)),
        ("n_quadrature", ctypes.c_size_t),
    ]


class Params(ctypes.Structure):
    """Solver / analysis parameters. 96 B."""

    _fields_ = [
        ("h", Header),
        ("dynamic", ctypes.c_size_t),
        ("dt", ctypes.c_double),
        ("rho_inf", ctypes.c_double),
        ("atol", ctypes.c_double),
        ("rtol", ctypes.c_double),
        ("max_iter", ctypes.c_size_t),
        ("static_load_retries", ctypes.c_size_t),
        ("gravity", Vec3),
    ]


class StepResult(ctypes.Structure):
    """Result of ``gebt_system_step``. 80 B."""

    _fields_ = [
        ("h", Header),
        ("converged", ctypes.c_size_t),
        ("linear_solve_failed", ctypes.c_size_t),
        ("iterations", ctypes.c_size_t),
        ("solve_attempts", ctypes.c_size_t),
        ("load_factor", ctypes.c_double),
        ("err_buf", ctypes.POINTER(ctypes.c_double)),
        ("err_cap", ctypes.c_size_t),
        ("err_len", ctypes.POINTER(ctypes.c_size_t)),
    ]


class Constraint(ctypes.Structure):
    """One constraint. 160 B.

    ``kind``: 0 Fixed, 1 Prescribed, 2 RigidJoint, 3 RevoluteJoint, 4 RotationControl (v1.1),
    5 SphericalJoint, 6 RevoluteJointTorque (v1.2; the layout did not change).
    ``control`` (@152) is the RotationControl's commanded relative angle in radians or the
    RevoluteJointTorque's applied torque in N m; it is ignored for the other kinds.
    """

    _fields_ = [
        ("h", Header),
        ("kind", ctypes.c_size_t),
        ("derive_offset", ctypes.c_size_t),
        ("node_a", ctypes.c_size_t),
        ("node_b", ctypes.c_size_t),
        ("offset", Vec3),
        ("axis", Vec3),
        ("prescribed_u", Vec3),
        ("prescribed_q", ctypes.c_double * 4),
        ("control", ctypes.c_double),
    ]


class MassElement(ctypes.Structure):
    """Point mass / rigid body attached to a node. 312 B (v1.1 descriptor).

    ``M_star`` is the 6x6 mass matrix in the MATERIAL frame, row major, in the same
    ``[axial, shear1, shear2, bend1, bend2, torsion]`` order as ``gebt_section.mass``.
    """

    _fields_ = [
        ("h", Header),
        ("node", ctypes.c_size_t),
        ("M_star", Matrix6),
    ]


class SpringElement(ctypes.Structure):
    """One axial spring between two nodes. 48 B (v1.1 descriptor).

    The force is ``k * (l0 / l - 1) * (x1 - x0 + u1 - u0)``; ``undeformed_length`` is the natural
    length, not a slack.
    """

    _fields_ = [
        ("h", Header),
        ("node0", ctypes.c_size_t),
        ("node1", ctypes.c_size_t),
        ("stiffness", ctypes.c_double),
        ("undeformed_length", ctypes.c_double),
    ]


def _require_size(ctype, expected: int) -> None:
    actual = ctypes.sizeof(ctype)
    if actual != expected:
        raise AssertionError(
            f"libgebt ABI layout mismatch: ctypes.sizeof({ctype.__name__}) = {actual}, "
            f"expected {expected} (see include/gebt/gebt_c.h)"
        )


def _require_offset(ctype, field: str, expected: int) -> None:
    actual = getattr(ctype, field).offset
    if actual != expected:
        raise AssertionError(
            f"libgebt ABI layout mismatch: offsetof({ctype.__name__}, {field}) = {actual}, "
            f"expected {expected} (see include/gebt/gebt_c.h)"
        )


def _check_layout() -> None:
    """Pin the frozen ABI v1.3 layout at import time (no library needed)."""
    for ctype, expected in (
        (Header, 16),
        (Vec3, 24),
        (Vec6, 48),
        (Pose, 56),
        (Matrix6, 288),
        (NodeInput, 216),
        (QuadraturePoint, 16),
        (NodeData, 264),
        (NodeLoads, 48),
        (Section, 600),
        (BeamInput, 416),
        (Params, 96),
        (StepResult, 80),
        (Constraint, 160),
        (MassElement, 312),
        (SpringElement, 48),
    ):
        _require_size(ctype, expected)
    for ctype, field, expected in (
        (NodeInput, "x0", 0),
        (NodeInput, "u0", 56),
        (NodeInput, "v0", 112),
        (NodeInput, "vd0", 160),
        (NodeInput, "s", 208),
        (QuadraturePoint, "xi", 0),
        (QuadraturePoint, "weight", 8),
        (NodeData, "id", 0),
        (NodeData, "position", 8),
        (NodeData, "displacement", 64),
        (NodeData, "velocity", 120),
        (NodeData, "acceleration", 168),
        (NodeData, "loads", 216),
        (Section, "s", 16),
        (Section, "mass", 24),
        (Section, "stiffness", 312),
        (BeamInput, "element_order", 16),
        (BeamInput, "root_kind", 96),
        (BeamInput, "root_u", 104),
        (BeamInput, "root_position", 160),
        (BeamInput, "root_velocity", 216),
        (BeamInput, "root_acceleration", 264),
        (BeamInput, "ref_s", 312),
        (BeamInput, "sections", 336),
        (BeamInput, "root_velocity_sets_acceleration", 352),
        (BeamInput, "ref_twist_s", 360),
        (BeamInput, "ref_twist", 368),
        (BeamInput, "n_twist", 376),
        (BeamInput, "nodes", 384),
        (BeamInput, "n_nodes", 392),
        (BeamInput, "quadrature", 400),
        (BeamInput, "n_quadrature", 408),
        (Params, "dynamic", 16),
        (Params, "dt", 24),
        (Params, "gravity", 72),
        (StepResult, "converged", 16),
        (StepResult, "load_factor", 48),
        (StepResult, "err_buf", 56),
        (Constraint, "kind", 16),
        (Constraint, "derive_offset", 24),
        (Constraint, "node_a", 32),
        (Constraint, "node_b", 40),
        (Constraint, "offset", 48),
        (Constraint, "axis", 72),
        (Constraint, "prescribed_u", 96),
        (Constraint, "prescribed_q", 120),
        (Constraint, "control", 152),
        (MassElement, "h", 0),
        (MassElement, "node", 16),
        (MassElement, "M_star", 24),
        (SpringElement, "h", 0),
        (SpringElement, "node0", 16),
        (SpringElement, "node1", 24),
        (SpringElement, "stiffness", 32),
        (SpringElement, "undeformed_length", 40),
    ):
        _require_offset(ctype, field, expected)


_check_layout()

# ---------------------------------------------------------------------------------------------
# NODE_DTYPE: one record per node, matching gebt_node_data (AoS, 264 B, 8-byte aligned).
# ---------------------------------------------------------------------------------------------
NODE_DTYPE = np.dtype(
    [
        ("id", np.uintp),
        ("position", "<f8", (7,)),
        ("displacement", "<f8", (7,)),
        ("velocity", "<f8", (6,)),
        ("acceleration", "<f8", (6,)),
        ("loads", "<f8", (6,)),
    ],
    align=True,
)

#: Number of doubles in one node record (the 32 ABI columns, including the redundant ``id``).
NODE_COLUMNS = 32

NODE_FIELD_ID = "id"
NODE_FIELD_POSITION = "position"
NODE_FIELD_DISPLACEMENT = "displacement"
NODE_FIELD_VELOCITY = "velocity"
NODE_FIELD_ACCELERATION = "acceleration"
NODE_FIELD_LOADS = "loads"
NODE_FIELDS = (
    NODE_FIELD_ID,
    NODE_FIELD_POSITION,
    NODE_FIELD_DISPLACEMENT,
    NODE_FIELD_VELOCITY,
    NODE_FIELD_ACCELERATION,
    NODE_FIELD_LOADS,
)

if NODE_DTYPE.itemsize != 264:
    raise AssertionError(
        f"NODE_DTYPE.itemsize = {NODE_DTYPE.itemsize}, expected 264 (gebt_node_data)"
    )
if NODE_DTYPE.itemsize != ctypes.sizeof(NodeData):
    raise AssertionError(
        f"NODE_DTYPE.itemsize = {NODE_DTYPE.itemsize} != ctypes.sizeof(NodeData) = "
        f"{ctypes.sizeof(NodeData)}"
    )


# ---------------------------------------------------------------------------------------------
# Library loading: GEBT_LIB -> package _libs/libgebt.so -> repo build/libgebt.so ->
# find_library("gebt").  A GEBT_LIB that is set is authoritative: a typo must fail loudly
# instead of silently loading a stale development build.
# ---------------------------------------------------------------------------------------------
def _dev_library_path():
    """Look for <ancestor>/build/libgebt.so walking up from this file (development tree)."""
    directory = os.path.dirname(os.path.abspath(__file__))
    for _ in range(8):
        parent = os.path.dirname(directory)
        if parent == directory:
            break
        directory = parent
        candidate = os.path.join(directory, "build", "libgebt.so")
        if os.path.isfile(candidate):
            return candidate
    return None


def _missing_library_message() -> str:
    return (
        "libgebt.so was not found. Build it with "
        "`cmake -S . -B build -DBUILD_SHARED_LIBS=ON -DCMAKE_BUILD_TYPE=Release "
        "&& cmake --build build -j` and set GEBT_LIB to the resulting libgebt.so "
        "(e.g. `export GEBT_LIB=$PWD/build/libgebt.so`), or install libgebt so that "
        '`ctypes.util.find_library("gebt")` can see it.'
    )


def _resolve_library() -> str:
    explicit = os.environ.get("GEBT_LIB")
    if explicit:
        if not os.path.isfile(explicit):
            raise ImportError(
                f"GEBT_LIB points at {explicit!r}, but that file does not exist. "
                "Unset GEBT_LIB to use the automatic search, or point it at a built libgebt.so."
            )
        return explicit
    bundled = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_libs", "libgebt.so")
    if os.path.isfile(bundled):
        return bundled
    development = _dev_library_path()
    if development is not None:
        return development
    found = ctypes.util.find_library("gebt")
    if found:
        return found
    raise ImportError(_missing_library_message())


def _bind(lib) -> None:
    """Declare every prototype once, on the loaded CDLL."""
    status = ctypes.c_int
    size_t = ctypes.c_size_t
    void_p = ctypes.c_void_p
    double_p = ctypes.POINTER(ctypes.c_double)
    size_t_p = ctypes.POINTER(ctypes.c_size_t)
    char_p = ctypes.POINTER(ctypes.c_char)
    handle_p = ctypes.POINTER(ctypes.c_void_p)
    node_data_p = ctypes.POINTER(NodeData)
    node_input_p = ctypes.POINTER(NodeInput)
    node_loads_p = ctypes.POINTER(NodeLoads)
    section_p = ctypes.POINTER(Section)
    params_p = ctypes.POINTER(Params)
    beam_p = ctypes.POINTER(BeamInput)
    constraint_p = ctypes.POINTER(Constraint)
    mass_element_p = ctypes.POINTER(MassElement)
    spring_element_p = ctypes.POINTER(SpringElement)
    pose_p = ctypes.POINTER(Pose)
    vec3_p = ctypes.POINTER(Vec3)
    step_result_p = ctypes.POINTER(StepResult)

    lib.gebt_abi_version.argtypes = []
    lib.gebt_abi_version.restype = size_t

    # model
    lib.gebt_model_create.argtypes = [params_p, handle_p]
    lib.gebt_model_create.restype = status
    lib.gebt_model_destroy.argtypes = [void_p]
    lib.gebt_model_destroy.restype = status
    lib.gebt_model_clone.argtypes = [void_p, handle_p]
    lib.gebt_model_clone.restype = status
    lib.gebt_model_set_params.argtypes = [void_p, params_p]
    lib.gebt_model_set_params.restype = status
    lib.gebt_model_set_gravity.argtypes = [void_p, vec3_p]
    lib.gebt_model_set_gravity.restype = status
    lib.gebt_model_add_beam.argtypes = [void_p, beam_p, size_t_p]
    lib.gebt_model_add_beam.restype = status
    lib.gebt_model_add_node.argtypes = [void_p, node_input_p, size_t_p]
    lib.gebt_model_add_node.restype = status
    lib.gebt_model_add_mass_element.argtypes = [void_p, mass_element_p]
    lib.gebt_model_add_mass_element.restype = status
    lib.gebt_model_add_spring_element.argtypes = [void_p, spring_element_p]
    lib.gebt_model_add_spring_element.restype = status
    lib.gebt_model_add_constraint.argtypes = [void_p, constraint_p, size_t_p]
    lib.gebt_model_add_constraint.restype = status
    lib.gebt_model_finalize.argtypes = [void_p]
    lib.gebt_model_finalize.restype = status
    lib.gebt_model_num_nodes.argtypes = [void_p]
    lib.gebt_model_num_nodes.restype = size_t
    lib.gebt_model_last_error.argtypes = [void_p, char_p, size_t, size_t_p]
    lib.gebt_model_last_error.restype = status

    # system
    lib.gebt_system_create.argtypes = [void_p, handle_p]
    lib.gebt_system_create.restype = status
    lib.gebt_system_destroy.argtypes = [void_p]
    lib.gebt_system_destroy.restype = status
    lib.gebt_system_step.argtypes = [void_p, step_result_p]
    lib.gebt_system_step.restype = status
    lib.gebt_system_set_node_load.argtypes = [void_p, size_t, double_p]
    lib.gebt_system_set_node_load.restype = status
    lib.gebt_system_add_node_load.argtypes = [void_p, size_t, double_p]
    lib.gebt_system_add_node_load.restype = status
    lib.gebt_system_set_node_loads.argtypes = [void_p, node_loads_p, size_t, size_t, size_t]
    lib.gebt_system_set_node_loads.restype = status
    lib.gebt_system_clear_loads.argtypes = [void_p]
    lib.gebt_system_clear_loads.restype = status
    lib.gebt_system_get_node_states.argtypes = [void_p, node_data_p, size_t, size_t, size_t]
    lib.gebt_system_get_node_states.restype = status
    lib.gebt_system_set_node_velocity.argtypes = [void_p, size_t, double_p]
    lib.gebt_system_set_node_velocity.restype = status
    lib.gebt_system_set_node_acceleration.argtypes = [void_p, size_t, double_p]
    lib.gebt_system_set_node_acceleration.restype = status
    lib.gebt_system_set_prescribed.argtypes = [void_p, size_t, pose_p]
    lib.gebt_system_set_prescribed.restype = status
    lib.gebt_system_set_constraint_control.argtypes = [void_p, size_t, ctypes.c_double]
    lib.gebt_system_set_constraint_control.restype = status
    lib.gebt_system_get_constraint_loads.argtypes = [void_p, double_p, size_t, size_t_p]
    lib.gebt_system_get_constraint_loads.restype = status
    lib.gebt_system_matrix_dimension.argtypes = [void_p]
    lib.gebt_system_matrix_dimension.restype = size_t
    lib.gebt_system_copy_structural_matrices.argtypes = [
        void_p,
        double_p,
        double_p,
        double_p,
        size_t,
        size_t_p,
    ]
    lib.gebt_system_copy_structural_matrices.restype = status
    lib.gebt_system_save.argtypes = [void_p]
    lib.gebt_system_save.restype = status
    lib.gebt_system_restore.argtypes = [void_p]
    lib.gebt_system_restore.restype = status
    lib.gebt_system_num_nodes.argtypes = [void_p]
    lib.gebt_system_num_nodes.restype = size_t
    lib.gebt_system_num_constraint_rows.argtypes = [void_p]
    lib.gebt_system_num_constraint_rows.restype = size_t
    lib.gebt_system_time.argtypes = [void_p]
    lib.gebt_system_time.restype = ctypes.c_double
    lib.gebt_system_time_step_index.argtypes = [void_p]
    lib.gebt_system_time_step_index.restype = size_t
    lib.gebt_system_last_error.argtypes = [void_p, char_p, size_t, size_t_p]
    lib.gebt_system_last_error.restype = status


_LIB = None
_LIB_PATH = None


def load_library(path=None):
    """Load and configure ``libgebt.so``, caching the result.

    The first call searches, in order: an explicit ``path``, the ``GEBT_LIB`` environment
    variable, the package's bundled ``_libs/libgebt.so``, ``<repo>/build/libgebt.so`` found by
    walking up from this file, and ``ctypes.util.find_library("gebt")``.  Nothing is loaded at
    import time.

    :raises ImportError: if no library is found, or if the loaded library's ABI major version
        differs from the version this package was written against.
    """
    global _LIB, _LIB_PATH
    if path is None and _LIB is not None:
        return _LIB
    resolved = path if path is not None else _resolve_library()
    try:
        lib = ctypes.CDLL(resolved)
    except OSError as error:
        raise ImportError(
            f"failed to load libgebt from {resolved!r}: {error}. "
            "Check GEBT_LIB or rebuild with `cmake -S . -B build -DBUILD_SHARED_LIBS=ON`."
        ) from error
    try:
        _bind(lib)
        version = int(lib.gebt_abi_version())
    except AttributeError as error:
        raise ImportError(
            f"{resolved!r} does not export the libgebt C ABI ({error}). "
            "It is probably an old or unrelated shared library; rebuild it and/or fix GEBT_LIB."
        ) from error
    major = (version >> 16) & 0xFFFF
    if major != _ABI_MAJOR:
        raise ImportError(
            f"incompatible libgebt ABI: {resolved!r} reports 0x{version:08x}, this package "
            f"expects major version {_ABI_MAJOR} (0x{GEBT_ABI_VERSION:08x}). Rebuild the library."
        )
    if path is None:
        _LIB = lib
        _LIB_PATH = resolved
    return lib


def _lib():
    """Return the cached CDLL, loading it on first use."""
    return load_library()


def loaded_library_path():
    """Path (or soname) of the library the package loaded; ``None`` before the first load."""
    _lib()
    return _LIB_PATH


def abi_version() -> int:
    """Return the C ABI version reported by the loaded library (``0x00010003`` for v1.3)."""
    return int(_lib().gebt_abi_version())


# ---------------------------------------------------------------------------------------------
# last_error: two-stage read (query length, then copy length + 1 bytes).  A NULL handle reads
# the thread-local fallback slot, which is where failures without a handle are recorded.
# ---------------------------------------------------------------------------------------------
def _read_last_error(function, handle) -> str:
    needed = ctypes.c_size_t(0)
    status = function(handle, None, 0, ctypes.byref(needed))
    if status != GEBT_OK:
        return ""
    size = int(needed.value)
    buffer = ctypes.create_string_buffer(size + 1)
    written = ctypes.c_size_t(0)
    status = function(handle, buffer, len(buffer), ctypes.byref(written))
    if status not in (GEBT_OK, GEBT_SIZE_MISMATCH):
        return ""
    return buffer.value.decode("utf-8", "replace")


def model_last_error(handle) -> str:
    """Last error message of a model handle (``None`` -> the thread-local fallback)."""
    return _read_last_error(_lib().gebt_model_last_error, handle)


def system_last_error(handle) -> str:
    """Last error message of a system handle (``None`` -> the thread-local fallback)."""
    return _read_last_error(_lib().gebt_system_last_error, handle)


def check_status(status: int, what: str, handle=None, system: bool = False) -> None:
    """Raise the mapped exception for a failing status; non-error statuses are ignored."""
    if status == GEBT_OK or status > 0:
        return
    try:
        text = system_last_error(handle) if system else model_last_error(handle)
    except Exception:  # a broken error path must not mask the original failure
        text = ""
    detail = text.strip() or "(no detail reported by libgebt)"
    exception = _STATUS_EXCEPTIONS.get(status, GebtError)
    raise exception(f"{what} failed with status {status}: {detail}")


# ---------------------------------------------------------------------------------------------
# Pose conversion: the C ABI's gebt_pose is [x, y, z, qw, qx, qy, qz].
# ---------------------------------------------------------------------------------------------
def make_pose(values) -> Pose:
    """Build a :class:`Pose` from a 7-element sequence ``[x, y, z, qw, qx, qy, qz]``."""
    pose = Pose()
    for index in range(7):
        pose.p[index] = float(values[index])
    return pose
