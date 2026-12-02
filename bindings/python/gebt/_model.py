"""Object model over the libgebt C ABI: ``Model``, ``System`` and the ``Simulation`` shell.

* :class:`Model` wraps ``gebt_model``: geometry, topology and constraint *definitions*.  It can
  be built with ``add_beam`` / ``add_node`` / ``add_mass_element`` / ``add_spring_element`` /
  ``add_constraint`` and is frozen by :meth:`Model.finalize`.
* :class:`System` wraps ``gebt_system``: one simulation (a private snapshot of a finalized
  model).  Create as many as you want from one model; they share nothing and may be stepped
  independently.  A system stays valid after the model handle is closed.
* :class:`Simulation` is the convenience shell used by the README: it holds a model plus one
  system, finalizing the model on construction, and forwards the common operations.

Threading: handles are **not thread safe** (each owns a mutable ``last_error`` slot and the
solver state is unsynchronised).  Use one handle per thread; distinct systems from the same
model are independent.
"""

from __future__ import annotations

import ctypes
import operator
from dataclasses import dataclass, replace

import numpy as np

from . import _capi

__all__ = [
    "SolutionParams",
    "StepResult",
    "Model",
    "System",
    "Simulation",
    "Fixed",
    "Prescribed",
    "RigidJoint",
    "RevoluteJoint",
    "RotationControl",
    "SphericalJoint",
    "RevoluteJointTorque",
]

_DOUBLE = ctypes.c_double
_DOUBLE_P = ctypes.POINTER(ctypes.c_double)


# ---------------------------------------------------------------------------------------------
# Value types
# ---------------------------------------------------------------------------------------------
@dataclass
class SolutionParams:
    """Solver / analysis parameters; mirrors ``gebt_params``.

    The defaults are the ones ``gebt_model_create(NULL, ...)`` documents: dynamic solve,
    ``dt = 0.01``, ``rho_inf = 0``, ``max_iter = 10``, ``atol = 1e-5``, ``rtol = 1e-3``,
    ``static_load_retries = 20``, zero gravity.
    """

    dynamic: bool = True
    dt: float = 0.01
    rho_inf: float = 0.0
    atol: float = 1e-5
    rtol: float = 1e-3
    max_iter: int = 10
    static_load_retries: int = 20
    gravity: tuple = (0.0, 0.0, 0.0)

    def __post_init__(self) -> None:
        if len(self.gravity) != 3:
            raise ValueError(f"gravity must have 3 components, got {len(self.gravity)}")
        if int(self.max_iter) < 0:
            raise ValueError(f"max_iter must be >= 0, got {self.max_iter}")
        if int(self.static_load_retries) < 0:
            raise ValueError(
                f"static_load_retries must be >= 0, got {self.static_load_retries}"
            )


@dataclass
class StepResult:
    """Result of one :meth:`System.step`.

    ``converged`` is a **physical** outcome, not an error: ``step()`` returns normally, and
    ``System.step(strict=True)`` is the opt-in that raises :class:`gebt.NotConverged`.

    ``errors`` is the convergence-error history when ``capture_errors=True`` (up to 64
    doubles; longer histories are truncated), otherwise ``None``.
    """

    converged: bool
    iterations: int
    solve_attempts: int
    load_factor: float
    linear_solve_failed: bool
    errors: object = None

    def __bool__(self) -> bool:
        return self.converged


# ---------------------------------------------------------------------------------------------
# Constraint descriptors (mirror the four v1 kinds of gebt_constraint)
# ---------------------------------------------------------------------------------------------
def _floats(value, length: int, what: str) -> np.ndarray:
    array = np.ascontiguousarray(value, dtype=np.float64).reshape(-1)
    if array.size != length:
        raise ValueError(f"{what} must have {length} components, got {array.size}")
    return array


def _index(value, what: str) -> int:
    try:
        index = operator.index(value)
    except TypeError:
        raise TypeError(f"{what} must be an integer, got {type(value).__name__}") from None
    if index < 0:
        raise _capi.GebtRangeError(f"{what} must be >= 0, got {index}")
    return index


class _ConstraintBase:
    """Common conversion into a ``gebt_constraint`` descriptor and its version header."""

    _KIND = -1

    def __init__(self, *, derive_offset: bool = True, offset=(0.0, 0.0, 0.0)) -> None:
        self.derive_offset = bool(derive_offset)
        self.offset = _floats(offset, 3, "offset")

    def _header_and_nodes(self, node_a: int, node_b: int) -> _capi.Constraint:
        descriptor = _capi.Constraint()
        descriptor.h.struct_size = ctypes.sizeof(_capi.Constraint)
        descriptor.h.abi_version = _capi.GEBT_ABI_VERSION
        descriptor.kind = self._KIND
        descriptor.derive_offset = 1 if self.derive_offset else 0
        descriptor.node_a = node_a
        descriptor.node_b = node_b
        for i in range(3):
            descriptor.offset.v[i] = float(self.offset[i])
        return descriptor

    def to_c(self) -> _capi.Constraint:  # pragma: no cover - overridden by subclasses
        raise NotImplementedError


@dataclass
class Fixed(_ConstraintBase):
    """Clamp one node (kynema's ``AddFixedBC``): zero displacement/rotation relative to the reference."""

    node: int
    derive_offset: bool = True
    offset: tuple = (0.0, 0.0, 0.0)

    _KIND = 0

    def __post_init__(self) -> None:
        self.node = _index(self.node, "node")

    def to_c(self) -> _capi.Constraint:
        return self._header_and_nodes(self.node, self.node)


@dataclass
class Prescribed(_ConstraintBase):
    """Drive one node to the enforced relative motion ``u`` (3-vector) + ``q`` (quaternion, w first)."""

    node: int
    u: tuple = (0.0, 0.0, 0.0)
    q: tuple = (1.0, 0.0, 0.0, 0.0)
    derive_offset: bool = True
    offset: tuple = (0.0, 0.0, 0.0)

    _KIND = 1

    def __post_init__(self) -> None:
        self.node = _index(self.node, "node")
        self.u = _floats(self.u, 3, "u")
        self.q = _floats(self.q, 4, "q (quaternion, w first)")

    def to_c(self) -> _capi.Constraint:
        descriptor = self._header_and_nodes(self.node, self.node)
        for i in range(3):
            descriptor.prescribed_u.v[i] = float(self.u[i])
        for i in range(4):
            descriptor.prescribed_q[i] = float(self.q[i])
        return descriptor


@dataclass
class RigidJoint(_ConstraintBase):
    """Weld ``node_b`` onto ``node_a``."""

    node_a: int
    node_b: int
    derive_offset: bool = True
    offset: tuple = (0.0, 0.0, 0.0)

    _KIND = 2

    def __post_init__(self) -> None:
        self.node_a = _index(self.node_a, "node_a")
        self.node_b = _index(self.node_b, "node_b")

    def to_c(self) -> _capi.Constraint:
        return self._header_and_nodes(self.node_a, self.node_b)


@dataclass
class RevoluteJoint(_ConstraintBase):
    """Hinge ``node_b`` to ``node_a`` about ``axis`` (expressed in the base node's reference frame)."""

    node_a: int
    node_b: int
    axis: tuple = (0.0, 0.0, 1.0)
    derive_offset: bool = True
    offset: tuple = (0.0, 0.0, 0.0)

    _KIND = 3

    def __post_init__(self) -> None:
        self.node_a = _index(self.node_a, "node_a")
        self.node_b = _index(self.node_b, "node_b")
        self.axis = _floats(self.axis, 3, "axis")

    def to_c(self) -> _capi.Constraint:
        descriptor = self._header_and_nodes(self.node_a, self.node_b)
        for i in range(3):
            descriptor.axis.v[i] = float(self.axis[i])
        return descriptor


@dataclass
class RotationControl(_ConstraintBase):
    """As :class:`RigidJoint` (6 rows), but the relative rotation about ``axis`` is driven to
    ``control`` radians.

    ``control`` is the **initial** commanded angle stored in the constraint descriptor.  It is an
    EXTERNAL input, not part of the saved solver state: drive it between steps with
    :meth:`System.set_constraint_control` (``save``/``restore`` does not roll it back).  ``axis``
    is expressed in the base node's reference frame and need not be normalised (a zero axis is not
    rejected here; the C side normalises it when it evaluates the residual).
    """

    node_a: int
    node_b: int
    axis: tuple = (0.0, 0.0, 1.0)
    control: float = 0.0
    derive_offset: bool = True
    offset: tuple = (0.0, 0.0, 0.0)

    _KIND = 4

    def __post_init__(self) -> None:
        self.node_a = _index(self.node_a, "node_a")
        self.node_b = _index(self.node_b, "node_b")
        self.axis = _floats(self.axis, 3, "axis")
        self.control = float(self.control)

    def to_c(self) -> _capi.Constraint:
        descriptor = self._header_and_nodes(self.node_a, self.node_b)
        for i in range(3):
            descriptor.axis.v[i] = float(self.axis[i])
        descriptor.control = self.control
        return descriptor


@dataclass
class SphericalJoint(_ConstraintBase):
    """Ball joint (3 rows): keep the two node **positions** together, leave all rotations free.

    ``node_a`` is the base and ``node_b`` the target.  The C ABI's core overload has no offset
    argument, so ``axis``, ``offset``, the ``prescribed_*`` fields and ``derive_offset`` are
    ignored: the central difference X0 = x0_target - x0_base is always derived from the reference
    geometry.  Compare :class:`RigidJoint`, which welds the orientations too (6 rows).
    """

    node_a: int
    node_b: int

    _KIND = 5

    def __post_init__(self) -> None:
        self.node_a = _index(self.node_a, "node_a")
        self.node_b = _index(self.node_b, "node_b")

    def to_c(self) -> _capi.Constraint:
        # kind 5 ignores every optional field; only the base/target nodes are read.
        descriptor = _capi.Constraint()
        descriptor.h.struct_size = ctypes.sizeof(_capi.Constraint)
        descriptor.h.abi_version = _capi.GEBT_ABI_VERSION
        descriptor.kind = self._KIND
        descriptor.node_a = self.node_a
        descriptor.node_b = self.node_b
        return descriptor


@dataclass
class RevoluteJointTorque(_ConstraintBase):
    """Hinge like :class:`RevoluteJoint` (5 rows) plus an applied torque about ``axis``.

    ``torque`` (N m) is the **initial** value stored in the descriptor's ``control`` slot; the
    torque is read from that slot on every residual evaluation and written into the target node's
    rotational residual.  It is an EXTERNAL input, not part of the saved solver state: drive it
    between steps with :meth:`System.set_constraint_control` (``save``/``restore`` does not roll it
    back).  ``axis`` is expressed in the base node's reference frame and need not be normalised;
    ``derive_offset``/``offset`` mean the same as for :class:`RevoluteJoint`.
    """

    node_a: int
    node_b: int
    axis: tuple = (0.0, 0.0, 1.0)
    torque: float = 0.0
    derive_offset: bool = True
    offset: tuple = (0.0, 0.0, 0.0)

    _KIND = 6

    def __post_init__(self) -> None:
        self.node_a = _index(self.node_a, "node_a")
        self.node_b = _index(self.node_b, "node_b")
        self.axis = _floats(self.axis, 3, "axis")
        self.torque = float(self.torque)

    def to_c(self) -> _capi.Constraint:
        descriptor = self._header_and_nodes(self.node_a, self.node_b)
        for i in range(3):
            descriptor.axis.v[i] = float(self.axis[i])
        descriptor.control = self.torque
        return descriptor


@dataclass(frozen=True)
class _ConstraintRecord:
    """Python-side snapshot of one added constraint: id, kind and initial prescribed pose.

    :meth:`System.set_prescribed` needs the *current* pose because the C ABI's
    ``gebt_system_set_prescribed`` always takes a complete ``gebt_pose``; the snapshot makes it
    possible to update only ``u`` or only ``q`` while the other half keeps its stored value.
    ``prescribed_u``/``prescribed_q`` are ``None`` for the non-prescribed kinds.
    """

    id: int
    kind: str
    prescribed_u: np.ndarray | None = None
    prescribed_q: np.ndarray | None = None

    def prescribed_pose(self) -> np.ndarray | None:
        """The cached 7-vector ``[x, y, z, qw, qx, qy, qz]``, or ``None`` if not prescribed."""
        if self.prescribed_u is None or self.prescribed_q is None:
            return None
        return np.concatenate([self.prescribed_u, self.prescribed_q])


def _snapshot_constraint(identifier: int, constraint: _ConstraintBase) -> _ConstraintRecord:
    """Copy the values the C ABI locked in when this descriptor was added."""
    if isinstance(constraint, Prescribed):
        return _ConstraintRecord(
            identifier, "Prescribed", constraint.u.copy(),
            _unit_or_raw_quaternion(constraint.q),
        )
    return _ConstraintRecord(identifier, type(constraint).__name__)


# ---------------------------------------------------------------------------------------------
# Small conversion helpers
# ---------------------------------------------------------------------------------------------
def _params_to_c(params: SolutionParams) -> _capi.Params:
    descriptor = _capi.Params()
    descriptor.h.struct_size = ctypes.sizeof(_capi.Params)
    descriptor.h.abi_version = _capi.GEBT_ABI_VERSION
    descriptor.dynamic = 1 if params.dynamic else 0
    descriptor.dt = float(params.dt)
    descriptor.rho_inf = float(params.rho_inf)
    descriptor.atol = float(params.atol)
    descriptor.rtol = float(params.rtol)
    descriptor.max_iter = int(params.max_iter)
    descriptor.static_load_retries = int(params.static_load_retries)
    for i, value in enumerate(params.gravity):
        descriptor.gravity.v[i] = float(value)
    return descriptor


def _pose(value, what: str) -> np.ndarray:
    return _floats(value, 7, what)


def _normalised_quaternion(value, what: str = "q (quaternion, w first)") -> np.ndarray:
    """``value`` as a unit quaternion, matching what the C ABI stores (its ``ToQuat`` normalises)."""
    quaternion = _floats(value, 4, what)
    norm = float(np.linalg.norm(quaternion))
    if not np.isfinite(norm) or norm == 0.0:
        raise ValueError(f"{what} must be a finite, non-zero quaternion, got {list(quaternion)}")
    return quaternion / norm


def _unit_or_raw_quaternion(value) -> np.ndarray:
    """Normalise when possible; otherwise pass the value through unchanged (C decides)."""
    quaternion = _floats(value, 4, "q (quaternion, w first)")
    norm = float(np.linalg.norm(quaternion))
    if np.isfinite(norm) and norm > 0.0:
        return quaternion / norm
    return quaternion


def _quadrature_rule(value) -> int:
    if isinstance(value, str):
        key = value.strip().lower().replace("_", "-")
        rules = {"gauss-legendre": 0, "legendre": 0, "gauss-lobatto": 1, "lobatto": 1}
        if key in rules:
            return rules[key]
        raise ValueError(
            f"quadrature must be 'gauss-legendre' or 'gauss-lobatto', got {value!r}"
        )
    if isinstance(value, int) and not isinstance(value, bool) and value in (0, 1):
        return value
    raise ValueError(
        f"quadrature must be 'gauss-legendre'/'gauss-lobatto' or 0/1, got {value!r}"
    )


def _quadrature_style(value) -> int:
    if isinstance(value, str):
        key = value.strip().lower().replace("_", "-")
        styles = {"segmented": 0, "whole-beam": 1, "wholebeam": 1}
        if key in styles:
            return styles[key]
        raise ValueError(f"style must be 'segmented' or 'whole-beam', got {value!r}")
    if isinstance(value, int) and not isinstance(value, bool) and value in (0, 1):
        return value
    raise ValueError(f"style must be 'segmented'/'whole-beam' or 0/1, got {value!r}")


def _root_kind(root):
    if isinstance(root, str):
        key = root.strip().lower()
        if key == "fixed":
            return 1, None
        if key == "free":
            return 0, None
        if key == "prescribed":
            # "prescribed" without a displacement is the clamped root: an enforced ZERO
            # displacement, i.e. the identity pose (what BeamBuilder::FixRoot uses).  It is the
            # natural spelling for the explicit-geometry path, where only the KIND matters.
            return 2, np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        raise ValueError(
            f"root must be 'fixed', 'free', 'prescribed' or ('prescribed', u7), got {root!r}"
        )
    if isinstance(root, int) and not isinstance(root, bool) and root in (0, 1, 2):
        return root, None
    if isinstance(root, (tuple, list)) and len(root) == 2:
        name, value = root
        if isinstance(name, str) and name.strip().lower() == "prescribed":
            return 2, _pose(value, "prescribed root u (7 values: xyz + quaternion)")
    raise ValueError(f"root must be 'fixed', 'free', 'prescribed' or ('prescribed', u7), got {root!r}")


def _matrix36(value, what: str) -> np.ndarray:
    array = np.ascontiguousarray(value, dtype=np.float64)
    if array.size != 36:
        raise ValueError(
            f"{what} must be a 6x6 matrix or 36 row-major values, got {array.size} values"
        )
    return array.reshape(36)


# ---------------------------------------------------------------------------------------------
# ABI v1.3 explicit geometry: parsing helpers for the node / quadrature arrays
# ---------------------------------------------------------------------------------------------
def _looks_like_points(value) -> bool:
    """True when ``value`` is a sequence of quadrature points, not a rule name/code.

    ``quadrature=`` carries the fitted path's RULE (a string or 0/1) and the explicit path's
    POINT LIST, so the two uses are told apart by type: anything iterable that is not a
    ``str``/``int`` is a point list.
    """
    return value is not None and not isinstance(value, (str, int))


def _quadrature_points(value, what: str = "quadrature") -> list:
    """Parse ``[(xi, weight), ...]`` into float pairs for ``gebt_quadrature_point[]``."""
    try:
        items = list(value)
    except TypeError:
        raise ValueError(
            f"{what} must be a sequence of (xi, weight) points, got {type(value).__name__}"
        ) from None
    if not items:
        raise ValueError(f"{what} must contain at least one (xi, weight) point")
    points = []
    for index, item in enumerate(items):
        try:
            length = len(item)
        except TypeError:
            raise ValueError(
                f"{what}[{index}] must be (xi, weight), got {item!r}"
            ) from None
        if length != 2:
            raise ValueError(
                f"{what}[{index}] must be (xi, weight), got {length} elements"
            )
        xi = float(item[0])
        weight = float(item[1])
        if not (-1.0 <= xi <= 1.0):
            raise ValueError(
                f"{what}[{index}] xi = {xi!r} is outside the element domain [-1, 1]"
            )
        points.append((xi, weight))
    return points


def _explicit_nodes(value) -> list:
    """Parse the ``nodes=`` argument into ``(s, x0, u0, v0, vd0)`` records.

    Accepted item shapes, matching what :meth:`Model.add_beam` documents:

    * ``(s, x0_7)``                            -- u0 = identity, v0 = vd0 = 0;
    * ``(s, x0_7, u0_7)``                      -- v0 = vd0 = 0;
    * ``(s, x0_7, u0_7, v0_6)``                -- vd0 = 0;
    * ``(s, x0_7, u0_7, v0_6, vd0_6)``         -- everything given.
    """
    try:
        items = list(value)
    except TypeError:
        raise ValueError(
            "nodes must be a sequence of (s, x0_7[, u0_7[, v0_6[, vd0_6]]]) items, "
            f"got {type(value).__name__}"
        ) from None
    identity = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
    zeros6 = np.zeros(6)
    records = []
    for index, item in enumerate(items):
        try:
            length = len(item)
        except TypeError:
            raise ValueError(
                f"nodes[{index}] must be (s, x0_7[, u0_7[, v0_6[, vd0_6]]]), got {item!r}"
            ) from None
        if length not in (2, 3, 4, 5):
            raise ValueError(
                f"nodes[{index}] must be (s, x0_7), (s, x0_7, u0_7), "
                f"(s, x0_7, u0_7, v0_6) or (s, x0_7, u0_7, v0_6, vd0_6), "
                f"got {length} elements"
            )
        records.append(
            (
                float(item[0]),
                _floats(item[1], 7, f"nodes[{index}] x0"),
                _floats(item[2], 7, f"nodes[{index}] u0") if length > 2 else identity,
                _floats(item[3], 6, f"nodes[{index}] v0") if length > 3 else zeros6,
                _floats(item[4], 6, f"nodes[{index}] vd0") if length > 4 else zeros6,
            )
        )
    if len(records) < 2:
        raise ValueError(
            "explicit geometry needs at least two nodes (one node is not a beam element), "
            f"got {len(records)}"
        )
    for index in range(1, len(records)):
        previous = records[index - 1][0]
        current = records[index][0]
        if current < previous:
            raise ValueError(
                f"nodes[{index}] s = {current!r} is smaller than nodes[{index - 1}] s = "
                f"{previous!r}; node s must be non-decreasing"
            )
    return records


def _node_input_array(records) -> ctypes.Array:
    """Build the ``gebt_node_input[n]`` AoS array from :func:`_explicit_nodes` records."""
    array = (_capi.NodeInput * len(records))()
    for index, (s, x0, u0, v0, vd0) in enumerate(records):
        node = array[index]
        for component in range(7):
            node.x0.p[component] = float(x0[component])
            node.u0.p[component] = float(u0[component])
        for component in range(6):
            node.v0[component] = float(v0[component])
            node.vd0[component] = float(vd0[component])
        node.s = float(s)
    return array


def _quadrature_array(points) -> ctypes.Array:
    """Build the ``gebt_quadrature_point[n]`` array from :func:`_quadrature_points` pairs."""
    array = (_capi.QuadraturePoint * len(points))()
    for index, (xi, weight) in enumerate(points):
        array[index].xi = float(xi)
        array[index].weight = float(weight)
    return array


# ---------------------------------------------------------------------------------------------
# Model: geometry/topology/constraint definitions; frozen by finalize()
# ---------------------------------------------------------------------------------------------
class Model:
    """Wrapper of one ``gebt_model`` handle.

    Build a model with :meth:`add_beam`, :meth:`add_node`, :meth:`add_mass_element`,
    :meth:`add_spring_element` and :meth:`add_constraint`, call :meth:`finalize`, then create as
    many systems as needed with :meth:`system`.  After ``finalize()`` the model is frozen
    (``add_*`` raises :class:`gebt.GebtModelFrozenError`) but remains usable as a template.
    ``dt <= 0`` and other parameter-domain violations raise :class:`gebt.GebtRangeError` (a
    ``ValueError``/``IndexError``) with the C-side message.

    Node numbering (ABI v1.1): every **standalone** node comes first, in :meth:`add_node` order
    (``0 .. n_standalone-1``), and every beam node follows in body order.  :meth:`add_node` returns
    that final global id immediately; the beam node ids are pure Python bookkeeping
    (``body_node_range``) and are only final once no more standalone nodes are added, i.e. at
    :meth:`finalize`.

    Parameters
    ----------
    params : SolutionParams, optional
        Solver parameters; keyword arguments are accepted as a shorthand
        (``Model(dynamic=True, dt=0.005)``).  With ``params`` given, keyword arguments
        override fields of that object.
    """

    def __init__(self, params: SolutionParams | None = None, **kwargs) -> None:
        if params is not None and not isinstance(params, SolutionParams):
            raise TypeError(
                f"params must be a gebt.SolutionParams, got {type(params).__name__}"
            )
        if params is None:
            params = SolutionParams(**kwargs)
        elif kwargs:
            params = replace(params, **kwargs)
        self._params = params
        self._h = None
        self._finalized = False
        # Node counts (element_order + 1) per beam, in add order: the pure-Python body/node map.
        self._body_node_counts: list[int] = []
        # Standalone-node ids, in add order.  The C side numbers them 0..n-1 before every beam
        # node, so len(_standalone_nodes) is the offset of body 0's first node.
        self._standalone_nodes: list[int] = []
        self._constraints: list[_ConstraintRecord] = []  # model-level constraints, in add order
        descriptor = _params_to_c(params)
        handle = ctypes.c_void_p()
        status = _capi._lib().gebt_model_create(ctypes.byref(descriptor), ctypes.byref(handle))
        _capi.check_status(status, "gebt_model_create")
        if not handle.value:
            raise _capi.GebtError("gebt_model_create returned no handle")
        self._h = handle

    @classmethod
    def _wrap(
        cls,
        handle,
        params: SolutionParams,
        finalized: bool,
        body_node_counts=(),
        constraints=(),
        standalone_nodes=(),
    ) -> "Model":
        model = cls.__new__(cls)
        model._params = params
        model._h = handle
        model._finalized = bool(finalized)
        model._body_node_counts = [int(count) for count in body_node_counts]
        model._standalone_nodes = [int(identifier) for identifier in standalone_nodes]
        model._constraints = list(constraints)
        return model

    # -- lifecycle --------------------------------------------------------------------------
    def _require_handle(self):
        if self._h is None:
            raise _capi.GebtStateError("Model is closed")
        return self._h

    def close(self) -> None:
        """Destroy the C handle.  Idempotent; systems created earlier stay valid."""
        handle = self._h
        if handle is None:
            return
        self._h = None
        self._finalized = False
        status = _capi._lib().gebt_model_destroy(handle)
        _capi.check_status(status, "gebt_model_destroy")

    def __enter__(self) -> "Model":
        self._require_handle()
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> bool:
        self.close()
        return False

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    def __repr__(self) -> str:
        state = "closed" if self._h is None else ("finalized" if self._finalized else "open")
        return f"<gebt.Model {state}>"

    # -- properties -------------------------------------------------------------------------
    @property
    def params(self) -> SolutionParams:
        """The solver parameters this model was created with."""
        return self._params

    @property
    def finalized(self) -> bool:
        """Whether :meth:`finalize` has succeeded (the model is frozen)."""
        return self._finalized

    @property
    def num_nodes(self) -> int:
        """Number of nodes in the finalized model; ``0`` before finalize.

        The count includes standalone nodes (which are numbered first) and every beam node.
        """
        return int(_capi._lib().gebt_model_num_nodes(self._require_handle()))

    @property
    def num_bodies(self) -> int:
        """Number of beam bodies added so far (in :meth:`add_beam` order)."""
        return len(self._body_node_counts)

    @property
    def num_standalone_nodes(self) -> int:
        """Number of standalone nodes added so far (in :meth:`add_node` order)."""
        return len(self._standalone_nodes)

    @property
    def standalone_nodes(self) -> list[int]:
        """Global ids of the standalone nodes, in :meth:`add_node` order (``0 .. n-1``)."""
        return list(self._standalone_nodes)

    def body_node_range(self, body: int) -> tuple[int, int]:
        """Node id range ``(start, stop)`` owned by beam ``body``, in add order.

        A beam with ``element_order = p`` contributes ``p + 1`` nodes, appended when the beam is
        added, so the node ids of body ``b`` are ``start .. stop - 1``.  Standalone nodes are
        numbered first (ABI v1.1), so the range is offset by the number of :meth:`add_node`
        calls made so far: the ids are final only once the model is finalized.  This is pure
        Python bookkeeping and therefore also available before :meth:`finalize` (ABI v1 exposes
        no body/node map of its own).
        """
        index = _index(body, "body")
        if index >= len(self._body_node_counts):
            raise _capi.GebtRangeError(
                f"no beam body with index {index} "
                f"(the model has {len(self._body_node_counts)} bodies)"
            )
        offset = len(self._standalone_nodes)
        start = offset + sum(self._body_node_counts[:index])
        return start, start + self._body_node_counts[index]

    def body_nodes(self, body: int) -> list[int]:
        """All node ids of beam ``body`` (``element_order + 1`` ids, ascending)."""
        start, stop = self.body_node_range(body)
        return list(range(start, stop))

    def root_node(self, body: int) -> int:
        """Node id of beam ``body``'s root (first node)."""
        return self.body_node_range(body)[0]

    def tip_node(self, body: int) -> int:
        """Node id of beam ``body``'s tip (last node)."""
        return self.body_node_range(body)[1] - 1

    # -- building ---------------------------------------------------------------------------
    def add_beam(
        self,
        *,
        element_order=None,
        ref_axis=None,
        sections,
        quadrature="gauss-legendre",
        style="whole-beam",
        section_refinement: int = 0,
        damping=None,
        root="fixed",
        root_position=None,
        root_velocity=None,
        root_acceleration=None,
        root_velocity_sets_acceleration: bool = True,
        twist=None,
        nodes=None,
    ) -> int:
        """Append one beam body and return its body index (0-based, in add order).

        Two mutually exclusive geometry paths:

        * **fitted** (``nodes is None``, the v1.0..v1.2 behaviour): ``element_order`` and
          ``ref_axis`` describe the sparse reference axis, and the library fits the nodes,
          places the root, refines the sections and generates the quadrature rule;
        * **explicit** (``nodes`` given, ABI v1.3): the caller supplies the FINAL discretisation
          -- nodes, sections and quadrature points -- and the library uses it verbatim: no
          reference-line fit, no root placement, no section refinement and no GL/GLL generator.
          ``element_order``, ``ref_axis``, ``style`` and ``section_refinement`` are ignored on
          this path (pass nothing); ``sections``, ``damping``, ``twist`` and ``root`` keep their
          meaning.

        Parameters
        ----------
        element_order : int, optional
            Fitted path only: spectral order ``p``; the beam gets ``p + 1`` nodes (``>= 1``).
            Required when ``nodes`` is not given.
        ref_axis : sequence of ``(s, (x, y, z))``, optional
            Fitted path only: reference-axis keypoints, ``s`` parametric in ``[0, 1]`` (first 0,
            last 1).  The library fits the sparse keypoints with a cubic spline.  Required when
            ``nodes`` is not given.
        sections : sequence of ``(s, mass6, stiffness6)``
            Sections.  ``mass6``/``stiffness6`` are 6x6 matrices (or 36 row-major doubles) in the
            material frame, section order ``[axial, shear1, shear2, bend1, bend2, torsion]``.
            On the fitted path they are USER sections (refined/interpolated by the library); on
            the explicit path they are used as given, with no refinement and no interpolation,
            and they must already be in the final material frame.
        quadrature : str, int or sequence, default ``"gauss-legendre"``
            Its meaning follows the geometry path:

            * fitted: the rule, ``"gauss-legendre"`` (0) or ``"gauss-lobatto"`` (1);
            * explicit: the sequence of ``(xi, weight)`` quadrature points, used verbatim in the
              given order.  ``xi`` is the element-domain abscissa in ``[-1, 1]``, ``weight`` the
              integration weight.  At least one point is required.
        style : str or int
            Fitted path only: ``"segmented"`` (0) or ``"whole-beam"`` (1).
        section_refinement : int
            Fitted path only: extra quadrature points between user sections.
        damping : sequence of 6 floats, optional
            Stiffness-proportional damping coefficients ``mu`` (default zeros).
        root : str or tuple
            ``"fixed"`` (1), ``"free"`` (0), ``"prescribed"`` (2, identity enforced displacement
            == clamped) or ``("prescribed", u7)`` (2), where ``u7`` is
            ``[dx, dy, dz, qw, qx, qy, qz]``.  On the explicit path this still applies, to the
            FIRST explicit node; ``root_position``/``root_velocity``/``root_acceleration`` are
            ignored there (the nodes carry their own global motion).
        root_position : 7 floats, optional
            Fitted path only: whole-beam placement ``[x, y, z, qw, qx, qy, qz]`` (default
            identity).  Ignored in explicit geometry mode.
        root_velocity, root_acceleration : 6 floats, optional
            Fitted path only: initial root velocity / acceleration (default zeros).  Ignored in
            explicit geometry mode.
        root_velocity_sets_acceleration : bool, default True
            ABI v1.1 initial-condition decomposition flag (C: ``root_velocity_sets_acceleration``);
            fitted path only (explicit nodes carry their own ``vd0``).

            * ``True`` (default: the v1.0 behaviour) - every node's initial acceleration is the
              full rigid-body field ``root_acceleration + alpha x r + w x (w x r)``, i.e. it
              includes the centripetal term.
            * ``False`` - velocity-only: ``v0 = root_velocity + w x r`` is unchanged but
              ``vd0 = root_acceleration + alpha x r`` has **no** centripetal term, so a zero
              ``root_acceleration`` starts every node's acceleration at exactly zero.

            ``True`` is the default so existing code keeps its old numerics; pass ``False``
            explicitly for the velocity-only initial state.
        twist : sequence of ``(s, angle)`` pairs, optional
            ABI v1.2 reference twist distribution about the material 1-axis (the beam tangent):
            ``s`` is a parametric station in ``[0, 1]`` and ``angle`` the twist in radians at that
            station.  Piecewise linear between stations; ``None`` (the default) or an empty
            sequence means zero twist everywhere, which leaves the numerics unchanged.

            The twist rotates the SECTION matrices (``M_star``, ``C_star``) by ``R C R^T`` at every
            refined section actually used for integration; it is never written into a node's
            reference orientation, and the caller must NOT pre-rotate the section matrices.  The
            stations must lie in ``[0, 1]`` and be strictly ascending; like the reference-axis
            keypoints, that is validated by the library at :meth:`finalize` (a station outside the
            range raises :class:`gebt.GebtInvalidArgumentError`, a ``ValueError``).  The usual
            complete distribution is ``[(0.0, angle), (1.0, angle)]``.
        nodes : sequence, optional
            ABI v1.3 explicit geometry.  One item per node, either ``(s, x0_7)``,
            ``(s, x0_7, u0_7)``, ``(s, x0_7, u0_7, v0_6)`` or
            ``(s, x0_7, u0_7, v0_6, vd0_6)``:

            * ``s`` -- the node's element parameter coordinate in ``[0, 1]`` (``xi = 2 s - 1``),
              non-decreasing across the list (equal neighbours are accepted);
            * ``x0_7 = [x, y, z, qw, qx, qy, qz]`` -- the GLOBAL reference pose (geometry, not
              state).  The nodes are used exactly as given: no fit, no root placement;
            * ``u0_7`` -- initial displacement + rotation relative to ``x0``, w first (default
              identity);
            * ``v0_6`` / ``vd0_6`` -- initial global velocity / acceleration (default zero).

            At least two nodes are required (one node is not a beam element).  The lists are
            copied into the model by the C call, so the Python arrays may be released right after
            :meth:`add_beam` returns.

        Returns
        -------
        int
            Body index of the new beam.
        """
        handle = self._require_handle()

        # ---- geometry mode: fitted (nodes is None) or explicit (ABI v1.3) --------------------
        explicit = nodes is not None
        node_records = None
        quad_points = None
        if explicit:
            node_records = _explicit_nodes(nodes)
            if not _looks_like_points(quadrature):
                raise ValueError(
                    "explicit geometry (nodes=...) requires quadrature as a sequence of "
                    f"(xi, weight) points, got {quadrature!r}"
                )
            quad_points = _quadrature_points(quadrature)
            order = len(node_records)  # node count, not the (ignored) spectral order
            rule = 0
            quad_style = 0
            refinement = 0
        else:
            if element_order is None:
                raise ValueError(
                    "element_order is required unless nodes are given (explicit geometry)"
                )
            if ref_axis is None:
                raise ValueError(
                    "ref_axis is required unless nodes are given (explicit geometry)"
                )
            order = int(element_order)
            if _looks_like_points(quadrature):
                # A quadrature POINT LIST without nodes is a self-inconsistent descriptor
                # (n_quadrature > 0 with n_nodes == 0).  Pass it through so the library reports
                # the error (C status -1 -> GebtInvalidArgumentError) instead of guessing here.
                quad_points = _quadrature_points(quadrature)
                rule = 0
            else:
                rule = _quadrature_rule(quadrature)
            quad_style = _quadrature_style(style)
            refinement = int(section_refinement)
            if refinement < 0:
                raise ValueError(f"section_refinement must be >= 0, got {section_refinement}")
        root_kind, prescribed_root = _root_kind(root)

        # Reference axis: keep both buffers alive until the C call returns (the library copies).
        # In explicit geometry mode this field group is ignored, so there is nothing to parse.
        points = []
        if not explicit:
            for index, item in enumerate(ref_axis):
                if len(item) != 2:
                    raise ValueError(
                        f"ref_axis[{index}] must be (s, (x, y, z)), got {len(item)} elements"
                    )
                s, xyz = item
                points.append((float(s), _floats(xyz, 3, f"ref_axis[{index}] xyz")))
        ref_s = np.array([point[0] for point in points], dtype=np.float64)
        ref_pts = np.empty((len(points), 3), dtype=np.float64)
        for index, point in enumerate(points):
            ref_pts[index] = point[1]

        # Sections: each carries its own version header, as the C ABI requires.
        section_count = len(sections)
        section_array = (_capi.Section * section_count)()
        for index, item in enumerate(sections):
            if len(item) != 3:
                raise ValueError(
                    f"sections[{index}] must be (s, mass6, stiffness6), got {len(item)} elements"
                )
            s, mass, stiffness = item
            section = section_array[index]
            section.h.struct_size = ctypes.sizeof(_capi.Section)
            section.h.abi_version = _capi.GEBT_ABI_VERSION
            section.s = float(s)
            mass36 = _matrix36(mass, f"sections[{index}] mass")
            stiffness36 = _matrix36(stiffness, f"sections[{index}] stiffness")
            ctypes.memmove(
                ctypes.addressof(section.mass), mass36.ctypes.data, 36 * ctypes.sizeof(_DOUBLE)
            )
            ctypes.memmove(
                ctypes.addressof(section.stiffness),
                stiffness36.ctypes.data,
                36 * ctypes.sizeof(_DOUBLE),
            )

        mu = np.zeros(6) if damping is None else _floats(damping, 6, "damping")
        root_pose = (
            _pose(root_position, "root_position")
            if root_position is not None
            else np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        )
        root_v = (
            _floats(root_velocity, 6, "root_velocity")
            if root_velocity is not None
            else np.zeros(6)
        )
        root_vd = (
            _floats(root_acceleration, 6, "root_acceleration")
            if root_acceleration is not None
            else np.zeros(6)
        )

        # v1.2 reference twist: two C-contiguous float64 arrays kept alive until the C call returns
        # (gebt_model_add_beam copies them).  An empty/None distribution stays a pure zero twist.
        twist_s = np.empty(0, dtype=np.float64)
        twist_angles = np.empty(0, dtype=np.float64)
        if twist:
            stations = []
            for index, item in enumerate(twist):
                if len(item) != 2:
                    raise ValueError(
                        f"twist[{index}] must be (s, angle), got {len(item)} elements"
                    )
                s, angle = item
                stations.append((float(s), float(angle)))
            twist_s = np.array([station[0] for station in stations], dtype=np.float64)
            twist_angles = np.array([station[1] for station in stations], dtype=np.float64)

        beam = _capi.BeamInput()
        beam.h.struct_size = ctypes.sizeof(_capi.BeamInput)
        beam.h.abi_version = _capi.GEBT_ABI_VERSION
        # Fitted-path knobs: written only on the fitted path.  In explicit geometry mode the
        # library ignores them, so they stay zero (and ref_s/ref_pts/n_ref stay NULL/0).
        if not explicit:
            beam.element_order = order
            beam.quadrature_rule = rule
            beam.quadrature_style = quad_style
            beam.section_refinement = refinement
            beam.ref_s = ref_s.ctypes.data_as(_DOUBLE_P)
            beam.ref_pts = ref_pts.ctypes.data_as(_DOUBLE_P)
            beam.n_ref = len(points)
        for i in range(6):
            beam.mu[i] = float(mu[i])
        beam.root_kind = root_kind
        if prescribed_root is not None:
            for i in range(7):
                beam.root_u.p[i] = float(prescribed_root[i])
        for i in range(7):
            beam.root_position.p[i] = float(root_pose[i])
        for i in range(6):
            beam.root_velocity.v[i] = float(root_v[i])
            beam.root_acceleration.v[i] = float(root_vd[i])
        beam.sections = ctypes.cast(section_array, ctypes.POINTER(_capi.Section))
        beam.n_sections = section_count
        # v1.1 explicit flag: the C record has no in-struct initialiser, so 0 (a zero-initialised
        # record) would select velocity-only.  Write it explicitly in both modes.
        beam.root_velocity_sets_acceleration = 1 if root_velocity_sets_acceleration else 0
        # v1.2 twist arrays: n_twist == 0 leaves both pointers NULL (the wrapper's default).
        beam.n_twist = int(twist_s.size)
        if twist_s.size:
            beam.ref_twist_s = twist_s.ctypes.data_as(_DOUBLE_P)
            beam.ref_twist = twist_angles.ctypes.data_as(_DOUBLE_P)

        # v1.3 explicit geometry arrays.  ``node_array``/``quadrature_array`` are locals, so both
        # buffers stay alive until gebt_model_add_beam has copied them and returned.
        node_array = None
        quadrature_array = None
        if explicit:
            node_array = _node_input_array(node_records)
            beam.nodes = ctypes.cast(node_array, ctypes.POINTER(_capi.NodeInput))
            beam.n_nodes = len(node_records)
        if quad_points is not None:
            quadrature_array = _quadrature_array(quad_points)
            beam.quadrature = ctypes.cast(
                quadrature_array, ctypes.POINTER(_capi.QuadraturePoint)
            )
            beam.n_quadrature = len(quad_points)

        body = ctypes.c_size_t(0)
        status = _capi._lib().gebt_model_add_beam(handle, ctypes.byref(beam), ctypes.byref(body))
        _capi.check_status(status, "gebt_model_add_beam", handle=handle)
        # Fitted: element_order p -> p + 1 nodes.  Explicit: exactly the nodes given.
        self._body_node_counts.append(order if explicit else order + 1)
        return int(body.value)

    def add_node(
        self,
        *,
        x0=(0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0),
        u0=(0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0),
        v0=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        vd0=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
    ) -> int:
        """Append one **standalone** node (a node belonging to no beam element) and return its id.

        Standalone nodes are numbered first: the n-th :meth:`add_node` call becomes global node
        ``n`` regardless of when the beams are added, so the returned id is final and beam node
        ids of body ``b`` start at ``num_standalone_nodes + sum(nodes of bodies < b)`` (see
        :meth:`body_node_range`).  A model may consist of standalone nodes alone (mass/spring or
        constraint-only models).

        The motion is stored **verbatim** (no rigid-body decomposition, unlike a beam root).

        Parameters
        ----------
        x0 : 7 floats, optional
            Reference pose ``[x, y, z, qw, qx, qy, qz]`` (geometry, not state).
        u0 : 7 floats, optional
            Initial displacement + rotation relative to ``x0``, quaternion w first; the default is
            the identity rotation.
        v0 : 6 floats, optional
            Initial velocity ``[vx, vy, vz, wx, wy, wz]`` (global frame).
        vd0 : 6 floats, optional
            Initial acceleration ``[ax, ay, az, alpha_x, alpha_y, alpha_z]`` (global frame).

        Returns
        -------
        int
            Final global node id (``0 .. num_standalone_nodes - 1``).
        """
        handle = self._require_handle()
        descriptor = _capi.NodeInput()
        for i, value in enumerate(_pose(x0, "x0")):
            descriptor.x0.p[i] = float(value)
        for i, value in enumerate(_pose(u0, "u0")):
            descriptor.u0.p[i] = float(value)
        for i, value in enumerate(_floats(v0, 6, "v0")):
            descriptor.v0[i] = float(value)
        for i, value in enumerate(_floats(vd0, 6, "vd0")):
            descriptor.vd0[i] = float(value)
        descriptor.s = 0.0  # a standalone node has no parametric location; the C side ignores this
        identifier = ctypes.c_size_t(0)
        status = _capi._lib().gebt_model_add_node(
            handle, ctypes.byref(descriptor), ctypes.byref(identifier)
        )
        _capi.check_status(status, "gebt_model_add_node", handle=handle)
        node_id = int(identifier.value)
        self._standalone_nodes.append(node_id)
        return node_id

    def add_mass_element(self, node: int, mass) -> "Model":
        """Attach a point mass / rigid body to ``node`` (standalone or beam node).  Chainable.

        Parameters
        ----------
        node : int
            Global node id.  An id that does not exist is reported by :meth:`finalize` with
            :class:`gebt.GebtRangeError` (``GEBT_OUT_OF_RANGE``), because beam nodes are only
            numbered by the finalize pass.
        mass : 6x6 matrix or 36 floats
            The 6x6 mass matrix ``M_star`` in the **material** frame, row major, in the same
            ``[axial, shear1, shear2, bend1, bend2, torsion]`` order as ``gebt_section.mass``.
            The solver rotates it into the inertial frame with the node's total orientation;
            ``M_star[0][0]`` is the mass, the first moment is read out of rows/columns 3..5 and
            the 3x3 block 3..5 is the inertia.

        Returns
        -------
        Model
            ``self`` (so calls can be chained).
        """
        handle = self._require_handle()
        index = _index(node, "node")
        matrix = _matrix36(mass, "mass")
        descriptor = _capi.MassElement()
        descriptor.h.struct_size = ctypes.sizeof(_capi.MassElement)
        descriptor.h.abi_version = _capi.GEBT_ABI_VERSION
        descriptor.node = index
        ctypes.memmove(
            ctypes.addressof(descriptor.M_star), matrix.ctypes.data, 36 * ctypes.sizeof(_DOUBLE)
        )
        status = _capi._lib().gebt_model_add_mass_element(handle, ctypes.byref(descriptor))
        _capi.check_status(status, "gebt_model_add_mass_element", handle=handle)
        return self

    def add_spring_element(self, node0: int, node1: int, stiffness: float,
                           undeformed_length: float) -> "Model":
        """Attach an axial spring between two nodes.  Chainable.

        The spring acts on the translational dofs only; its force is
        ``k * (l0 / l - 1) * (x1 - x0 + u1 - u0)`` with ``l = |x1 - x0 + u1 - u0|``, so
        ``undeformed_length`` is the natural length, not a slack.  Node ids follow the same rule
        as :meth:`add_mass_element`: an out-of-range id, or ``node0 == node1`` (a spring from a
        node to itself has no direction), is reported by :meth:`finalize`
        (:class:`gebt.GebtRangeError` / :class:`gebt.GebtInvalidArgumentError`).

        Returns
        -------
        Model
            ``self`` (so calls can be chained).
        """
        handle = self._require_handle()
        descriptor = _capi.SpringElement()
        descriptor.h.struct_size = ctypes.sizeof(_capi.SpringElement)
        descriptor.h.abi_version = _capi.GEBT_ABI_VERSION
        descriptor.node0 = _index(node0, "node0")
        descriptor.node1 = _index(node1, "node1")
        descriptor.stiffness = float(stiffness)
        descriptor.undeformed_length = float(undeformed_length)
        status = _capi._lib().gebt_model_add_spring_element(handle, ctypes.byref(descriptor))
        _capi.check_status(status, "gebt_model_add_spring_element", handle=handle)
        return self

    def add_constraint(self, constraint) -> int:
        """Append one constraint descriptor (``Fixed``/``Prescribed``/``RigidJoint``/
        ``RevoluteJoint``/``RotationControl``/``SphericalJoint``/``RevoluteJointTorque``).

        Returns the model-level constraint id (0-based, in add order).  Node ids are checked
        against the full model numbering by :meth:`finalize`, not here.
        """
        if not isinstance(constraint, _ConstraintBase):
            raise TypeError(
                "constraint must be gebt.Fixed, gebt.Prescribed, gebt.RigidJoint, "
                "gebt.RevoluteJoint, gebt.RotationControl, gebt.SphericalJoint or "
                f"gebt.RevoluteJointTorque, got {type(constraint).__name__}"
            )
        handle = self._require_handle()
        descriptor = constraint.to_c()
        identifier = ctypes.c_size_t(0)
        status = _capi._lib().gebt_model_add_constraint(
            handle, ctypes.byref(descriptor), ctypes.byref(identifier)
        )
        _capi.check_status(status, "gebt_model_add_constraint", handle=handle)
        record = _snapshot_constraint(int(identifier.value), constraint)
        self._constraints.append(record)
        return int(identifier.value)

    # -- freeze & derive --------------------------------------------------------------------
    def finalize(self) -> None:
        """Freeze the model: build the discrete model and validate it.  Idempotent."""
        handle = self._require_handle()
        status = _capi._lib().gebt_model_finalize(handle)
        _capi.check_status(status, "gebt_model_finalize", handle=handle)
        self._finalized = True

    def system(self) -> "System":
        """Create a new, independent :class:`System` (a deep snapshot of this model)."""
        handle = self._require_handle()
        out = ctypes.c_void_p()
        status = _capi._lib().gebt_system_create(handle, ctypes.byref(out))
        _capi.check_status(status, "gebt_system_create", system=True)
        if not out.value:
            raise _capi.GebtError("gebt_system_create returned no handle")
        return System._wrap(out, self._constraints)

    def clone(self) -> "Model":
        """Deep-copy the model (including its frozen flag, bodies and constraint list)."""
        handle = self._require_handle()
        out = ctypes.c_void_p()
        status = _capi._lib().gebt_model_clone(handle, ctypes.byref(out))
        _capi.check_status(status, "gebt_model_clone", handle=handle)
        if not out.value:
            raise _capi.GebtError("gebt_model_clone returned no handle")
        return Model._wrap(
            out, self._params, self._finalized, self._body_node_counts, self._constraints,
            self._standalone_nodes,
        )


# ---------------------------------------------------------------------------------------------
# System: one simulation, a private snapshot of a finalized model
# ---------------------------------------------------------------------------------------------
class System:
    """Wrapper of one ``gebt_system`` handle.

    Create systems with :meth:`Model.system`; the system owns a deep copy of the model, so it
    stays valid after the model handle is closed.  ``set_*_load`` **assigns**; ``add_*_load``
    accumulates.  Loads are global-frame ``[Fx, Fy, Fz, Mx, My, Mz]``.
    """

    def __init__(self, handle, constraints=()) -> None:
        self._h = handle
        # Cached per-constraint prescribed poses: gebt_system_set_prescribed always takes a full
        # pose, so Python remembers the last commanded [u3, q4] and only replaces the halves the
        # caller passes.  Initial values are the ones the Prescribed descriptors were added with.
        self._prescribed: dict[int, np.ndarray] = {}
        self._constraint_kinds: dict[int, str] = {}
        for record in constraints:
            self._constraint_kinds[record.id] = record.kind
            pose = record.prescribed_pose()
            if pose is not None:
                self._prescribed[record.id] = pose
        self._saved_prescribed: dict[int, np.ndarray] | None = None

    @classmethod
    def _wrap(cls, handle, constraints=()) -> "System":
        return cls(handle, constraints)

    # -- lifecycle --------------------------------------------------------------------------
    def _require_handle(self):
        if self._h is None:
            raise _capi.GebtStateError("System is closed")
        return self._h

    def close(self) -> None:
        """Destroy the C handle.  Idempotent."""
        handle = self._h
        if handle is None:
            return
        self._h = None
        status = _capi._lib().gebt_system_destroy(handle)
        _capi.check_status(status, "gebt_system_destroy", system=True)

    def __enter__(self) -> "System":
        self._require_handle()
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> bool:
        self.close()
        return False

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    def __repr__(self) -> str:
        state = "closed" if self._h is None else "open"
        return f"<gebt.System {state}>"

    # -- properties -------------------------------------------------------------------------
    @property
    def num_nodes(self) -> int:
        """Number of nodes in this system."""
        return int(_capi._lib().gebt_system_num_nodes(self._require_handle()))

    @property
    def num_constraint_rows(self) -> int:
        """Number of constraint rows (= size of the multiplier vector)."""
        return int(_capi._lib().gebt_system_num_constraint_rows(self._require_handle()))

    @property
    def num_system_dofs(self) -> int:
        """Dimension of the structural system: ``6 * num_nodes`` (ABI v1.2).

        This is the side length of each matrix returned by :meth:`structural_matrices`.  It is
        **not** the solver's full system size: the constraint rows
        (:attr:`num_constraint_rows`) are assembled in a separate block and are not part of it.
        """
        return int(_capi._lib().gebt_system_matrix_dimension(self._require_handle()))

    @property
    def time(self) -> float:
        """Simulation time = ``time_step_index * dt``, in seconds."""
        return float(_capi._lib().gebt_system_time(self._require_handle()))

    @property
    def time_step_index(self) -> int:
        """Number of steps taken so far."""
        return int(_capi._lib().gebt_system_time_step_index(self._require_handle()))

    # -- stepping ---------------------------------------------------------------------------
    def step(self, strict: bool = False, capture_errors: bool = False) -> StepResult:
        """Advance the solution by one step and return a :class:`StepResult`.

        Non-convergence is not an error: the result reports ``converged=False`` and the
        default call does not raise.  ``strict=True`` raises
        :class:`gebt.NotConverged` instead (the result is attached as ``.result``).
        ``capture_errors=True`` reads up to 64 doubles of convergence-error history into
        ``StepResult.errors``; longer histories are truncated (the step still succeeds).
        """
        handle = self._require_handle()
        result = _capi.StepResult()
        result.h.struct_size = ctypes.sizeof(_capi.StepResult)
        result.h.abi_version = _capi.GEBT_ABI_VERSION
        history = None
        needed = None
        if capture_errors:
            history = (ctypes.c_double * 64)()
            needed = ctypes.c_size_t(0)
            result.err_buf = ctypes.cast(history, _DOUBLE_P)
            result.err_cap = 64
            result.err_len = ctypes.pointer(needed)
        status = _capi._lib().gebt_system_step(handle, ctypes.byref(result))
        truncated = capture_errors and status == _capi.GEBT_SIZE_MISMATCH
        if not truncated:
            _capi.check_status(status, "gebt_system_step", handle=handle, system=True)
        errors = None
        if capture_errors:
            entries = int(needed.value)
            entries = min(entries, 64)
            errors = np.frombuffer(history, dtype=np.float64, count=entries).copy()
        step_result = StepResult(
            converged=bool(result.converged),
            iterations=int(result.iterations),
            solve_attempts=int(result.solve_attempts),
            load_factor=float(result.load_factor),
            linear_solve_failed=bool(result.linear_solve_failed),
            errors=errors,
        )
        if strict and not step_result.converged:
            raise _capi.NotConverged(
                f"step did not converge (iterations={step_result.iterations}, "
                f"load_factor={step_result.load_factor:g})",
                step_result,
            )
        return step_result

    # -- loads ------------------------------------------------------------------------------
    def set_node_load(self, node: int, loads) -> None:
        """Assign the external load of one node (global ``[Fx, Fy, Fz, Mx, My, Mz]``)."""
        handle = self._require_handle()
        index = _index(node, "node")
        record = _floats(loads, 6, "loads")
        status = _capi._lib().gebt_system_set_node_load(
            handle, index, record.ctypes.data_as(_DOUBLE_P)
        )
        _capi.check_status(status, "gebt_system_set_node_load", handle=handle, system=True)

    def add_node_load(self, node: int, loads) -> None:
        """Accumulate the external load of one node."""
        handle = self._require_handle()
        index = _index(node, "node")
        record = _floats(loads, 6, "loads")
        status = _capi._lib().gebt_system_add_node_load(
            handle, index, record.ctypes.data_as(_DOUBLE_P)
        )
        _capi.check_status(status, "gebt_system_add_node_load", handle=handle, system=True)

    def set_node_loads(self, loads) -> None:
        """Assign every node's load from a ``(num_nodes, 6)`` float64 array.

        The array is passed to the C ABI by pointer (no intermediate copy when it is already
        C-contiguous float64); the library copies it before returning.
        """
        handle = self._require_handle()
        count = self.num_nodes
        array = np.ascontiguousarray(loads, dtype=np.float64)
        if array.shape != (count, 6):
            raise ValueError(
                f"loads must have shape ({count}, 6) for this system, got {array.shape}"
            )
        status = _capi._lib().gebt_system_set_node_loads(
            handle, array.ctypes.data_as(ctypes.POINTER(_capi.NodeLoads)), 0, count, 0
        )
        _capi.check_status(status, "gebt_system_set_node_loads", handle=handle, system=True)

    def add_node_loads(self, loads) -> None:
        """Accumulate per-node loads from a ``(num_nodes, 6)`` array.

        The C ABI has no bulk-accumulate entry point, so this is one
        ``gebt_system_add_node_load`` call per node.
        """
        array = np.ascontiguousarray(loads, dtype=np.float64)
        count = self.num_nodes
        if array.shape != (count, 6):
            raise ValueError(
                f"loads must have shape ({count}, 6) for this system, got {array.shape}"
            )
        for node in range(count):
            self.add_node_load(node, array[node])

    def clear_loads(self) -> None:
        """Zero every node's external load."""
        handle = self._require_handle()
        status = _capi._lib().gebt_system_clear_loads(handle)
        _capi.check_status(status, "gebt_system_clear_loads", handle=handle, system=True)

    def set_tip_load(self, loads) -> None:
        """Convenience: assign the load of the **last** node.

        ABI v1 has no body/tip query, so "tip" means "last node of the model" (one beam built
        with the default node ordering).  Use :meth:`set_node_load` when the node index is
        known.
        """
        count = self.num_nodes
        if count == 0:
            raise _capi.GebtStateError("System has no nodes")
        self.set_node_load(count - 1, loads)

    # -- node initial conditions (ABI v1.2) -------------------------------------------------
    def set_node_velocity(self, node: int, velocity) -> None:
        """Overwrite one node's **current** velocity (ABI v1.2).

        This writes the solver STATE, not the model: it is meant to be called after the system is
        created and before the first step, to set an initial condition the rigid-body root field
        cannot express (a modal or otherwise non-rigid velocity field).  It edits the state, so
        :meth:`save`/:meth:`restore` covers it and calling it after a step changes the state the
        next step starts from.

        Parameters
        ----------
        node : int
            Node id (``0 .. num_nodes - 1``); an out-of-range id raises
            :class:`gebt.GebtRangeError` (an ``IndexError``).
        velocity : sequence of 6 floats
            ``[vx, vy, vz, wx, wy, wz]`` in the **global** frame.
        """
        handle = self._require_handle()
        index = _index(node, "node")
        record = _floats(velocity, 6, "velocity")
        status = _capi._lib().gebt_system_set_node_velocity(
            handle, index, record.ctypes.data_as(_DOUBLE_P)
        )
        _capi.check_status(status, "gebt_system_set_node_velocity", handle=handle, system=True)

    def set_node_acceleration(self, node: int, acceleration) -> None:
        """Overwrite one node's **current** acceleration (ABI v1.2).

        Same contract as :meth:`set_node_velocity`: it writes the solver state (used for a custom
        initial condition before the first step, covered by :meth:`save`/:meth:`restore`), and an
        out-of-range node raises :class:`gebt.GebtRangeError` (an ``IndexError``).
        """
        handle = self._require_handle()
        index = _index(node, "node")
        record = _floats(acceleration, 6, "acceleration")
        status = _capi._lib().gebt_system_set_node_acceleration(
            handle, index, record.ctypes.data_as(_DOUBLE_P)
        )
        _capi.check_status(
            status, "gebt_system_set_node_acceleration", handle=handle, system=True
        )

    # -- prescribed motion ------------------------------------------------------------------
    def set_prescribed(self, constraint_id: int, u=None, q=None) -> None:
        """Drive one ``gebt.Prescribed`` constraint to a new enforced pose.

        ``constraint_id`` is the **model-level** id returned by
        ``Model.add_constraint(gebt.Prescribed(...))`` (constraints are numbered in add order).
        The C ABI takes a complete pose, so the components not passed here keep their cached
        value, starting from the ``u``/``q`` the :class:`Prescribed` descriptor was added with.

        Parameters
        ----------
        constraint_id : int
            Model constraint id of a ``Prescribed`` constraint.  Any other kind raises
            :class:`gebt.GebtRangeError` (an ``IndexError``/``ValueError``).
        u : sequence of 3 floats, optional
            Displacement increment relative to the reference node position.
        q : sequence of 4 floats, optional
            Quaternion ``[w, x, y, z]``; normalised before it reaches C (as the C side does).
            As a shorthand, ``u`` may instead be a complete 7-element
            ``[x, y, z, qw, qx, qy, qz]`` pose when ``q`` is omitted.
        """
        handle = self._require_handle()
        identifier = _index(constraint_id, "constraint")
        if q is None and u is not None:
            full_pose = np.ascontiguousarray(u, dtype=np.float64).reshape(-1)
            if full_pose.size == 7:
                self.set_prescribed(identifier, u=full_pose[0:3], q=full_pose[3:7])
                return
        pose = self._prescribed.get(identifier)
        if pose is None:
            kind = self._constraint_kinds.get(identifier)
            if kind is None:
                raise _capi.GebtRangeError(
                    f"no model constraint with id {identifier} "
                    f"(the model has {len(self._constraint_kinds)})"
                )
            raise _capi.GebtRangeError(
                f"constraint {identifier} is a {kind} constraint; only a Prescribed constraint "
                "takes a prescribed pose"
            )
        pose = pose.copy()
        if u is not None:
            pose[0:3] = _floats(u, 3, "u")
        if q is not None:
            pose[3:7] = _normalised_quaternion(q)
        descriptor = _capi.make_pose(pose)
        status = _capi._lib().gebt_system_set_prescribed(
            handle, identifier, ctypes.byref(descriptor)
        )
        _capi.check_status(
            status, "gebt_system_set_prescribed", handle=handle, system=True
        )
        self._prescribed[identifier] = pose

    def prescribed_pose(self, constraint_id: int) -> np.ndarray:
        """The pose :meth:`set_prescribed` would keep for the components it is not given."""
        identifier = _index(constraint_id, "constraint")
        pose = self._prescribed.get(identifier)
        if pose is None:
            kind = self._constraint_kinds.get(identifier, "unknown")
            raise _capi.GebtRangeError(
                f"constraint {identifier} has no cached prescribed pose ({kind})"
            )
        return pose.copy()

    # -- constraint drive signal ------------------------------------------------------------
    def set_constraint_control(self, constraint_id: int, value: float) -> None:
        """Drive one ``gebt.RotationControl`` (kind 4) or ``gebt.RevoluteJointTorque`` (kind 6).

        ``constraint_id`` is the **model-level** id returned by ``Model.add_constraint(...)``
        (constraints are numbered in add order).  The value is an EXTERNAL input to the solver,
        not part of its state: it is read on the next step and ``save``/``restore`` does **not**
        roll it back (the last value written stays in force).  The descriptor's ``control`` field
        only supplies the initial value.

        Parameters
        ----------
        constraint_id : int
            Model constraint id of a ``RotationControl`` or ``RevoluteJointTorque`` constraint.
            An id that does not exist, or one naming another kind (a plain ``RevoluteJoint``
            included), raises :class:`gebt.GebtRangeError` (an ``IndexError``/``ValueError``), as
            the C layer reports ``GEBT_OUT_OF_RANGE``.
        value : float
            ``RotationControl``: the commanded relative rotation about the constraint's ``axis``,
            radians.  ``RevoluteJointTorque``: the applied torque about the constraint's ``axis``,
            N m.  Both are read on every residual evaluation of the next step.
        """
        handle = self._require_handle()
        identifier = _index(constraint_id, "constraint")
        control = float(value)
        kind = self._constraint_kinds.get(identifier)
        if kind is not None and kind not in ("RotationControl", "RevoluteJointTorque"):
            raise _capi.GebtRangeError(
                f"constraint {identifier} is a {kind} constraint; only a RotationControl or a "
                "RevoluteJointTorque constraint takes a control value"
            )
        status = _capi._lib().gebt_system_set_constraint_control(handle, identifier, control)
        _capi.check_status(
            status, "gebt_system_set_constraint_control", handle=handle, system=True
        )

    # -- state ------------------------------------------------------------------------------
    def read_node_states(self, out=None) -> np.ndarray:
        """Copy the node states into ``out`` (or a new ``(num_nodes,)`` structured array).

        ``out``, when given, must be a one-dimensional, C-contiguous ``gebt.NODE_DTYPE``
        array holding at least ``num_nodes`` records; the first ``num_nodes`` records are
        overwritten and a larger buffer's tail is left untouched.  A too-small buffer raises
        :class:`gebt.GebtSizeError`; a wrong dtype/shape/contiguity raises ``ValueError``.
        """
        handle = self._require_handle()
        count = int(_capi._lib().gebt_system_num_nodes(handle))
        if out is None:
            out = np.empty(count, dtype=_capi.NODE_DTYPE)
        else:
            if not isinstance(out, np.ndarray):
                raise TypeError(f"out must be a numpy.ndarray, got {type(out).__name__}")
            if out.dtype != _capi.NODE_DTYPE:
                raise ValueError(
                    f"out must have dtype gebt.NODE_DTYPE (itemsize 264), got {out.dtype}"
                )
            if out.ndim != 1:
                raise ValueError(f"out must be one-dimensional, got shape {out.shape}")
            if not out.flags.c_contiguous:
                raise ValueError("out must be C contiguous")
            if out.size < count:
                raise _capi.GebtSizeError(
                    f"out holds {out.size} node records but the system has {count}; "
                    "allocate np.empty(system.num_nodes, dtype=gebt.NODE_DTYPE)"
                )
        if count:
            status = _capi._lib().gebt_system_get_node_states(
                handle,
                out.ctypes.data_as(ctypes.POINTER(_capi.NodeData)),
                0,
                count,
                0,
            )
            _capi.check_status(
                status, "gebt_system_get_node_states", handle=handle, system=True
            )
        return out

    def node_states(self) -> np.ndarray:
        """Return a new ``(num_nodes,)`` structured array of the current node states."""
        return self.read_node_states()

    def constraint_loads(self) -> np.ndarray:
        """Return the constraint multipliers (constraint-row loads) as a new float64 array."""
        handle = self._require_handle()
        needed = ctypes.c_size_t(0)
        status = _capi._lib().gebt_system_get_constraint_loads(
            handle, None, 0, ctypes.byref(needed)
        )
        _capi.check_status(
            status, "gebt_system_get_constraint_loads", handle=handle, system=True
        )
        rows = int(needed.value)
        loads = np.empty(rows, dtype=np.float64)
        if rows:
            status = _capi._lib().gebt_system_get_constraint_loads(
                handle, loads.ctypes.data_as(_DOUBLE_P), rows, ctypes.byref(needed)
            )
            _capi.check_status(
                status, "gebt_system_get_constraint_loads", handle=handle, system=True
            )
        return loads

    # -- structural matrices (ABI v1.2) -----------------------------------------------------
    def structural_matrices(self):
        """Export the structural mass, stiffness and damping matrices as ``(M, K, C)``.

        Each matrix is a dense ``(num_system_dofs, num_system_dofs)`` float64 ``numpy.ndarray``,
        **row major** (``matrix[row, col]``), where ``n = num_system_dofs = 6 * num_nodes``.  They
        are the structural operator at the **current** state (beam elements plus point masses and
        springs), exactly like the C++ facade's ``GetMassMatrix``/``GetStiffnessMatrix``/
        ``GetDampingMatrix``:

        * constraint blocks are NOT included: the solver's core matrices are
          ``(n + num_constraint_rows)`` square and only the top-left ``n x n`` block is exported;
        * the rows/columns of constrained nodes keep their original values (no elimination) -- a
          caller that wants the reduced operator applies its own boundary conditions;
        * the stiffness is the tangent at the current state (geometric/initial-stress terms
          included).  Call it before stepping for the reference-configuration tangent;
        * the damping matrix is ``diag(mu) * C``-like stiffness-proportional damping, zero when
          every ``mu`` is zero.

        The C ABI is two-stage (query the dimension, then fill); this method does both, allocating
        the three ``n x n`` buffers.  The dimension can also be read from
        :attr:`num_system_dofs` (``gebt_system_matrix_dimension``), which is useful to allocate
        buffers once and reuse them across calls.

        Returns
        -------
        tuple of numpy.ndarray
            ``(mass, stiffness, damping)``, each ``(n, n)`` C-contiguous float64.
        """
        handle = self._require_handle()
        needed = ctypes.c_size_t(0)
        status = _capi._lib().gebt_system_copy_structural_matrices(
            handle, None, None, None, 0, ctypes.byref(needed)
        )
        _capi.check_status(
            status, "gebt_system_copy_structural_matrices", handle=handle, system=True
        )
        dimension = int(needed.value)
        matrices = [np.empty((dimension, dimension), dtype=np.float64) for _ in range(3)]
        if dimension:
            mass, stiffness, damping = matrices
            status = _capi._lib().gebt_system_copy_structural_matrices(
                handle,
                mass.ctypes.data_as(_DOUBLE_P),
                stiffness.ctypes.data_as(_DOUBLE_P),
                damping.ctypes.data_as(_DOUBLE_P),
                dimension * dimension,
                ctypes.byref(needed),
            )
            _capi.check_status(
                status, "gebt_system_copy_structural_matrices", handle=handle, system=True
            )
        return tuple(matrices)

    # -- save / restore ---------------------------------------------------------------------
    def save(self) -> None:
        """Save the complete state (motion, multipliers, prescribed values) for a later restore."""
        handle = self._require_handle()
        status = _capi._lib().gebt_system_save(handle)
        _capi.check_status(status, "gebt_system_save", handle=handle, system=True)
        # The C save slot includes the prescribed values, so mirror it to keep set_prescribed's
        # "unspecified component keeps its current value" contract after a restore.
        self._saved_prescribed = {
            identifier: pose.copy() for identifier, pose in self._prescribed.items()
        }

    def restore(self) -> None:
        """Restore the state saved by the last :meth:`save` (raises if never saved)."""
        handle = self._require_handle()
        status = _capi._lib().gebt_system_restore(handle)
        _capi.check_status(status, "gebt_system_restore", handle=handle, system=True)
        if self._saved_prescribed is not None:
            self._prescribed = {
                identifier: pose.copy()
                for identifier, pose in self._saved_prescribed.items()
            }


# ---------------------------------------------------------------------------------------------
# Simulation: convenience shell that owns one system built from a model
# ---------------------------------------------------------------------------------------------
class Simulation:
    """Convenience shell: a model plus one system, finalizing the model on construction.

    The model may be shared/borrowed: :meth:`close` destroys only the system this simulation
    created (it never destroys the model passed in).  Use ``with`` for scoping::

        with gebt.Simulation(model) as sim:
            sim.set_tip_load([0, 0, 150, 0, 0, 0])
            result = sim.step()

    The explicit two-level API (:class:`Model` + :class:`System`) remains available when more
    than one system is needed.
    """

    def __init__(self, model: Model) -> None:
        if not isinstance(model, Model):
            raise TypeError(f"model must be a gebt.Model, got {type(model).__name__}")
        self._model = model
        self._system = None
        if not model.finalized:
            model.finalize()
        self._system = model.system()

    @property
    def model(self) -> Model:
        """The model this simulation is built from (borrowed, not owned)."""
        return self._model

    @property
    def system(self) -> System:
        """The system this simulation drives."""
        if self._system is None:
            raise _capi.GebtStateError("Simulation is closed")
        return self._system

    def close(self) -> None:
        """Destroy the simulation's system.  The model passed in is left open.  Idempotent."""
        system = self._system
        if system is None:
            return
        self._system = None
        system.close()

    def __enter__(self) -> "Simulation":
        if self._system is None:
            raise _capi.GebtStateError("Simulation is closed")
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> bool:
        self.close()
        return False

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    def __repr__(self) -> str:
        state = "closed" if self._system is None else "open"
        return f"<gebt.Simulation {state}>"

    # -- forwarded operations ---------------------------------------------------------------
    def step(self, strict: bool = False, capture_errors: bool = False) -> StepResult:
        """Advance one step; see :meth:`System.step`."""
        return self.system.step(strict=strict, capture_errors=capture_errors)

    def set_node_load(self, node: int, loads) -> None:
        self.system.set_node_load(node, loads)

    def add_node_load(self, node: int, loads) -> None:
        self.system.add_node_load(node, loads)

    def set_node_loads(self, loads) -> None:
        self.system.set_node_loads(loads)

    def add_node_loads(self, loads) -> None:
        self.system.add_node_loads(loads)

    def clear_loads(self) -> None:
        self.system.clear_loads()

    def set_tip_load(self, loads) -> None:
        self.system.set_tip_load(loads)

    def set_node_velocity(self, node: int, velocity) -> None:
        self.system.set_node_velocity(node, velocity)

    def set_node_acceleration(self, node: int, acceleration) -> None:
        self.system.set_node_acceleration(node, acceleration)

    def set_prescribed(self, constraint_id: int, u=None, q=None) -> None:
        self.system.set_prescribed(constraint_id, u=u, q=q)

    def prescribed_pose(self, constraint_id: int) -> np.ndarray:
        return self.system.prescribed_pose(constraint_id)

    def set_constraint_control(self, constraint_id: int, value: float) -> None:
        self.system.set_constraint_control(constraint_id, value)

    def read_node_states(self, out=None) -> np.ndarray:
        return self.system.read_node_states(out=out)

    def node_states(self) -> np.ndarray:
        return self.system.node_states()

    def constraint_loads(self) -> np.ndarray:
        return self.system.constraint_loads()

    def structural_matrices(self):
        """Export ``(M, K, C)``; see :meth:`System.structural_matrices`."""
        return self.system.structural_matrices()

    def save(self) -> None:
        self.system.save()

    def restore(self) -> None:
        self.system.restore()

    @property
    def num_nodes(self) -> int:
        return self.system.num_nodes

    @property
    def num_constraint_rows(self) -> int:
        return self.system.num_constraint_rows

    @property
    def num_system_dofs(self) -> int:
        return self.system.num_system_dofs

    @property
    def time(self) -> float:
        return self.system.time

    @property
    def time_step_index(self) -> int:
        return self.system.time_step_index
