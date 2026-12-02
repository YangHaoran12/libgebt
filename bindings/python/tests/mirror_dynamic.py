"""Python mirrors of the C++ dynamic / joint tests (``tests/*.cpp`` and ``tests/xval_*.cpp``).

Each entry of :data:`CASES` is keyed by the **ctest name** of the C++ counterpart and builds the
same physical case through the public Python API, returning a :class:`mirror_common.CaseRun`
with the final accepted ``(n_nodes, 7)`` ``[ux, uy, uz, qw, qx, qy, qz]`` state.  Cases whose
C++ binary runs several configurations (load levels, joint layouts, blade counts) also expose a
``*_results()`` helper with one record per configuration, so ``test_mirror_dynamic.py`` can
reproduce every assertion the C++ test makes -- not just the final state of the pair the
:class:`CaseRun` contract keeps.

Construction notes (what the C ABI can and cannot express)
-----------------------------------------------------------
* ``tests/two_beam_joint.cpp``, ``tests/bearing_chain.cpp``, ``tests/hub_multi_blade.cpp`` and
  ``tests/revolute_joint.cpp`` build their models out of explicit ``Model::AddNode`` /
  ``BeamElement`` calls.  ABI v1 (``include/gebt/gebt_c.h``) has no node-only body, so a
  standalone (massless) node is created here as one beam whose mass **and** stiffness matrices
  are zero: the two ghost nodes exist only to be constrained (fixed / jointed / prescribed) and
  contribute no force, internal energy or inertia.  This is a construction device, not extra
  physics; the resulting model is the same massless-joint topology the C++ test builds.
* A beam's nodes always come from the reference-axis fit, so the C++ cases that hand-place their
  nodes at uniform ``s`` with a custom quadrature rule (``tests/revolute_joint.cpp``: 5 nodes at
  ``s = i/4``, ``{{-0.5, 1}, {0.5, 1}}``) cannot be reproduced discretisation-for-discretisation.
  That test only asserts *qualitative* behaviour (a static solve is singular, a dynamic one
  converges), which is what the mirror checks; its printed tip deflection is reported, not
  asserted.  The other three cases use GLL nodes + whole-beam Gauss-Legendre quadrature, which is
  exactly what ``add_beam(element_order=..., section_refinement=...)`` builds, and were checked
  against the C++ binaries: ``two_beam_joint`` and ``hub_multi_blade`` agree digit for digit.
* A ``CaseRun`` holds the *physical* nodes in the same add order the C++ test builds them (e.g.
  hub first for ``hub_multi_blade``, base/hinge before the beam for ``bearing_chain``), with the
  inert ghost nodes dropped, so a C++ state dump of the same ctest matches row for row.

Golden cases (``xval_*``)
-------------------------
:func:`dynamic_composite_trajectory` reproduces every step of
``xval/golden/dynamic_composite.tsv`` -- the same case (and criterion) as ``test_golden.py``,
here as the mirror of the ``xval_dynamic_composite`` ctest.

:func:`rotating_beam_trajectory` and :func:`massless_trajectory` run their golden case, but the
strict golden comparison is **not achievable through ABI v1**; the exact reason is recorded in
:data:`GOLDEN_SKIPS` (with the measured deviation) instead of being papered over with a loosened
tolerance.  Their ``CASES`` entries still run the case and return its final state.
"""

from __future__ import annotations

import contextlib
import os
from dataclasses import dataclass, field

import numpy as np

import gebt

from mirror_common import CaseRun

__all__ = [
    "CASES",
    "SKIPPED",
    "GOLDEN_SKIPS",
    "Golden",
    "GoldenMeasurement",
    "GOLDEN_DIR",
    "dynamic_composite_trajectory",
    "rotating_beam_trajectory",
    "massless_trajectory",
    "two_beam_joint_results",
    "bearing_chain_results",
    "hub_multi_blade_results",
    "revolute_joint_results",
    "load_golden",
    "measure_golden",
    "check_golden",
]

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
GOLDEN_DIR = os.path.join(_REPO_ROOT, "xval", "golden")

# ---------------------------------------------------------------------------------------------
# Section matrices, copied from the C++ tests (material frame, order
# [axial, shear1, shear2, bend1, bend2, torsion]).
# ---------------------------------------------------------------------------------------------
# tests/dynamic_composite_case.hpp:37-52 == conftest.composite_section; also tests/two_beam_joint.cpp:13-19,
# tests/bearing_chain.cpp:21-27, tests/hub_multi_blade.cpp:14-20 (their Sm has M(4,4)=0.4097e-2).
COMPOSITE_MASS = np.diag(
    [8.538e-2, 8.538e-2, 8.538e-2, 1.4433e-2, 0.4097e-2, 1.0336e-2]
)
COMPOSITE_STIFFNESS = np.array(
    [
        [1368.17e3, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 88.56e3, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 38.78e3, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 16.9600e3, 17.6100e3, -0.3510e3],
        [0.0, 0.0, 0.0, 17.6100e3, 59.1200e3, -0.3700e3],
        [0.0, 0.0, 0.0, -0.3510e3, -0.3700e3, 141.470e3],
    ],
    dtype=np.float64,
)
# tests/rotating_beam_fixture.hpp:30-46: same stiffness, M(4,4) = 0.40972e-2 (six significant
# digits, unlike the 0.4097e-2 of the dynamic-composite section).
ROTATING_MASS = np.diag(
    [8.538e-2, 8.538e-2, 8.538e-2, 1.4433e-2, 0.40972e-2, 1.0336e-2]
)
ROTATING_STIFFNESS = COMPOSITE_STIFFNESS
# tests/revolute_joint.cpp:15-16 (deliberately light and soft: the case is about joint rank).
REVOLUTE_MASS = np.diag([1.0, 1.0, 1.0, 0.1, 0.05, 0.05])
REVOLUTE_STIFFNESS = np.diag([1e4, 1e4, 1e4, 1e3, 1e3, 1e3])

#: Mass/stiffness of the ghost beam that materialises standalone (massless) ABI-v1 nodes.
_GHOST_MASS = np.zeros((6, 6))
_GHOST_STIFFNESS = np.zeros((6, 6))

_ZERO6 = np.zeros(6)

# Rotating-beam fixture constants (tests/rotating_beam_fixture.hpp:24-26).
HUB_SIZE = 2.0
TIME_STEP = 0.01
OMEGA = 0.1


# ---------------------------------------------------------------------------------------------
# Small construction helpers
# ---------------------------------------------------------------------------------------------
def _new_model(**params) -> gebt.Model:
    return gebt.Model(**params)


@contextlib.contextmanager
def _finalized_system(model: gebt.Model):
    """Finalize ``model`` and yield its single system; always close both handles afterwards."""
    try:
        model.finalize()
        system = model.system()
    except BaseException:
        model.close()
        raise
    try:
        yield system
    finally:
        try:
            system.close()
        finally:
            model.close()


def _add_beam(
    model: gebt.Model,
    *,
    length: float,
    order: int,
    mass: np.ndarray,
    stiffness: np.ndarray,
    quadrature_points: int | None = None,
    start=(0.0, 0.0, 0.0),
    direction=(1.0, 0.0, 0.0),
    root="free",
    root_velocity=None,
) -> int:
    """Add one straight uniform beam; returns its body index.

    The C++ tests hand ``BeamElement`` an explicit quadrature list; a uniform two-section beam
    with ``section_refinement = quadrature_points - 1`` and the whole-beam style produces the
    same sections and the same Gauss-Legendre points at them.
    """
    origin = np.asarray(start, dtype=np.float64).reshape(3)
    tip = origin + float(length) * np.asarray(direction, dtype=np.float64).reshape(3)
    points = order + 1 if quadrature_points is None else int(quadrature_points)
    return model.add_beam(
        element_order=order,
        quadrature="gauss-legendre",
        style="whole-beam",
        section_refinement=points - 1,
        ref_axis=[(0.0, tuple(origin)), (1.0, tuple(tip))],
        sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],
        damping=_ZERO6,
        root=root,
        root_velocity=root_velocity,
    )


def _add_ghost_nodes(model: gebt.Model) -> tuple[int, int]:
    """Materialise two standalone nodes (ABI v1 has no node-only body).

    A zero-mass, zero-stiffness beam spanning ``(0, 0, 0) -> (1, 0, 0)`` contributes no force,
    energy or inertia; callers keep both nodes fixed (or jointed with explicit zero offsets), so
    only the node ids matter.  Returns ``(first_node, second_node)``.
    """
    body = _add_beam(
        model,
        length=1.0,
        order=1,
        mass=_GHOST_MASS,
        stiffness=_GHOST_STIFFNESS,
        quadrature_points=1,
    )
    first = model.root_node(body)
    return first, first + 1


def _displacements(system: gebt.System) -> np.ndarray:
    """Current node displacement/rotation ``(n_nodes, 7)`` as a fresh contiguous array."""
    states = system.node_states()
    return np.ascontiguousarray(states["displacement"], dtype=np.float64)


# ---------------------------------------------------------------------------------------------
# Golden files: parser + criterion (mirrors xval/golden.hpp and test_golden._load_golden)
# ---------------------------------------------------------------------------------------------
@dataclass
class Golden:
    """One ``xval/golden/*.tsv`` file: metadata header + one row per recorded step."""

    case: str
    columns: list
    steps: list
    values: list
    rtol: float = 1e-6
    atol: float = 1e-8
    step_gap: int = 1
    path: str = ""


def load_golden(case_or_path: str) -> Golden:
    """Load ``xval/golden/<case_or_path>.tsv``; accept a bare case name or a full path."""
    path = case_or_path
    if not os.path.isabs(path) and not os.path.isfile(path):
        path = os.path.join(GOLDEN_DIR, case_or_path)
        if not path.endswith(".tsv"):
            path += ".tsv"
    golden = Golden(case=os.path.basename(path), columns=[], steps=[], values=[], path=path)
    with open(path, encoding="utf-8") as stream:
        for line in stream:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                body = line[1:].strip()
                key, separator, value = body.partition(":")
                if not separator:
                    continue
                key = key.strip()
                value = value.strip()
                if key == "case":
                    golden.case = value
                elif key == "columns":
                    golden.columns = value.split()
                elif key == "tol":
                    for token in value.split():
                        name, _, number = token.partition("=")
                        if name == "rtol":
                            golden.rtol = float(number)
                        elif name == "atol":
                            golden.atol = float(number)
                elif key == "step_gap":
                    golden.step_gap = int(value)
                continue
            tokens = line.split()
            step = int(tokens[0])
            row = [float(token) for token in tokens[1:]]
            if len(row) != len(golden.columns):
                raise AssertionError(
                    f"{path}: row {step} has {len(row)} values, expected {len(golden.columns)}"
                )
            if golden.steps and step != golden.steps[-1] + golden.step_gap:
                raise AssertionError(
                    f"{path}: step gap: {golden.steps[-1]} then {step} "
                    f"(declared step_gap = {golden.step_gap})"
                )
            golden.steps.append(step)
            golden.values.append(row)
    if not golden.columns:
        raise AssertionError(f"{path}: no '# columns:' line")
    if not golden.values:
        raise AssertionError(f"{path}: no data rows")
    return golden


def _sign_aligned(actual: np.ndarray, reference: np.ndarray) -> np.ndarray:
    """Flip quaternion blocks of ``actual`` whose dot with ``reference`` is negative.

    ``q`` and ``-q`` are the same rotation, so a 2*pi wrap must not read as an error.  Node-major
    rows are 7-wide blocks ``[ux, uy, uz, qw, qx, qy, qz]``; a 7-column row (e.g.
    ``dynamic_composite``'s tip-only golden) is one block.
    """
    aligned = np.array(actual, dtype=np.float64, copy=True)
    for start in range(0, aligned.size - 6, 7):
        if float(np.dot(aligned[start + 3:start + 7], reference[start + 3:start + 7])) < 0.0:
            aligned[start + 3:start + 7] = -aligned[start + 3:start + 7]
    return aligned


@dataclass
class GoldenMeasurement:
    """Worst-case agreement with one golden file, in the golden's own criterion."""

    label: str
    rows: int
    columns: int
    atol: float
    rtol: float
    worst_abs: float = 0.0
    worst_ratio: float = 0.0
    worst_step: int = 0
    worst_column: str = ""
    failures: list = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.failures

    def __str__(self) -> str:
        return (
            f"{self.label}: {self.rows} steps x {self.columns} columns vs golden "
            f"(atol={self.atol:g} rtol={self.rtol:g}); worst |d|={self.worst_abs:.3e}, "
            f"worst ratio-to-tol={self.worst_ratio:.3f} at step {self.worst_step} "
            f"({self.worst_column})"
        )


def measure_golden(rows, golden: Golden, label: str = "") -> GoldenMeasurement:
    """Compare ``rows`` (one flat array per golden row) with ``golden``; never raises on values."""
    rows = [np.asarray(row, dtype=np.float64).reshape(-1) for row in rows]
    if len(rows) != len(golden.values):
        raise AssertionError(f"{label}: {len(rows)} rows vs {len(golden.values)} golden rows")
    measurement = GoldenMeasurement(
        label=label or golden.case,
        rows=len(rows),
        columns=len(golden.columns),
        atol=golden.atol,
        rtol=golden.rtol,
    )
    for step, actual, want_row in zip(golden.steps, rows, golden.values):
        want = np.asarray(want_row, dtype=np.float64)
        if actual.size != want.size:
            raise AssertionError(
                f"{label}: step {step} has {actual.size} values, expected {want.size}"
            )
        difference = np.abs(_sign_aligned(actual, want) - want)
        tolerance = golden.atol + golden.rtol * np.abs(want)
        ratio = difference / tolerance
        index = int(np.argmax(ratio))
        if ratio[index] > measurement.worst_ratio:
            measurement.worst_ratio = float(ratio[index])
            measurement.worst_step = step
            measurement.worst_column = golden.columns[index]
        measurement.worst_abs = max(measurement.worst_abs, float(difference.max()))
        if np.any(difference > tolerance):
            measurement.failures.append(
                (
                    step,
                    golden.columns[index],
                    float(actual[index]),
                    float(want[index]),
                    float(difference[index]),
                    float(tolerance[index]),
                )
            )
    return measurement


def check_golden(rows, golden: Golden, label: str = "") -> GoldenMeasurement:
    """Apply ``|actual - golden| <= atol + rtol*|golden|``; raise ``AssertionError`` on a miss."""
    measurement = measure_golden(rows, golden, label)
    if measurement.failures:
        step, column, got, want, difference, tolerance = measurement.failures[0]
        raise AssertionError(
            f"{measurement}: first failure at step {step} ({column}): "
            f"got {got!r}, want {want!r}, |d|={difference:.3e} > tol {tolerance:.3e}"
        )
    return measurement


#: Why the two rotating-beam golden trajectories cannot be compared strictly through ABI v1.
GOLDEN_SKIPS = {
    "xval_rotating_beam": (
        "strict golden comparison is infeasible through ABI v1: add_beam(root_velocity=...) "
        "initialises a full rigid-body state, i.e. v = omega x r AND vd0 = omega x (omega x r) "
        "(src/api/internal.cpp PositionBodyInSpace, from kynema node.hpp:191-246). The C++ "
        "fixture tests/rotating_beam_fixture.hpp:64-70 sets v0 only, so the golden starts with "
        "vd0 = 0. ABI v1 cannot set a velocity without that acceleration, and it shifts the first "
        "step by ~2.4e-7 (ux5), four orders above the golden's atol=1e-12. Re-running the C++ "
        "fixture with vd0 = omega x (omega x r) reproduces the Python trajectory exactly, so the "
        "difference is that ABI convention, not the binding. The case itself (10 converged steps, "
        "prescribed pose tracked exactly) is still exercised below."
    ),
    "xval_massless": (
        "same limitation as xval_rotating_beam: the beam gets root_velocity=0.1 rad/s about z, "
        "and ABI v1's rigid-body initialisation also sets the centripetal vd0 the C++ fixture "
        "(tests/rotating_beam_fixture.hpp) leaves at zero; the beam-node trajectory therefore "
        "differs from the golden by ~2.4e-7 against atol=1e-12. The massless hub itself is "
        "reproduced exactly (zero-mass ghost beam + RigidJoint + Prescribed, pose tracked to "
        "machine precision), only the strict trajectory criterion is skipped."
    ),
}

#: ctest cases that cannot be expressed through ABI v1 at all, with the concrete reason.
SKIPPED = {
    "xval_rotation_control": (
        "needs Model::AddRotationControl (tests/xval_rotation_control.cpp:39-46) to pin the pitch "
        "about x; ABI v1 exposes no RotationControl constraint."
    ),
    "xval_compound_rotation": (
        "needs a RotationControl composed with a prescribed azimuth rotation "
        "(tests/xval_compound_rotation.cpp); ABI v1 has no RotationControl constraint."
    ),
    "xval_generator_torque": (
        "needs a revolute joint carrying an applied generator torque and three extra massless "
        "chain nodes (tests/xval_generator_torque.cpp:14-16,34-49); ABI v1 has neither a joint "
        "torque input nor node-only bodies."
    ),
    "xval_revolute_joint": (
        "needs two extra massless hub/ground nodes and a zero-axis revolute joint exercising the "
        "normalised-offset fallback (tests/xval_revolute_joint.cpp:34-53); node-only bodies do "
        "not exist in ABI v1, and the 0.1 rad/s initial spin hits the same vd0 convention gap as "
        "xval_rotating_beam."
    ),
    "xval_heavy_top": (
        "needs a MassElement (rigid body m=15, J=diag(...)) under gravity and a 3-row spherical "
        "joint (tests/xval_heavy_top.cpp); ABI v1 has no mass element and no spherical joint."
    ),
    "xval_heavy_top_regression": (
        "same MassElement + spherical-joint model as xval_heavy_top (tests/heavy_top_case.hpp)."
    ),
    "xval_mass_force": (
        "needs a free MassElement driven by nodal force/torque (tests/xval_mass_force.cpp); ABI "
        "v1 has no mass element."
    ),
    "xval_precession": (
        "needs a free rigid body (MassElement with inertia) (tests/xval_precession.cpp); ABI v1 "
        "has no mass element."
    ),
    "xval_spring_mass": (
        "needs a SpringElement between a fixed node and a MassElement "
        "(tests/xval_spring_mass.cpp); ABI v1 has neither."
    ),
    "xval_beam_damping": (
        "its initial velocity is the first eigenvector of K v = lambda M v, exported with "
        "ExtractSystemMatrices() (tests/xval_beam_damping.cpp:1-30); ABI v1 has no system-matrix "
        "export, so the golden's starting state cannot be reproduced."
    ),
    "xval_iea15mw": (
        "the 11-node geometry carries a reference twist and per-node explicit positions "
        "(xval/data/iea15mw_beam.tsv, tests/xval_iea15mw.cpp:33-90); ABI v1 derives nodes from a "
        "plain reference axis and has no twist arrays, so the model cannot be rebuilt exactly "
        "(and 1000 steps are out of scope for this mirror)."
    ),
}


# ---------------------------------------------------------------------------------------------
# xval_dynamic_composite golden case (tests/xval_dynamic_composite.cpp,
# tests/dynamic_composite_case.hpp): clamped 5-node composite beam, tip Fz = 150, dt = 0.005,
# rho_inf = 0, 200 steps.
# ---------------------------------------------------------------------------------------------
DYNAMIC_COMPOSITE_STEPS = 200
DYNAMIC_COMPOSITE_DT = 0.005
DYNAMIC_COMPOSITE_TIP_FORCE = 150.0

_DYNAMIC_COMPOSITE_PARAMS = dict(
    dynamic=True,
    dt=DYNAMIC_COMPOSITE_DT,
    rho_inf=0.0,
    atol=1e-7,
    rtol=1e-5,
    max_iter=15,
    static_load_retries=1,
)


def dynamic_composite_trajectory(
    tip_force: float = DYNAMIC_COMPOSITE_TIP_FORCE,
) -> tuple[list, CaseRun]:
    """Run the ``dynamic_composite`` case; return ``(per-step tip states, CaseRun)``.

    ``per_step`` holds one ``(7,)`` ``[ux, uy, uz, qw, qx, qy, qz]`` tip row per step, matching
    the golden's ``# columns:`` line; the returned :class:`CaseRun` carries the final accepted
    full state of all 5 nodes.
    """
    golden = load_golden("dynamic_composite")
    steps = len(golden.steps)
    assert steps == DYNAMIC_COMPOSITE_STEPS  # the case is defined for 200 steps (1 s)
    model = _new_model(**_DYNAMIC_COMPOSITE_PARAMS)
    body = _add_beam(
        model,
        length=10.0,
        order=4,
        mass=COMPOSITE_MASS,
        stiffness=COMPOSITE_STIFFNESS,
        quadrature_points=5,
        root="fixed",
    )
    tip = model.tip_node(body)
    with _finalized_system(model) as system:
        system.set_node_load(tip, [0.0, 0.0, float(tip_force), 0.0, 0.0, 0.0])
        per_step: list = []
        final = None
        for _ in range(steps):
            system.step(strict=True)  # the golden was generated fully converged
            states = _displacements(system)
            per_step.append(states[tip].copy())
            final = states
    return per_step, CaseRun(
        name="xval_dynamic_composite",
        steps=steps,
        dt=DYNAMIC_COMPOSITE_DT,
        states=final,
    )


# ---------------------------------------------------------------------------------------------
# xval_rotating_beam (tests/xval_rotating_beam.cpp): 6-node beam along x, root at (2,0,0),
# rigid-body spin 0.1 rad/s about z, prescribed root rotation advancing 0.1 rad/s, dt = 0.01,
# rho_inf = 0.9, 5 iterations, 10 steps.  Uses System.set_prescribed every step.
# ---------------------------------------------------------------------------------------------
def _prescribed_root_pose(step_index: int) -> tuple[np.ndarray, np.ndarray]:
    """Root pose commanded at 1-based step ``step_index`` (C++ Case::Step)."""
    angle = OMEGA * TIME_STEP * step_index
    quaternion = np.array(
        [np.cos(0.5 * angle), 0.0, 0.0, np.sin(0.5 * angle)], dtype=np.float64
    )
    displacement = np.array(
        [
            HUB_SIZE * np.cos(angle) - HUB_SIZE,
            HUB_SIZE * np.sin(angle),
            0.0,
        ],
        dtype=np.float64,
    )
    return displacement, quaternion


def rotating_beam_trajectory() -> tuple[list, CaseRun]:
    """Run the ``xval_rotating_beam`` case; return ``(per-step (6,7) states, CaseRun)``.

    Steps are advanced with ``System.set_prescribed`` on the model-level ``Prescribed``
    constraint at the beam root, exactly like ``model.SetPrescribedDisplacement`` in the C++ test.
    """
    golden = load_golden("rotating_beam_step_convergence")
    steps = len(golden.steps)
    model = _new_model(
        dynamic=True, dt=TIME_STEP, rho_inf=0.9, max_iter=5, atol=1e-5, rtol=1e-3
    )
    body = _add_beam(
        model,
        length=10.0,
        order=5,
        mass=ROTATING_MASS,
        stiffness=ROTATING_STIFFNESS,
        quadrature_points=7,  # 7-point GL, as in tests/rotating_beam_fixture.hpp:48-56
        start=(HUB_SIZE, 0.0, 0.0),
        root="free",
        root_velocity=[0.0, 0.0, 0.0, 0.0, 0.0, OMEGA],  # v = omega x r about the origin
    )
    prescribed = model.add_constraint(
        gebt.Prescribed(model.root_node(body), u=(0.0, 0.0, 0.0), q=(1.0, 0.0, 0.0, 0.0))
    )
    states = []
    with _finalized_system(model) as system:
        for step_index in range(1, steps + 1):
            displacement, quaternion = _prescribed_root_pose(step_index)
            system.set_prescribed(prescribed, u=displacement, q=quaternion)
            system.step(strict=True)
            states.append(_displacements(system))
    return states, CaseRun(
        name="xval_rotating_beam", steps=steps, dt=TIME_STEP, states=states[-1]
    )


# ---------------------------------------------------------------------------------------------
# xval_massless (tests/xval_massless.cpp): the rotating beam above, its root carried by a
# RigidJoint from a massless hub whose rotation is prescribed step by step; golden has 7 node
# blocks (6 beam nodes, then the hub).
# ---------------------------------------------------------------------------------------------
def massless_trajectory() -> tuple[list, CaseRun]:
    """Run the ``xval_massless`` case; return ``(per-step (7,7) states, CaseRun)``.

    Node order matches the golden: the six beam nodes, then the massless hub node.  ABI v1 has
    no node-only body, so the hub (and one dummy node, fixed) come from a zero-mass ghost beam;
    both see no force, and the hub is driven only by its ``Prescribed`` constraint.
    """
    golden = load_golden("rotating_beam_massless")
    steps = len(golden.steps)
    model = _new_model(
        dynamic=True, dt=TIME_STEP, rho_inf=0.9, max_iter=5, atol=1e-5, rtol=1e-3
    )
    beam = _add_beam(
        model,
        length=10.0,
        order=5,
        mass=ROTATING_MASS,
        stiffness=ROTATING_STIFFNESS,
        quadrature_points=7,
        start=(HUB_SIZE, 0.0, 0.0),
        root="free",
        root_velocity=[0.0, 0.0, 0.0, 0.0, 0.0, OMEGA],
    )
    hub, dummy = _add_ghost_nodes(model)
    # tests/xval_massless.cpp:40-41: a rigid joint from the hub to the beam root (reference
    # offset = (2,0,0), derived from the node positions exactly as the C++ overload does), then
    # the hub's prescribed rotation.  The dummy ghost node must be pinned so the zero-mass beam
    # introduces no free (singular) dof.
    model.add_constraint(gebt.RigidJoint(hub, model.root_node(beam)))
    prescribed = model.add_constraint(
        gebt.Prescribed(hub, u=(0.0, 0.0, 0.0), q=(1.0, 0.0, 0.0, 0.0))
    )
    model.add_constraint(gebt.Fixed(dummy))
    node_order = model.body_nodes(beam) + [hub]
    states = []
    with _finalized_system(model) as system:
        for step_index in range(1, steps + 1):
            angle = OMEGA * TIME_STEP * step_index
            quaternion = np.array(
                [np.cos(0.5 * angle), 0.0, 0.0, np.sin(0.5 * angle)], dtype=np.float64
            )
            system.set_prescribed(prescribed, u=(0.0, 0.0, 0.0), q=quaternion)
            system.step(strict=True)
            states.append(_displacements(system)[node_order])
    return states, CaseRun(
        name="xval_massless", steps=steps, dt=TIME_STEP, states=states[-1]
    )


# ---------------------------------------------------------------------------------------------
# two_beam_joint (tests/two_beam_joint.cpp): two independent 7-node beams (x in [0,10] and
# [10,20]), beam A's root clamped, A's tip rigidly jointed to B's root, transverse load Fz on
# B's tip; static solve for F = 1, 10, 100, 1000.
# ---------------------------------------------------------------------------------------------
TWO_BEAM_FORCES = (1.0, 10.0, 100.0, 1e3)
TWO_BEAM_EXPECTED = {
    # Printed by ./build/gebt_two_beam_joint (tests/two_beam_joint.cpp:57-59):
    #   F: (converged, iterations, load_factor, tip uz, |lambda|)
    1.0: (True, 4, 1.0000, 6.581774e-02, 2.241e01),
    10.0: (True, 6, 1.0000, 6.569086e-01, 2.239e02),
    100.0: (True, 17, 1.0000, 5.676112e00, 2.118e03),
    1e3: (False, 11, 0.2550, 1.019616e01, 4.644e03),
}


_TWO_BEAM_PARAMS = dict(
    dynamic=False, dt=1.0, rho_inf=1.0, atol=1e-11, rtol=1e-9, max_iter=20
)


def _two_beam_model() -> tuple[gebt.Model, int]:
    """Two independent 7-node beams (x in [0,10] and [10,20]) rigidly jointed at x = 10.

    Returns ``(model, tip_node_of_second_beam)``; beam A's root is clamped, exactly as
    tests/two_beam_joint.cpp:45-50 builds it.
    """
    model = _new_model(**_TWO_BEAM_PARAMS)
    first = _add_beam(
        model, length=10.0, order=6, mass=COMPOSITE_MASS, stiffness=COMPOSITE_STIFFNESS
    )
    second = _add_beam(
        model, length=10.0, order=6, mass=COMPOSITE_MASS, stiffness=COMPOSITE_STIFFNESS,
        start=(10.0, 0.0, 0.0),
    )
    model.add_constraint(gebt.Fixed(model.root_node(first)))
    model.add_constraint(gebt.RigidJoint(model.tip_node(first), model.root_node(second)))
    return model, model.tip_node(second)


def two_beam_joint_results(forces=TWO_BEAM_FORCES) -> dict:
    """Run every load level; one record per force ``{converged, iterations, load_factor, ...}``."""
    results = {}
    for force in forces:
        model, tip = _two_beam_model()
        with _finalized_system(model) as system:
            system.set_node_load(tip, [0.0, 0.0, force, 0.0, 0.0, 0.0])
            result = system.step()
            states = _displacements(system)
            loads = system.constraint_loads()
            results[force] = dict(
                converged=bool(result.converged),
                iterations=int(result.iterations),
                load_factor=float(result.load_factor),
                tip_uz=float(states[tip][2]),
                constraint_norm=float(np.linalg.norm(loads)),
                n_nodes=int(system.num_nodes),
                n_rows=int(system.num_constraint_rows),
            )
    return results


def two_beam_joint_case() -> CaseRun:
    """CaseRun for the ``two_beam_joint`` ctest: final state at the last converged load (F=100)."""
    model, tip = _two_beam_model()
    with _finalized_system(model) as system:
        system.set_node_load(tip, [0.0, 0.0, 100.0, 0.0, 0.0, 0.0])
        system.step()
        states = _displacements(system)
    return CaseRun(name="two_beam_joint", steps=1, dt=0.0, states=states)


# ---------------------------------------------------------------------------------------------
# bearing_chain (tests/bearing_chain.cpp): fixed base -> revolute joint -> hinge node -> rigid
# joint -> beam root.  Static (singular, one free spin about x) and dynamic variants; the third
# C++ mode uses RotationControl, which ABI v1 does not have.
# ---------------------------------------------------------------------------------------------
BEARING_EXPECTED = {
    # Printed by ./build/gebt_bearing_chain (tests/bearing_chain.cpp:80-82):
    #   mode: (converged, tip uz)     [static tip differs only along the undetermined spin]
    "static": (True, 5.438328e00),
    "dynamic": (True, 9.275811e-03),
}


def _bearing_model(dynamic: bool) -> tuple[gebt.Model, int, list[int]]:
    """Build the bearing-chain model.

    Returns ``(model, beam_tip_node, run_order)`` where ``run_order`` lists the node ids in the
    order tests/bearing_chain.cpp builds them: base, hinge, then the seven beam nodes.  The case
    run uses that order (and drops the inert ghost dummy node) so a C++ state dump of the same
    ctest can be compared row for row.
    """
    model = _new_model(
        dynamic=dynamic,
        dt=1e-3 if dynamic else 1.0,
        rho_inf=1.0,
        atol=1e-11,
        rtol=1e-9,
        max_iter=20,
    )
    beam = _add_beam(
        model, length=10.0, order=6, mass=COMPOSITE_MASS, stiffness=COMPOSITE_STIFFNESS
    )
    base, hinge = _add_ghost_nodes(model)
    # Explicit zero offsets: the ghost beam's nodes are not co-located, the C++ topology's are.
    model.add_constraint(gebt.Fixed(base))
    model.add_constraint(
        gebt.RevoluteJoint(
            base, hinge, axis=(1.0, 0.0, 0.0), derive_offset=False, offset=(0.0, 0.0, 0.0)
        )
    )
    model.add_constraint(
        gebt.RigidJoint(
            hinge, model.root_node(beam), derive_offset=False, offset=(0.0, 0.0, 0.0)
        )
    )
    run_order = [base, hinge] + model.body_nodes(beam)
    return model, model.tip_node(beam), run_order


def bearing_chain_results() -> dict:
    """Run the two ABI-expressible modes (static / dynamic revolute); one record each."""
    results = {}
    for name, dynamic in (("static", False), ("dynamic", True)):
        model, tip, _run_order = _bearing_model(dynamic)
        with _finalized_system(model) as system:
            system.set_node_load(tip, [0.0, 0.0, 1e3, 0.0, 0.0, 0.0])
            result = system.step()
            states = _displacements(system)
            results[name] = dict(
                converged=bool(result.converged),
                iterations=int(result.iterations),
                load_factor=float(result.load_factor),
                tip_uz=float(states[tip][2]),
                n_nodes=int(system.num_nodes),
                n_rows=int(system.num_constraint_rows),
            )
    return results


def bearing_chain_case() -> CaseRun:
    """CaseRun for the ``bearing_chain`` ctest: the dynamic revolute arrangement.

    Rows follow the C++ construction order (base, hinge, beam nodes), not the ghost-beam order
    the ABI forces on the Python model.
    """
    model, tip, run_order = _bearing_model(True)
    with _finalized_system(model) as system:
        system.set_node_load(tip, [0.0, 0.0, 1e3, 0.0, 0.0, 0.0])
        system.step()
        states = _displacements(system)[run_order]
    return CaseRun(name="bearing_chain", steps=1, dt=1e-3, states=states)


# ---------------------------------------------------------------------------------------------
# hub_multi_blade (tests/hub_multi_blade.cpp): one fixed hub node, N blades radiating from it,
# each blade root rigidly jointed to the hub, identical tip force on every blade; static.
# ---------------------------------------------------------------------------------------------
HUB_BLADE_COUNTS = (1, 2, 3, 4)
HUB_EXPECTED_TIP_UZ = 8.420768e-03  # printed by ./build/gebt_hub_multi


def _hub_model(count: int) -> tuple[gebt.Model, list[int], list[int]]:
    """One fixed hub node plus ``count`` blades radiating from it, one rigid joint per blade.

    Returns ``(model, tip_node_ids, run_order)``.  The hub (and a pinned dummy node) comes from
    the zero-mass ghost beam, because ABI v1 has no node-only body; ``run_order`` lists the
    physical nodes in the C++ construction order (hub first, then each blade's nodes) so a state
    dump of tests/hub_multi_blade.cpp can be compared row for row.
    """
    model = _new_model(
        dynamic=False, dt=1.0, rho_inf=1.0, atol=1e-11, rtol=1e-9, max_iter=20
    )
    blades = []
    for blade in range(count):
        angle = 2.0 * np.pi * blade / count
        blades.append(
            _add_beam(
                model,
                length=10.0,
                order=6,
                mass=COMPOSITE_MASS,
                stiffness=COMPOSITE_STIFFNESS,
                direction=(np.cos(angle), np.sin(angle), 0.0),
            )
        )
    hub, dummy = _add_ghost_nodes(model)
    model.add_constraint(gebt.Fixed(hub))
    model.add_constraint(gebt.Fixed(dummy))
    for body in blades:
        model.add_constraint(gebt.RigidJoint(hub, model.root_node(body)))
    run_order = [hub]
    for body in blades:
        run_order.extend(model.body_nodes(body))
    return model, [model.tip_node(body) for body in blades], run_order


def hub_multi_blade_results(blade_counts=HUB_BLADE_COUNTS) -> dict:
    """Run N = 1..4 blades; one record per count (convergence, tip deflection, |lambda|)."""
    results = {}
    for count in blade_counts:
        model, tips, _run_order = _hub_model(count)
        with _finalized_system(model) as system:
            for tip in tips:
                system.set_node_load(tip, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
            result = system.step()
            states = _displacements(system)
            loads = system.constraint_loads()
            results[count] = dict(
                converged=bool(result.converged),
                iterations=int(result.iterations),
                load_factor=float(result.load_factor),
                tip_uz=float(states[tips[0]][2]),
                max_abs_lambda=float(np.max(np.abs(loads))) if loads.size else 0.0,
                n_nodes=int(system.num_nodes),
                n_rows=int(system.num_constraint_rows),
            )
    return results


def hub_multi_blade_case() -> CaseRun:
    """CaseRun for the ``hub_multi_blade`` ctest: the four-blade arrangement.

    Rows follow the C++ construction order (hub, then blade 0..3 nodes), not the ghost-beam
    order the ABI forces on the Python model.
    """
    model, tips, run_order = _hub_model(HUB_BLADE_COUNTS[-1])
    with _finalized_system(model) as system:
        for tip in tips:
            system.set_node_load(tip, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        system.step()
        states = _displacements(system)[run_order]
    return CaseRun(name="hub_multi_blade", steps=1, dt=0.0, states=states)


# ---------------------------------------------------------------------------------------------
# revolute_joint (tests/revolute_joint.cpp): hub node at the origin clamped, beam root hinged to
# it about x; a static solve is singular (the spin about x is undetermined), a dynamic one is
# well posed through inertia.
# ---------------------------------------------------------------------------------------------
REVOLUTE_LENGTH = 8.0  # 5 nodes at x = 0, 2, 4, 6, 8


def _revolute_model(dynamic: bool) -> tuple[gebt.Model, int, list[int]]:
    """Build the bare-hinge model.

    Returns ``(model, beam_tip_node, run_order)`` where ``run_order`` follows the C++
    construction order (hub, then the five beam nodes); the inert ghost dummy node is dropped.
    """
    model = _new_model(
        dynamic=dynamic,
        dt=1e-3 if dynamic else 1.0,
        rho_inf=1.0,
        atol=1e-11,
        rtol=1e-9,
        max_iter=20,
    )
    beam = _add_beam(
        model,
        length=REVOLUTE_LENGTH,
        order=4,
        mass=REVOLUTE_MASS,
        stiffness=REVOLUTE_STIFFNESS,
        quadrature_points=2,  # the C++ test uses a 2-point rule ({{-0.5,1},{0.5,1}})
    )
    hub, dummy = _add_ghost_nodes(model)
    model.add_constraint(gebt.Fixed(hub))
    model.add_constraint(gebt.Fixed(dummy))
    model.add_constraint(
        gebt.RevoluteJoint(hub, model.root_node(beam), axis=(1.0, 0.0, 0.0))
    )
    run_order = [hub] + model.body_nodes(beam)
    return model, model.tip_node(beam), run_order


def revolute_joint_results() -> dict:
    """Run the static and dynamic bare-hinge arrangements; one record each."""
    results = {}
    for name, dynamic in (("static", False), ("dynamic", True)):
        model, tip, _run_order = _revolute_model(dynamic)
        with _finalized_system(model) as system:
            system.set_node_load(tip, [0.0, 0.0, 1e3, 0.0, 0.0, 0.0])
            result = system.step()
            states = _displacements(system)
            results[name] = dict(
                converged=bool(result.converged),
                iterations=int(result.iterations),
                load_factor=float(result.load_factor),
                tip_uz=float(states[tip][2]),
                n_nodes=int(system.num_nodes),
                n_rows=int(system.num_constraint_rows),
            )
    return results


def revolute_joint_case() -> CaseRun:
    """CaseRun for the ``revolute_joint`` ctest: the dynamic (well-posed) arrangement.

    Rows follow the C++ construction order (hub, then beam nodes); the inert ghost dummy node is
    dropped.
    """
    model, tip, run_order = _revolute_model(True)
    with _finalized_system(model) as system:
        system.set_node_load(tip, [0.0, 0.0, 1e3, 0.0, 0.0, 0.0])
        system.step()
        states = _displacements(system)[run_order]
    return CaseRun(name="revolute_joint", steps=1, dt=1e-3, states=states)


# ---------------------------------------------------------------------------------------------
# The shared contract: ctest name -> zero-argument callable returning a CaseRun.
# ---------------------------------------------------------------------------------------------
CASES = {
    "xval_dynamic_composite": lambda: dynamic_composite_trajectory()[1],
    "xval_rotating_beam": lambda: rotating_beam_trajectory()[1],
    "xval_massless": lambda: massless_trajectory()[1],
    "two_beam_joint": two_beam_joint_case,
    "bearing_chain": bearing_chain_case,
    "hub_multi_blade": hub_multi_blade_case,
    "revolute_joint": revolute_joint_case,
}
