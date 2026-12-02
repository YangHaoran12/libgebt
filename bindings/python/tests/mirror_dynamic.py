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
* ABI v1.1 has standalone nodes: ``Model.add_node`` (``gebt_model_add_node``) creates a node that
  belongs to no beam element and stores its motion verbatim, exactly like ``Model::AddNode``.  So
  a massless joint node, a hub, or a point-mass body is the node itself, not a construction
  device: ``xval_massless`` and every mass/spring/rotation-control case below use it.
* The three joint cases that predate v1.1 (``bearing_chain``, ``hub_multi_blade``,
  ``revolute_joint``) still materialise their massless nodes with the zero-mass, zero-stiffness
  ghost beam (``_add_ghost_nodes``).  Their ``tests/state_dump.cpp`` counterparts are built the
  same way, so the two ends are structurally identical and the parity comparison stays exact; the
  ghost nodes contribute no force, internal energy or inertia and are dropped from the reported
  ``CaseRun`` rows.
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
Every ``xval_*`` case below reproduces the golden trajectory of its ctest counterpart step for
step, with the criterion recorded in the golden header (``# tol: rtol=... atol=...``):

* :func:`dynamic_composite_trajectory` -- ``dynamic_composite.tsv`` (same case and criterion as
  ``test_golden.py``);
* :func:`rotating_beam_trajectory` -- ``rotating_beam_step_convergence.tsv``;
* :func:`massless_trajectory` -- ``rotating_beam_massless.tsv``;
* :func:`rotation_control_trajectory` -- ``rotating_beam_rotation_control.tsv``;
* :func:`compound_rotation_trajectory` -- ``rotating_beam_compound_rotation.tsv``;
* :func:`mass_force_trajectory` -- ``mass_external_force.tsv`` (velocity rows: that golden records
  ``vx vy vz wx wy wz``, not displacement);
* :func:`precession_trajectory` -- ``precession.tsv``;
* :func:`spring_mass_trajectory` -- ``spring_mass.tsv`` (sampled every 10 of 1000 steps);
* :func:`revolute_joint_trajectory` -- ``rotating_beam_revolute_joint.tsv``;
* :func:`heavy_top_trajectory` -- ``heavy_top.tsv`` (v1.2 ``SphericalJoint`` + ``MassElement``
  under gravity, sampled every 100 of 10000 steps);
* :func:`heavy_top_regression_trajectory` -- ``heavy_top_regression.tsv`` (the fast variant of the
  same body, sampled every 10 of 400 steps);
* :func:`generator_torque_trajectory` -- ``rotating_beam_generator_torque.tsv`` (v1.2
  ``RevoluteJointTorque``; rows also carry the azimuth node velocity and the joint output);
* :func:`beam_damping_trajectory` -- ``beam_damping.tsv`` (v1.2 ``System.structural_matrices()``
  supplies the eigenproblem whose first mode is the initial velocity; rows are the tip value).
* :func:`iea15mw_trajectory` -- ``iea15mw.tsv`` (IEA-15-240-RWT blade; ABI v1.3 explicit geometry,
  sampled every 10 of 1000 steps).  The geometry is read verbatim from
  ``xval/data/iea15mw_beam.tsv`` by :func:`gebt.read_iea15mw_beam_tsv`, the same file
  ``tests/xval_iea15mw.cpp`` reads.

The two rotating-beam cases need ``root_velocity_sets_acceleration=False``: the C++ fixture sets
only the nodal velocities (``v = omega x r``), so every node starts with ``vd0 = 0``.  The default
(the v1.0 behaviour) also derives the centripetal ``vd0 = omega x (omega x r)`` from the root
velocity and shifts the trajectory by ~2.4e-7; ABI v1.1's velocity-only decomposition is what
makes the strict golden comparison possible again.

Why ``xval_iea15mw`` needed ABI v1.3 (explicit geometry)
--------------------------------------------------------
The golden blade is an 11-node spectral element built from 26 windIO user sections with the
2-point-per-segment Gauss-Legendre segmented rule (25 segments -> 50 refined sections and 50
quadrature points).  The geometry dump stores the FINAL discretisation kynema's builder produced:
the 11 nodes *including their element coordinate* ``s``, the 50 refined sections *already
twist-rotated*, the 50 quadrature points and ``mu``.  It does not store the 26 untwisted user
sections or the reference-twist distribution, and the node ``q0`` values carry no twist, so the
old fitted `add_beam(ref_axis=..., sections=..., twist=...)` could not rebuild that discrete model:
feeding the 50 refined sections back as USER sections gives 49 segments (98 refined/quadrature
points), and reconstructing the 26 user sections with zero twist is off by 1.8e-4 because the twist
rotation is missing.

ABI v1.3's explicit entry point takes exactly the dumped discretisation -- nodes (with ``s``),
final sections and quadrature points, all used verbatim -- so the mirror builds the identical model
and reproduces the C++ trajectory.  There is no ``SKIPPED`` entry left: every ctest case with a
Python mirror is also a parity candidate.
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
    "Golden",
    "GoldenMeasurement",
    "GOLDEN_DIR",
    "dynamic_composite_trajectory",
    "rotating_beam_trajectory",
    "massless_trajectory",
    "rotation_control_trajectory",
    "compound_rotation_trajectory",
    "mass_force_trajectory",
    "precession_trajectory",
    "spring_mass_trajectory",
    "revolute_joint_trajectory",
    "heavy_top_trajectory",
    "heavy_top_regression_trajectory",
    "generator_torque_trajectory",
    "beam_damping_trajectory",
    "beam_damping_eigenvector",
    "iea15mw_trajectory",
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
DATA_DIR = os.path.join(_REPO_ROOT, "xval", "data")
#: IEA-15MW blade geometry, dumped by ``xval/kynema/gen_iea15mw.cpp`` (see ``gebt.io``).
IEA15MW_GEOMETRY = os.path.join(DATA_DIR, "iea15mw_beam.tsv")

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

#: Mass/stiffness of the ghost beam that materialises standalone nodes for the three joint cases
#: that predate ABI v1.1 (``bearing_chain``, ``hub_multi_blade``, ``revolute_joint``).
_GHOST_MASS = np.zeros((6, 6))
_GHOST_STIFFNESS = np.zeros((6, 6))

_ZERO6 = np.zeros(6)

# Rotating-beam fixture constants (tests/rotating_beam_fixture.hpp:24-26).
HUB_SIZE = 2.0
TIME_STEP = 0.01
OMEGA = 0.1

# ---------------------------------------------------------------------------------------------
# Mass-element / spring constants (the point-mass cases, material frame like a section matrix).
# ---------------------------------------------------------------------------------------------
# tests/xval_mass_force.cpp:27-33 and tests/xval_spring_mass.cpp:36-40: m = 1, J = diag(1, 1, 1).
POINT_MASS_IDENTITY = np.eye(6)
# tests/xval_precession.cpp:33-37: m = 1, J = diag(1, 1, 0.5).
PRECESSION_MASS = np.diag([1.0, 1.0, 1.0, 1.0, 1.0, 0.5])
# tests/xval_spring_mass.cpp:29-33: fixed node, mass node at (2, 0, 0), k = 10, l0 = 0.
SPRING_STIFFNESS = 10.0
SPRING_UNDEFORMED_LENGTH = 0.0
SPRING_MASS_X = 2.0
#: One full oscillation period of the m = 1 / k = 10 oscillator, covered in 1000 steps.
SPRING_PERIOD = 2.0 * np.pi * np.sqrt(1.0 / SPRING_STIFFNESS)
SPRING_STEPS = 1000
SPRING_DT = SPRING_PERIOD / SPRING_STEPS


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
    root_velocity_sets_acceleration: bool = True,
) -> int:
    """Add one straight uniform beam; returns its body index.

    The C++ tests hand ``BeamElement`` an explicit quadrature list; a uniform two-section beam
    with ``section_refinement = quadrature_points - 1`` and the whole-beam style produces the
    same sections and the same Gauss-Legendre points at them.

    ``root_velocity_sets_acceleration=False`` selects ABI v1.1's velocity-only initial state: the
    nodal velocities still come from the rigid-body field, but the centripetal ``omega x (omega x
    r)`` term is dropped from the initial acceleration, so a velocity with no root acceleration
    starts every node at ``vd0 = 0`` (what the C++ fixtures that set only ``v0`` have).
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
        root_velocity_sets_acceleration=root_velocity_sets_acceleration,
    )


def _add_rotating_beam(
    model: gebt.Model,
    *,
    root_velocity=None,
    root_velocity_sets_acceleration: bool = True,
) -> int:
    """The shared rotating-beam fixture (tests/rotating_beam_fixture.hpp:AddRotatingBeam).

    6 GLL nodes along x over [0, 10], translated so the root sits at (2, 0, 0); 7-point
    Gauss-Legendre whole-beam rule; two identical composite sections.
    """
    return _add_beam(
        model,
        length=10.0,
        order=5,
        mass=ROTATING_MASS,
        stiffness=ROTATING_STIFFNESS,
        quadrature_points=7,
        start=(HUB_SIZE, 0.0, 0.0),
        root="free",
        root_velocity=root_velocity,
        root_velocity_sets_acceleration=root_velocity_sets_acceleration,
    )


def _add_ghost_nodes(model: gebt.Model) -> tuple[int, int]:
    """Materialise two standalone nodes as a zero-mass, zero-stiffness beam.

    This is the pre-v1.1 device, kept for the three joint cases whose ``tests/state_dump.cpp``
    counterparts are built the same way (``bearing_chain``, ``hub_multi_blade``,
    ``revolute_joint``): identical construction on both ends keeps the parity comparison exact.
    A zero-mass, zero-stiffness beam spanning ``(0, 0, 0) -> (1, 0, 0)`` contributes no force,
    energy or inertia; callers keep both nodes fixed (or jointed with explicit zero offsets), so
    only the node ids matter.  Returns ``(first_node, second_node)``.

    New code should use the v1.1 :meth:`gebt.Model.add_node` instead (see ``massless_trajectory``
    and the mass/spring cases).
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
    """One ``xval/golden/*.tsv`` file: metadata header + one row per recorded step.

    ``vectors`` holds the ``# vector <name>: v1 v2 ...`` metadata lines (e.g. the initial velocity
    and the eigensolution ``beam_damping.tsv`` carries); everything else is scalar header metadata.
    """

    case: str
    columns: list
    steps: list
    values: list
    rtol: float = 1e-6
    atol: float = 1e-8
    step_gap: int = 1
    path: str = ""
    vectors: dict = field(default_factory=dict)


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
                elif key.startswith("vector "):
                    golden.vectors[key[len("vector "):].strip()] = [
                        float(token) for token in value.split()
                    ]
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


#: ctest cases that still cannot be expressed through the public Python API, with the concrete
#: reason.  ABI v1.3's explicit-geometry entry point closed the last one (``xval_iea15mw``): the
#: mirror can now hand the library the final node/section/quadrature discretisation instead of the
#: sparse reference axis the fitted path takes.  The dict is kept (empty) because the parity harness
#: subtracts it from ``CASES``; a future gap gets one entry here with its recorded reason.
SKIPPED = {}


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
    ``root_velocity_sets_acceleration=False`` reproduces the fixture's initial state (nodal
    velocities only, ``vd0 = 0``) -- the golden's first step depends on it.
    """
    golden = load_golden("rotating_beam_step_convergence")
    steps = len(golden.steps)
    model = _new_model(
        dynamic=True, dt=TIME_STEP, rho_inf=0.9, max_iter=5, atol=1e-5, rtol=1e-3
    )
    body = _add_rotating_beam(
        model,
        root_velocity=[0.0, 0.0, 0.0, 0.0, 0.0, OMEGA],  # v = omega x r about the origin
        root_velocity_sets_acceleration=False,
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

    Node order matches the golden's column layout: the six beam nodes, then the hub.  The hub is
    a v1.1 standalone node (``Model.add_node``): it carries no beam, so only its ``RigidJoint``
    to the beam root and its ``Prescribed`` rotation act on it.
    """
    golden = load_golden("rotating_beam_massless")
    steps = len(golden.steps)
    model = _new_model(
        dynamic=True, dt=TIME_STEP, rho_inf=0.9, max_iter=5, atol=1e-5, rtol=1e-3
    )
    beam = _add_rotating_beam(
        model,
        root_velocity=[0.0, 0.0, 0.0, 0.0, 0.0, OMEGA],
        root_velocity_sets_acceleration=False,
    )
    hub = model.add_node()
    # tests/xval_massless.cpp:40-41: a rigid joint from the hub to the beam root (reference
    # offset = (2,0,0), derived from the node positions exactly as the C++ overload does), then
    # the hub's prescribed rotation.
    model.add_constraint(gebt.RigidJoint(hub, model.root_node(beam)))
    prescribed = model.add_constraint(
        gebt.Prescribed(hub, u=(0.0, 0.0, 0.0), q=(1.0, 0.0, 0.0, 0.0))
    )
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
# xval_rotation_control (tests/xval_rotation_control.cpp): hub fixed at the origin, a
# RotationControl pins the pitch about x to t*pi/2, 10 dynamic steps of dt = 0.01 s,
# rho_inf = 0.9, max 5 iterations.  Golden has 7 node blocks (6 beam nodes, then the hub).
# ---------------------------------------------------------------------------------------------
ROTATION_CONTROL_STEPS = 10
COMPOUND_ROTATION_STEPS = 100


def _pitch_command(step_index: int) -> float:
    """The commanded pitch at 1-based ``step_index`` (tests/xval_rotation_control.cpp:65)."""
    return TIME_STEP * step_index * np.pi / 2.0


def rotation_control_trajectory() -> tuple[list, CaseRun]:
    """Run the ``xval_rotation_control`` case; return ``(per-step (7,7) states, CaseRun)``.

    The hub is a standalone node clamped by ``Fixed``; the ``RotationControl`` from the hub to the
    beam root is driven every step with ``System.set_constraint_control``.
    """
    golden = load_golden("rotating_beam_rotation_control")
    steps = len(golden.steps)
    assert steps == ROTATION_CONTROL_STEPS
    model = _new_model(dynamic=True, dt=TIME_STEP, rho_inf=0.9, max_iter=5)
    beam = _add_rotating_beam(model)
    hub = model.add_node()
    control = model.add_constraint(
        gebt.RotationControl(hub, model.root_node(beam), axis=(1.0, 0.0, 0.0))
    )
    model.add_constraint(gebt.Fixed(hub))
    node_order = model.body_nodes(beam) + [hub]
    states = []
    with _finalized_system(model) as system:
        for step_index in range(1, steps + 1):
            system.set_constraint_control(control, _pitch_command(step_index))
            system.step(strict=True)
            states.append(_displacements(system)[node_order])
    return states, CaseRun(
        name="xval_rotation_control", steps=steps, dt=TIME_STEP, states=states[-1]
    )


# ---------------------------------------------------------------------------------------------
# xval_compound_rotation (tests/xval_compound_rotation.cpp): hub prescribed to rotate about z
# (azimuth = 0.5*t*pi/2) while a RotationControl prescribes the pitch about x, so the commanded
# rotation and the base rotation do not commute.  100 dynamic steps, dt = 0.01 s, rho_inf = 0.9.
# ---------------------------------------------------------------------------------------------
def compound_rotation_trajectory() -> tuple[list, CaseRun]:
    """Run the ``xval_compound_rotation`` case; return ``(per-step (7,7) states, CaseRun)``."""
    golden = load_golden("rotating_beam_compound_rotation")
    steps = len(golden.steps)
    assert steps == COMPOUND_ROTATION_STEPS
    model = _new_model(dynamic=True, dt=TIME_STEP, rho_inf=0.9, max_iter=5)
    beam = _add_rotating_beam(model)
    hub = model.add_node()
    control = model.add_constraint(
        gebt.RotationControl(hub, model.root_node(beam), axis=(1.0, 0.0, 0.0))
    )
    prescribed = model.add_constraint(
        gebt.Prescribed(hub, u=(0.0, 0.0, 0.0), q=(1.0, 0.0, 0.0, 0.0))
    )
    node_order = model.body_nodes(beam) + [hub]
    states = []
    with _finalized_system(model) as system:
        for step_index in range(1, steps + 1):
            pitch = _pitch_command(step_index)
            azimuth = 0.5 * pitch
            system.set_constraint_control(control, pitch)
            quaternion = np.array(
                [np.cos(0.5 * azimuth), 0.0, 0.0, np.sin(0.5 * azimuth)], dtype=np.float64
            )
            system.set_prescribed(prescribed, u=(0.0, 0.0, 0.0), q=quaternion)
            system.step(strict=True)
            states.append(_displacements(system)[node_order])
    return states, CaseRun(
        name="xval_compound_rotation", steps=steps, dt=TIME_STEP, states=states[-1]
    )


# ---------------------------------------------------------------------------------------------
# xval_mass_force (tests/xval_mass_force.cpp): one free point mass (m = 1, J = I), no gravity and
# no constraints, constant nodal force fx = 5 and torque wy = 3, dt = 0.001 s, rho_inf = 0,
# 1000 steps.  The golden records the node's VELOCITY (vx vy vz wx wy wz), so the per-step rows
# are velocities; the CaseRun keeps the final displacement state like every other case.
# ---------------------------------------------------------------------------------------------
MASS_FORCE_STEPS = 1000
MASS_FORCE_DT = 1e-3
MASS_FORCE_LOAD = (5.0, 0.0, 0.0, 0.0, 3.0, 0.0)


def mass_force_trajectory() -> tuple[list, CaseRun]:
    """Run the ``xval_mass_force`` case; return ``(per-step (6,) velocities, CaseRun)``."""
    golden = load_golden("mass_external_force")
    steps = len(golden.steps)
    assert steps == MASS_FORCE_STEPS
    model = _new_model(dynamic=True, dt=MASS_FORCE_DT, rho_inf=0.0, max_iter=5)
    node = model.add_node()
    model.add_mass_element(node, POINT_MASS_IDENTITY)
    rows = []
    final = None
    with _finalized_system(model) as system:
        system.set_node_load(node, MASS_FORCE_LOAD)
        for _ in range(steps):
            system.step(strict=True)
            states = system.node_states()
            rows.append(np.ascontiguousarray(states["velocity"][node], dtype=np.float64).copy())
            final = _displacements(system)
    return rows, CaseRun(
        name="xval_mass_force", steps=steps, dt=MASS_FORCE_DT, states=final
    )


# ---------------------------------------------------------------------------------------------
# xval_precession (tests/xval_precession.cpp): one free rigid body (m = 1, J = diag(1,1,0.5)),
# initial angular velocity (0.5, 0.5, 1.0), no gravity and no constraints, dt = 0.01 s,
# rho_inf = 1 (no numerical damping), 500 steps.
# ---------------------------------------------------------------------------------------------
PRECESSION_STEPS = 500
PRECESSION_DT = 0.01
PRECESSION_V0 = (0.0, 0.0, 0.0, 0.5, 0.5, 1.0)


def precession_trajectory() -> tuple[list, CaseRun]:
    """Run the ``xval_precession`` case; return ``(per-step (7,) states, CaseRun)``."""
    golden = load_golden("precession")
    steps = len(golden.steps)
    assert steps == PRECESSION_STEPS
    model = _new_model(dynamic=True, dt=PRECESSION_DT, rho_inf=1.0, max_iter=6)
    node = model.add_node(v0=PRECESSION_V0)
    model.add_mass_element(node, PRECESSION_MASS)
    rows = []
    final = None
    with _finalized_system(model) as system:
        for _ in range(steps):
            system.step(strict=True)
            final = _displacements(system)
            rows.append(final[node].copy())
    return rows, CaseRun(name="xval_precession", steps=steps, dt=PRECESSION_DT, states=final)


# ---------------------------------------------------------------------------------------------
# xval_spring_mass (tests/xval_spring_mass.cpp): one fixed node at the origin, one point mass
# (m = 1, J = I) at (2,0,0) joined by a linear spring (k = 10, l0 = 0).  One full oscillation
# period in 1000 steps of dt = period/1000 with rho_inf = 0; the golden samples every 10 steps.
# ---------------------------------------------------------------------------------------------
def spring_mass_trajectory() -> tuple[list, CaseRun]:
    """Run the ``xval_spring_mass`` case; return ``(per-step (2,7) states, CaseRun)``.

    The reported rows are only the golden's sampled steps (every 10th); the run covers all 1000
    steps, and the CaseRun carries the final state of the two nodes.
    """
    golden = load_golden("spring_mass")
    # The golden's step numbers start at 10 with a declared step_gap of 10 (samples every 10
    # steps); it covers one full period, so its last step IS the number of steps to run.
    steps = int(golden.steps[-1])
    assert steps == SPRING_STEPS
    assert golden.steps == list(range(10, SPRING_STEPS + 1, 10))
    samples = set(golden.steps)
    model = _new_model(dynamic=True, dt=SPRING_DT, rho_inf=0.0, max_iter=6)
    fixed = model.add_node()
    body = model.add_node(x0=(SPRING_MASS_X, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0))
    model.add_mass_element(body, POINT_MASS_IDENTITY)
    model.add_constraint(gebt.Fixed(fixed))
    model.add_spring_element(fixed, body, SPRING_STIFFNESS, SPRING_UNDEFORMED_LENGTH)
    rows = []
    final = None
    with _finalized_system(model) as system:
        for step_index in range(1, steps + 1):
            system.step(strict=True)
            if step_index not in samples:
                continue
            final = _displacements(system)
            rows.append(final[[fixed, body]].reshape(-1).copy())
    assert final is not None
    return rows, CaseRun(name="xval_spring_mass", steps=steps, dt=SPRING_DT, states=final)


# ---------------------------------------------------------------------------------------------
# xval_revolute_joint (tests/xval_revolute_joint.cpp): ground node fixed at (0, 0, -1); a
# revolute joint with a ZERO axis from the ground to the hub at the origin (the library falls
# back to the normalized initial offset, +z); the hub is rigidly jointed to the rotating beam
# root; initial spin 0.1 rad/s about z; 5 steps of dt = 0.01 s, rho_inf = 0.9.
# ---------------------------------------------------------------------------------------------
REVOLUTE_XVAL_STEPS = 5


def revolute_joint_trajectory() -> tuple[list, CaseRun]:
    """Run the ``xval_revolute_joint`` case; return ``(per-step (8,7) states, CaseRun)``.

    Node order matches the golden: the six beam nodes, then the hub, then the ground node.
    """
    golden = load_golden("rotating_beam_revolute_joint")
    steps = len(golden.steps)
    assert steps == REVOLUTE_XVAL_STEPS
    model = _new_model(dynamic=True, dt=TIME_STEP, rho_inf=0.9, max_iter=5)
    beam = _add_rotating_beam(
        model,
        root_velocity=[0.0, 0.0, 0.0, 0.0, 0.0, OMEGA],
        root_velocity_sets_acceleration=False,
    )
    hub = model.add_node()
    ground = model.add_node(x0=(0.0, 0.0, -1.0, 1.0, 0.0, 0.0, 0.0))
    model.add_constraint(gebt.Fixed(ground))
    # Zero axis on purpose: the normalised-offset fallback (+z) is what the golden pins down.
    model.add_constraint(gebt.RevoluteJoint(ground, hub, axis=(0.0, 0.0, 0.0)))
    model.add_constraint(gebt.RigidJoint(hub, model.root_node(beam)))
    node_order = model.body_nodes(beam) + [hub, ground]
    states = []
    with _finalized_system(model) as system:
        for _ in range(steps):
            system.step(strict=True)
            states.append(_displacements(system)[node_order])
    return states, CaseRun(
        name="xval_revolute_joint", steps=steps, dt=TIME_STEP, states=states[-1]
    )


# ---------------------------------------------------------------------------------------------
# xval_heavy_top / xval_heavy_top_regression (tests/xval_heavy_top.cpp,
# tests/xval_heavy_top_regression.cpp, tests/heavy_top_case.hpp): the classic heavy top -- a rigid
# body (m = 15, J = diag(0.234375, 0.46875, 0.234375)) at (0, 1, 0) spinning under gravity, held by
# a 3-row spherical joint to a fixed ground node.  The two variants differ only in the initial
# acceleration and the step parameters.  Golden columns are the body node's [u, r].
# ---------------------------------------------------------------------------------------------
#: tests/heavy_top_case.hpp:27-31: the point mass/rigid body, material frame == global frame.
HEAVY_TOP_MASS = np.diag([15.0, 15.0, 15.0, 0.234375, 0.46875, 0.234375])
HEAVY_TOP_BODY_X0 = (0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0)
#: v0 = omega x x for omega = (0, 150, -4.61538) and x = (0, 1, 0).
HEAVY_TOP_BODY_V0 = (4.61538, 0.0, 0.0, 0.0, 150.0, -4.61538)
HEAVY_TOP_GRAVITY = (0.0, 0.0, -9.81)
#: tests/xval_heavy_top.cpp:39-40 and tests/xval_heavy_top_regression.cpp:22-23.
HEAVY_TOP_VD0 = (0.0, 0.0, -0.654, -692.307, 0.0, 0.0)
HEAVY_TOP_REGRESSION_VD0 = (
    0.0,
    -21.3017325444,
    -30.9608307692,
    661.3461692307691919,
    0.0,
    0.0,
)


def _heavy_top_trajectory(name, golden_name, vd0, *, dt, rho_inf, atol, rtol, max_iter):
    """Run one heavy-top variant; return ``(per-sample body rows, CaseRun)``.

    The body is a pure v1.2 standalone node + ``add_mass_element``; the spherical joint is
    ``gebt.SphericalJoint`` (3 rows), whose reference offset the C side always derives from the
    geometry, exactly like the low-level ``AddRigidJoint6DOFsTo3DOFs``.  The ground node keeps the
    C++ model's 6-dof ``Fixed`` (the spherical joint only reads positions, so a position-only
    ground and a 6-dof fixed ground are the same model).
    """
    golden = load_golden(golden_name)
    steps = int(golden.steps[-1])
    samples = set(golden.steps)
    model = _new_model(
        dynamic=True,
        dt=dt,
        rho_inf=rho_inf,
        atol=atol,
        rtol=rtol,
        max_iter=max_iter,
        gravity=HEAVY_TOP_GRAVITY,
    )
    body = model.add_node(x0=HEAVY_TOP_BODY_X0, v0=HEAVY_TOP_BODY_V0, vd0=vd0)
    model.add_mass_element(body, HEAVY_TOP_MASS)
    ground = model.add_node()
    model.add_constraint(gebt.SphericalJoint(body, ground))
    model.add_constraint(gebt.Fixed(ground))
    rows = []
    final = None
    with _finalized_system(model) as system:
        for step_index in range(1, steps + 1):
            system.step(strict=True)
            if step_index not in samples:
                continue
            final = _displacements(system)
            rows.append(final[body].copy())
    assert final is not None
    return rows, CaseRun(name=name, steps=steps, dt=dt, states=final)


def heavy_top_trajectory():
    """Run ``xval_heavy_top`` (dt = 2e-4, 10000 steps, golden sampled every 100)."""
    return _heavy_top_trajectory(
        "xval_heavy_top",
        "heavy_top",
        HEAVY_TOP_VD0,
        dt=2e-4,
        rho_inf=0.9,
        atol=1e-7,
        rtol=1e-6,
        max_iter=15,
    )


def heavy_top_regression_trajectory():
    """Run ``xval_heavy_top_regression`` (dt = 2e-3, 400 steps, golden sampled every 10)."""
    return _heavy_top_trajectory(
        "xval_heavy_top_regression",
        "heavy_top_regression",
        HEAVY_TOP_REGRESSION_VD0,
        dt=2e-3,
        rho_inf=0.9,
        atol=1e-5,
        rtol=1e-3,
        max_iter=10,
    )


# ---------------------------------------------------------------------------------------------
# xval_generator_torque (tests/xval_generator_torque.cpp): the rotating-beam fixture driven
# through a massless rotor train -- fixed shaft base -> RevoluteJointTorque (axis z, 100 N m) ->
# azimuth node -> RigidJoint -> hub at (0, 0, 1) -> RigidJoint -> beam root.  rho_inf = 0 (maximum
# numerical damping), 10 steps of dt = 0.01 s, no initial spin: the torque drives the train.
#
# Golden columns: the 9 nodes' [u, r] (6 beam nodes, then shaft, azimuth, hub) + the azimuth node
# velocity (6) + the revolute joint output (3) = 72.  The joint output is what the core writes in
# solver::CalculateConstraintOutput and is not on the C ABI, so it is reconstructed here from the
# CONVERGED node state with the same formula (src/solver/constraints.cpp:220-236).
# ---------------------------------------------------------------------------------------------
GENERATOR_TORQUE = 100.0
GENERATOR_TORQUE_STEPS = 10
_GENERATOR_AXIS = np.array([0.0, 0.0, 1.0], dtype=np.float64)


def _rotation_vector(q) -> np.ndarray:
    """``math::QuaternionToRotationVector`` (src/math/quaternion.cpp:96-110)."""
    scalar = float(q[0])
    theta = 2.0 * np.arccos(scalar)
    sin_half_theta = np.sqrt(max(0.0, 1.0 - scalar * scalar))
    if sin_half_theta > 1e-12:
        return theta * np.asarray(q[1:], dtype=np.float64) / sin_half_theta
    return np.zeros(3)


def _rotate_by_quaternion(q, v) -> np.ndarray:
    """``math::RotateVectorByQuaternion`` (src/math/quaternion.cpp:28-37), q = (w, x, y, z)."""
    w, x, y, z = (float(q[0]), float(q[1]), float(q[2]), float(q[3]))
    rotation = np.array(
        [
            [w * w + x * x - y * y - z * z, 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
            [2.0 * (x * y + w * z), w * w - x * x + y * y - z * z, 2.0 * (y * z - w * x)],
            [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), w * w - x * x - y * y + z * z],
        ]
    )
    return rotation @ np.asarray(v, dtype=np.float64)


def _revolute_joint_output(states, node: int, axis) -> np.ndarray:
    """``solver::CalculateConstraintOutput`` for a revolute joint whose target is ``node``.

    Projects the node's rotation vector, angular velocity and angular acceleration onto the joint
    axis carried by the current configuration ([rotation about the axis, omega, alpha]).
    """
    rotation = np.asarray(states["displacement"][node][3:7], dtype=np.float64)
    rotated_axis = _rotate_by_quaternion(rotation, axis)
    return np.array(
        [
            float(np.dot(rotated_axis, _rotation_vector(rotation))),
            float(np.dot(rotated_axis, np.asarray(states["velocity"][node][3:6], np.float64))),
            float(np.dot(rotated_axis, np.asarray(states["acceleration"][node][3:6], np.float64))),
        ]
    )


def generator_torque_trajectory():
    """Run ``xval_generator_torque``; return ``(per-step (72,) rows, CaseRun)``.

    ``CaseRun.states`` holds the final displacement of the 9 nodes in the golden's column order
    (the six beam nodes, then shaft, azimuth, hub); the per-step rows additionally carry the
    azimuth velocity and the revolute joint output.
    """
    golden = load_golden("rotating_beam_generator_torque")
    steps = len(golden.steps)
    assert steps == GENERATOR_TORQUE_STEPS
    model = _new_model(dynamic=True, dt=TIME_STEP, rho_inf=0.0, max_iter=5)
    beam = _add_rotating_beam(model)
    # Standalone nodes are numbered before the beam nodes, whatever the add order; the root id is
    # read after the last add_node call, when the numbering is final (Model's documented rule).
    shaft = model.add_node()
    azimuth = model.add_node()
    hub = model.add_node(x0=(0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0))
    root = model.root_node(beam)
    model.add_constraint(gebt.Fixed(shaft))
    model.add_constraint(
        gebt.RevoluteJointTorque(
            shaft, azimuth, axis=tuple(_GENERATOR_AXIS), torque=GENERATOR_TORQUE
        )
    )
    model.add_constraint(gebt.RigidJoint(azimuth, hub))
    model.add_constraint(gebt.RigidJoint(hub, root))
    node_order = model.body_nodes(beam) + [shaft, azimuth, hub]
    rows = []
    final = None
    with _finalized_system(model) as system:
        for _ in range(steps):
            system.step(strict=True)
            states = system.node_states()
            displacement = np.ascontiguousarray(states["displacement"], dtype=np.float64)
            row = np.concatenate(
                [
                    np.concatenate([displacement[node] for node in node_order]),
                    np.asarray(states["velocity"][azimuth], dtype=np.float64),
                    _revolute_joint_output(states, azimuth, _GENERATOR_AXIS),
                ]
            )
            rows.append(row)
            final = displacement[node_order]
    return rows, CaseRun(
        name="xval_generator_torque", steps=steps, dt=TIME_STEP, states=final
    )


# ---------------------------------------------------------------------------------------------
# xval_beam_damping (tests/xval_beam_damping.cpp): clamped 5-node composite beam with a DIAGONAL
# stiffness and stiffness-proportional damping mu = {1e-4, 4e-4, 2e-4, 3e-4, 2e-4, 4e-4}.  The
# initial velocity is the first eigenvector of K v = lambda M v at the undeformed state (the v1.2
# structural matrix export), scaled so the dominant tip component equals 1e-3 * omega; the run
# covers 1.5 periods at 256 steps per (damped) period with rho_inf = 1 (no numerical damping).
# ---------------------------------------------------------------------------------------------
BEAM_DAMPING_NODES = 5
BEAM_DAMPING_STEPS_PER_CYCLE = 256
BEAM_DAMPING_MASS = np.diag(
    [8.538e-2, 8.538e-2, 8.538e-2, 1.4433e-2, 0.40972e-2, 1.0336e-2]
)
#: tests/xval_beam_damping.cpp:31-45: diagonal on purpose, so mu is exercised per direction.
BEAM_DAMPING_STIFFNESS = np.diag(
    [1368.17e3, 88.56e3, 38.78e3, 16.9600e3, 59.1200e3, 141.470e3]
)
BEAM_DAMPING_MU = (1e-4, 4e-4, 2e-4, 3e-4, 2e-4, 4e-4)


def _beam_damping_model(dt: float) -> gebt.Model:
    """The beam-damping beam (tests/xval_beam_damping.cpp:59-78)."""
    model = _new_model(dynamic=True, dt=dt, rho_inf=1.0, max_iter=5)
    model.add_beam(
        element_order=BEAM_DAMPING_NODES - 1,
        quadrature="gauss-legendre",
        style="whole-beam",
        section_refinement=6,  # 7-point Gauss-Legendre over the whole beam
        ref_axis=[(0.0, (0.0, 0.0, 0.0)), (1.0, (10.0, 0.0, 0.0))],
        sections=[(0.0, BEAM_DAMPING_MASS, BEAM_DAMPING_STIFFNESS),
                  (1.0, BEAM_DAMPING_MASS, BEAM_DAMPING_STIFFNESS)],
        damping=BEAM_DAMPING_MU,
        root="fixed",
    )
    return model


def _generalized_eigenvector(stiffness, mass) -> tuple:
    """Smallest eigenvalue and eigenvector of ``K v = lambda M v`` with ``K``/``M`` symmetric.

    ``numpy.linalg.eigh`` only solves the standard symmetric problem, so ``M = L L^T`` (Cholesky)
    is used to form the equivalent standard problem ``A y = lambda y`` with
    ``A = L^-1 K L^-T``, and the eigenvector maps back as ``v = L^-T y``.  The returned vector is
    normalized like the C++ side: unit M-norm (an eigenvector of the generalized problem).
    """
    cholesky = np.linalg.cholesky(mass)
    standard = np.linalg.solve(cholesky, np.linalg.solve(cholesky, stiffness).T)
    values, vectors = np.linalg.eigh(standard)
    return float(values[0]), np.linalg.solve(cholesky.T, vectors[:, 0])


def beam_damping_eigenvector() -> dict:
    """Recompute the golden's eigensolution from ``System.structural_matrices()``.

    Returns ``omega``, ``zeta``, the scaled mode shape, the derived time step and the worst
    difference from the golden's ``# vector initial_velocity``.  The reduced operator drops the
    clamped root's six dofs (rows/columns 0..5 of the exported n = 30 operator); the C++ test does
    the same on its ``ExtractSystemMatrices`` blocks.
    """
    golden = load_golden("beam_damping")
    reference_velocity = np.asarray(golden.vectors["initial_velocity"], dtype=np.float64)
    model = _beam_damping_model(1e-4)  # any dt: the structural matrices are state, not dt, based
    with _finalized_system(model) as system:
        mass, stiffness, _damping = system.structural_matrices()
        assert mass.shape == (system.num_system_dofs, system.num_system_dofs)
        assert system.num_system_dofs == 6 * system.num_nodes == 30
    reduced_mass = mass[6:, 6:]
    reduced_stiffness = stiffness[6:, 6:]
    eigenvalue, mode = _generalized_eigenvector(reduced_stiffness, reduced_mass)
    omega = np.sqrt(eigenvalue)
    # Dominant tip direction among translation + torsion, exactly as the C++ test selects it.
    direction = int(np.argmax(np.abs(mode[-6:][:4])))
    zeta = BEAM_DAMPING_MU[direction] * omega / 2.0
    mode = mode * (1.0e-3 * omega / mode[-6:][direction])
    sign = 1.0 if float(np.dot(mode, reference_velocity)) >= 0.0 else -1.0
    velocity_error = float(np.max(np.abs(sign * mode - reference_velocity)))
    dt = 2.0 * np.pi / (
        omega * np.sqrt(1.0 - zeta * zeta) * BEAM_DAMPING_STEPS_PER_CYCLE
    )
    return dict(
        omega=omega,
        zeta=zeta,
        direction=direction,
        mode=mode,
        dt=dt,
        velocity_error=velocity_error,
        reference_velocity=reference_velocity,
        reference_eigen=np.asarray(golden.vectors["eigen"], dtype=np.float64),
        reference_step_size=float(golden.vectors["step_size"][0]),
    )


def beam_damping_trajectory():
    """Run ``xval_beam_damping``; return ``(per-step (1,) tip rows, CaseRun)``.

    The initial velocity is the *computed* eigenvector (not the golden's), so this both pins the
    v1.2 matrix export / per-node velocity setter and the damping path; the golden's own
    ``# vector initial_velocity`` is only used to fix the arbitrary sign of an eigenvector.
    """
    analysis = beam_damping_eigenvector()
    golden = load_golden("beam_damping")
    steps = int(golden.steps[-1])
    samples = set(golden.steps)
    assert samples == set(range(1, steps + 1))  # the golden samples every step
    mode = analysis["mode"]
    direction = analysis["direction"]
    dt = analysis["dt"]
    model = _beam_damping_model(dt)
    rows = []
    final = None
    with _finalized_system(model) as system:
        for node in range(1, BEAM_DAMPING_NODES):  # node 0 is the clamped root
            system.set_node_velocity(node, mode[(node - 1) * 6:(node - 1) * 6 + 6])
        for step_index in range(1, steps + 1):
            system.step(strict=True)
            final = _displacements(system)
            tip_value = float(final[-1][direction + (1 if direction >= 3 else 0)])
            rows.append(np.array([tip_value]))
    assert final is not None
    return rows, CaseRun(name="xval_beam_damping", steps=steps, dt=dt, states=final)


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
# C++ mode swaps the revolute for a RotationControl, but its only assertion is a KKT-rank check
# that needs a system-matrix export ABI v1.1 does not expose, so the mirror keeps the two modes
# whose assertions it can reproduce (convergence plus the printed tip deflections).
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
    the zero-mass ghost beam, matching ``tests/state_dump.cpp`` (the helper's docstring explains
    why the pre-v1.1 device is kept); ``run_order`` lists the physical nodes in the C++
    construction order (hub first, then each blade's nodes) so a state dump of
    tests/hub_multi_blade.cpp can be compared row for row.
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
# xval_iea15mw (tests/xval_iea15mw.cpp): VerificationTest.Dynamic_Iea15MwBladeBending.
#
# 11-node IEA-15-240-RWT blade, clamped (prescribed, identity) root, Fz = -200 kN on the tip node,
# dt = 1 ms, rho_inf = 0.4, atol = 1e-10, rtol = 1e-8, 20 Newton iterations, 1000 steps, sampled
# every 10 steps.  ABI v1.3 explicit geometry: the FINAL discretisation kynema's own BeamBuilder
# produced is read verbatim from xval/data/iea15mw_beam.tsv (the same file the C++ xval test reads)
# and handed to `add_beam(nodes=..., sections=..., quadrature=..., damping=mu)`.
# ---------------------------------------------------------------------------------------------
IEA15MW_STEPS = 1000
IEA15MW_SAMPLE = 10
IEA15MW_DT = 1e-3
IEA15MW_TIP_FORCE = -200.0e3

_IEA15MW_PARAMS = dict(
    dynamic=True,
    dt=IEA15MW_DT,
    rho_inf=0.4,
    atol=1e-10,
    rtol=1e-8,
    max_iter=20,
)


def iea15mw_trajectory() -> tuple[list, CaseRun]:
    """Run the ``xval_iea15mw`` case; return ``(per-sample rows, CaseRun)``.

    ``rows`` holds the full ``(11 * 7,)`` displacement/rotation state at every 10th step (100
    rows), matching the golden's 77 columns; the returned :class:`CaseRun` carries the final
    accepted state of all 11 nodes after 1000 steps.
    """
    golden = load_golden("iea15mw")
    assert len(golden.steps) == IEA15MW_STEPS // IEA15MW_SAMPLE
    assert len(golden.columns) == 11 * 7
    geometry = gebt.read_iea15mw_beam_tsv(IEA15MW_GEOMETRY)
    model = _new_model(**_IEA15MW_PARAMS)
    body = model.add_beam(
        nodes=geometry["nodes"],
        sections=geometry["sections"],
        quadrature=geometry["quadrature"],
        damping=geometry["mu"],
        root="prescribed",  # identity enforced displacement == the C++ AddPrescribedBC(identity)
    )
    rows = []
    final = None
    with _finalized_system(model) as system:
        assert system.num_nodes == geometry["n_nodes"]
        system.set_node_load(
            model.tip_node(body), [0.0, 0.0, IEA15MW_TIP_FORCE, 0.0, 0.0, 0.0]
        )
        for step_index in range(1, IEA15MW_STEPS + 1):
            system.step(strict=True)
            if step_index % IEA15MW_SAMPLE == 0:
                final = _displacements(system)
                rows.append(final.reshape(-1))
    assert final is not None
    return rows, CaseRun(name="xval_iea15mw", steps=IEA15MW_STEPS, dt=IEA15MW_DT, states=final)


# ---------------------------------------------------------------------------------------------
# The shared contract: ctest name -> zero-argument callable returning a CaseRun.
# ---------------------------------------------------------------------------------------------
CASES = {
    "xval_dynamic_composite": lambda: dynamic_composite_trajectory()[1],
    "xval_rotating_beam": lambda: rotating_beam_trajectory()[1],
    "xval_massless": lambda: massless_trajectory()[1],
    "xval_rotation_control": lambda: rotation_control_trajectory()[1],
    "xval_compound_rotation": lambda: compound_rotation_trajectory()[1],
    "xval_mass_force": lambda: mass_force_trajectory()[1],
    "xval_precession": lambda: precession_trajectory()[1],
    "xval_spring_mass": lambda: spring_mass_trajectory()[1],
    "xval_revolute_joint": lambda: revolute_joint_trajectory()[1],
    "xval_heavy_top": lambda: heavy_top_trajectory()[1],
    "xval_heavy_top_regression": lambda: heavy_top_regression_trajectory()[1],
    "xval_generator_torque": lambda: generator_torque_trajectory()[1],
    "xval_beam_damping": lambda: beam_damping_trajectory()[1],
    "xval_iea15mw": lambda: iea15mw_trajectory()[1],
    "two_beam_joint": two_beam_joint_case,
    "bearing_chain": bearing_chain_case,
    "hub_multi_blade": hub_multi_blade_case,
    "revolute_joint": revolute_joint_case,
}
