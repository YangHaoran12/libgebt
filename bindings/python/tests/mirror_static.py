"""Python mirrors of the five static C++ acceptance tests (``tests/*.cpp``).

Each public ``run_*`` function builds the same physical case as the C++ binary of the same name
through the public Python API (``gebt.Model`` / ``add_beam`` / ``finalize`` / ``system`` /
``set_tip_load`` / ``step``) and returns a :class:`MirrorCaseRun`: the shared
``mirror_common.CaseRun`` contract (``name``, ``steps``, ``dt``, ``states`` -- the final accepted
``(n_nodes, 7)`` ``[ux, uy, uz, qw, qx, qy, qz]`` displacement rows) plus the ``StepResult``
facts the C++ tests assert on.  ``CASES`` keys are the ctest names, so the parity harness can
pair them with the C++ state dump by name.

How each C++ case maps onto the Python API
------------------------------------------
``cantilever`` (tests/cantilever.cpp)
    5-node LSFE (``element_order=4``, GLL-4 nodes), 7-point Gauss-Legendre quadrature over the
    whole beam (``section_refinement=6``), kynema's mass/stiffness section, straight 10 m axis,
    tip force ``100*sin(10*t)`` in z at ``t = 0.005*(step+1)`` for three steps, ``max_iter=5``,
    ``dt=0.005``, ``rho_inf=0``.  Dynamic, so ``System.step()`` is exactly the C++
    ``step::SolveStep`` call: one generalized-alpha step, no load stepping.
``composite_bending`` (tests/composite_bending.cpp)
    15-node LSFE (``element_order=14``), 15-point GL (``section_refinement=14``), coupled
    stiffness, static transverse tip force 150.
``rollup`` (tests/rollup.cpp)
    Same 15-node straight beam, isotropic section (``C = diag(1770e3, 1770e3, 1770e3, 8.16e3,
    86.9e3, 215e3)``), tip moment ``My = -2*pi*86.9e3/L``: the pure moment rolls the beam into a
    full circle, so the analytical tip displacement is ``x = -10, z = 0``.
``curved_bending`` (tests/curved_bending.cpp)
    15-node LSFE on kynema's circular-arc reference axis (3 keypoints, fitted by the same
    reference-line least-squares/projection path the C++ driver transcribes), GL-15 quadrature,
    tip load ``Fz = +600``.
``static_load_bisection`` (tests/static_load_bisection.cpp)
    Two solves.  First the rollup at full load, driven through ``step::Step`` (the bisection) --
    it must reach the same answer as a single ``SolveStep``.  Then a 15-node cantilever-section
    beam under ``My = 1e4``, which cannot reach full load and must report the highest load factor
    that did converge.

Static semantics: ``System.step()`` on a static model runs ``step::Step`` (kynema's
bisection/retry wrapper), while ``tests/cantilever.cpp``, ``tests/composite_bending.cpp`` and
``tests/rollup.cpp`` call ``step::SolveStep`` (one Newton solve at the applied load) and
``tests/curved_bending.cpp`` ramps the load by hand.  ``step::Step`` runs the same predictor and
the same Newton iteration as ``SolveStep`` on its first, full-load attempt, so on the cases that
converge at full load the two paths agree to round-off; they were checked against the C++
binaries.  ``curved_bending`` is the one case whose C++ driver needs the ramp (a cold
``SolveStep`` stalls at F = 450 N and F = 600 N): the Python mirror drives it through
``step::Step`` instead, which is the bisection the driver's own ``bisin`` mode validates and
which reaches the same kynema answer.  ``static_load_bisection`` is precisely the test of that
bisection semantics; its C++ source also calls ``step::SolveStep`` directly to compare the two
entry points, which the Python API does not expose (only ``System.step()``), so the mirror
checks the ``Step()`` solution against the same expected value instead.

The root clamp is the C++ ``AddFixedBC(ids.front())`` itself: ``add_beam(root="free")`` keeps
the builder from installing its own prescribed-root constraint and ``add_constraint(gebt.Fixed(0))``
adds the FixedBC on the single beam's first node.  One construction-level equivalence the mirror
relies on: the ``add_beam`` calls use two uniform user sections plus ``section_refinement``
where the C++ tests hand ``BeamElement`` an explicit quadrature list; for a uniform section both
produce the same quadrature points and the same section matrices at them.
"""

from __future__ import annotations

import math
from contextlib import contextmanager
from dataclasses import dataclass, field

import numpy as np

import gebt

from mirror_common import CaseRun

__all__ = [
    "CASES",
    "MirrorCaseRun",
    "run_cantilever",
    "run_composite_bending",
    "run_rollup",
    "run_curved_bending",
    "run_static_load_bisection",
]

_STRAIGHT_LENGTH = 10.0  # tests/*.cpp: const double L = 10.0

# ---------------------------------------------------------------------------------------------
# Section matrices (copied from the C++ tests; all are in the material frame, section order
# [axial, shear1, shear2, bend1, bend2, torsion]).
# ---------------------------------------------------------------------------------------------
# tests/cantilever.cpp:19-29 = kynema-fmb test_cantilever_beam.cpp:36-50
KYNEMA_MASS = np.array(
    [
        [8.538e-2, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 8.538e-2, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 8.538e-2, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.4433e-2, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.40972e-2, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 1.0336e-2],
    ],
    dtype=np.float64,
)
KYNEMA_STIFFNESS = np.array(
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

# tests/composite_bending.cpp:23-29: identity mass, coupled bending stiffness.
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

# tests/rollup.cpp:28-31 (= tests/static_load_bisection.cpp:17-20) and
# tests/curved_bending.cpp:204: isotropic / curved sections.
ROLLUP_STIFFNESS = np.diag([1770e3, 1770e3, 1770e3, 8.16e3, 86.9e3, 215.0e3])
CURVED_STIFFNESS = np.diag([100.0e5, 41.6667e5, 41.6667e5, 8.333e5, 8.333e5, 8.333e5])

# tests/static_load_bisection.cpp:25-32: the cantilever section built explicitly (mass is a
# diagonal matrix, not the full kMass of tests/cantilever.cpp; Mc(4,4) differs in its last digit).
BISECTION_CANTILEVER_MASS = np.diag(
    [8.538e-2, 8.538e-2, 8.538e-2, 1.4433e-2, 0.4097e-2, 1.0336e-2]
)

_IDENTITY6 = np.eye(6)

# tests/rollup.cpp:51 and tests/static_load_bisection.cpp:29: a full circle needs the tip
# moment My = -2*pi*E*I/L.
ROLLUP_TIP_MOMENT = -2.0 * math.pi * 86.9e3 / _STRAIGHT_LENGTH

# ---------------------------------------------------------------------------------------------
# Solver parameters: the Python Model equivalent of StepParameters::FromRhoInf(...).
# ``static_load_retries`` is not a FromRhoInf argument in the C++ drivers; 20 is the library
# default and the budget the curved/bisection drivers use, so it is stated explicitly here.
# ---------------------------------------------------------------------------------------------
# tests/cantilever.cpp:97: FromRhoInf(true, 5, 0.005, 0.0) -- dynamic, max_iter=5, dt=0.005 s,
# rho_inf=0, default atol/rtol (1e-5 / 1e-3).
_CANTILEVER_PARAMS = dict(
    dynamic=True,
    dt=0.005,
    rho_inf=0.0,
    atol=1e-5,
    rtol=1e-3,
    max_iter=5,
    static_load_retries=20,
    gravity=(0.0, 0.0, 0.0),
)
# tests/composite_bending.cpp:40, tests/rollup.cpp:54, tests/static_load_bisection.cpp:32
# and tests/curved_bending.cpp:264:
# FromRhoInf(false, 15, 1.0, 1.0, 1e-11, 1e-9) -- static, max_iter=15, h=1, rho_inf=1.
_STATIC_PARAMS = dict(
    dynamic=False,
    dt=1.0,
    rho_inf=1.0,
    atol=1e-11,
    rtol=1e-9,
    max_iter=15,
    static_load_retries=20,
    gravity=(0.0, 0.0, 0.0),
)
# tests/static_load_bisection.cpp:76: FromRhoInf(false, 20, 1.0, 1.0, 1e-11, 1e-9).
_STATIC_PARAMS_MAX_ITER_20 = {**_STATIC_PARAMS, "max_iter": 20}


# ---------------------------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------------------------
def _straight_axis(length: float = _STRAIGHT_LENGTH):
    """Reference-axis keypoints of the straight beam along x (``tests/*.cpp``: x0 = L*s)."""
    return [(0.0, (0.0, 0.0, 0.0)), (1.0, (length, 0.0, 0.0))]


# tests/curved_bending.cpp:206-212: kynema's arc_points {grid_location, x, y, z}.  The first
# component is the reference-axis grid location, NOT an arc length.  ``add_beam`` requires
# s in [0, 1] and the builder maps the keypoint grid onto [-1, 1] with its own min/max, so
# dividing by the last grid location produces exactly the same fitted axis.
_CURVED_GRID = (0.0, 3.82683e01, 7.07107e01)
_CURVED_POINTS = (
    (0.0, 0.0, 0.0),
    (3.82683e01, -7.61205e00, 0.0),
    (7.07107e01, -2.92893e01, 0.0),
)


def _curved_axis():
    """Reference-axis keypoints of kynema's 45-degree circular arc."""
    span = _CURVED_GRID[-1]
    return [(grid / span, point) for grid, point in zip(_CURVED_GRID, _CURVED_POINTS)]


# ---------------------------------------------------------------------------------------------
# Model building helpers
# ---------------------------------------------------------------------------------------------
@contextmanager
def _system_for(params, beam):
    """Build one beam body with a clamped root and yield its system; close both on exit."""
    model = gebt.Model(**params)
    try:
        model.add_beam(**beam)
        # tests/*.cpp: model.AddFixedBC(ids.front()).  A single beam starts at node 0, and
        # root="free" in add_beam only stops the builder from adding its own prescribed-root
        # constraint; gebt.Fixed is the C++ FixedBC.
        model.add_constraint(gebt.Fixed(0))
        model.finalize()
        system = model.system()
    finally:
        model.close()
    try:
        yield system
    finally:
        system.close()


def _beam(*, element_order, section_refinement, mass, stiffness, ref_axis):
    """``add_beam`` arguments shared by the mirrors.

    ``quadrature="gauss-legendre"`` with ``section_refinement=n`` puts ``n + 1`` GL points over
    the whole beam, which is how the C++ tests build their explicit ``BeamElement.quadrature``
    (7 points for the cantilever, 15 for the rest).  The user sections at s = 0 and s = 1 are
    uniform over the beam, so the refined sections the builder derives are the same matrices.
    """
    return dict(
        element_order=element_order,
        quadrature="gauss-legendre",
        style="whole-beam",
        section_refinement=section_refinement,
        ref_axis=ref_axis,
        sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],
        damping=np.zeros(6),
        root="free",  # the FixedBC is added explicitly by _system_for
    )


def _final_states(system) -> np.ndarray:
    """The ``(n_nodes, 7)`` ``[ux, uy, uz, qw, qx, qy, qz]`` displacement rows of the state."""
    return np.array(system.node_states()["displacement"], dtype=np.float64, copy=True)


# ---------------------------------------------------------------------------------------------
# CaseRun with the diagnostics the C++ tests need
# ---------------------------------------------------------------------------------------------
@dataclass
class MirrorCaseRun(CaseRun):
    """``CaseRun`` plus the ``StepResult`` facts the C++ tests assert on.

    The ``mirror_common.CaseRun`` contract is unchanged, so a ``MirrorCaseRun`` can be used
    anywhere a ``CaseRun`` is expected (name/steps/dt/states).  The extra fields only carry what
    a single final state cannot express: the per-step tip displacements ``tests/cantilever.cpp``
    checks after each of its three steps (``tip_history``) and the static load factors of
    ``tests/static_load_bisection.cpp`` (``load_factor`` for the rollup solve, ``failing`` for
    the deliberately non-convergent one).

    ``static_load_bisection`` is the one case with two solves: its ``states`` are the rollup
    solution of part 1 -- the only full-load converged configuration in that C++ test.  Part 2
    is a failure-mode probe whose rolled-back partial state is reported in ``failing["tip"]``
    instead, because it is not a meaningful "final accepted state" for the parity dump.
    """

    converged: bool = True
    load_factor: float = 1.0
    iterations: int = 0
    #: one [ux, uy, uz] tip row per solve call (cantilever: three, one per load step).
    tip_history: list = field(default_factory=list)
    #: diagnostics of the secondary non-convergent solve (static_load_bisection only).
    failing: dict = field(default_factory=dict)


# ---------------------------------------------------------------------------------------------
# Cases (ctest names)
# ---------------------------------------------------------------------------------------------
def run_cantilever() -> MirrorCaseRun:
    """tests/cantilever.cpp: kynema's cantilever regression, three dynamic steps."""
    beam = _beam(
        element_order=4,  # 5 GLL nodes
        section_refinement=6,  # 7-point Gauss-Legendre over the whole beam
        mass=KYNEMA_MASS,
        stiffness=KYNEMA_STIFFNESS,
        ref_axis=_straight_axis(),
    )
    tip_history = []
    converged = True
    load_factor = 1.0
    iterations = 0
    with _system_for(_CANTILEVER_PARAMS, beam) as system:
        for step in range(3):
            # kynema-fmb applies 100*sin(10*t) in z at the tip node.
            force = 100.0 * math.sin(10.0 * 0.005 * (step + 1))
            system.set_tip_load([0.0, 0.0, force, 0.0, 0.0, 0.0])
            result = system.step()
            converged = converged and result.converged
            load_factor = result.load_factor
            iterations += result.iterations
            tip_history.append(_final_states(system)[-1, :3].copy())
        states = _final_states(system)
    return MirrorCaseRun(
        name="cantilever",
        steps=3,
        dt=0.005,
        states=states,
        converged=converged,
        load_factor=load_factor,
        iterations=iterations,
        tip_history=tip_history,
    )


def run_composite_bending() -> MirrorCaseRun:
    """tests/composite_bending.cpp: 15-node LSFE, 15-point GL, tip Fz = 150 N."""
    beam = _beam(
        element_order=14,
        section_refinement=14,
        mass=_IDENTITY6,
        stiffness=COMPOSITE_STIFFNESS,
        ref_axis=_straight_axis(),
    )
    with _system_for(_STATIC_PARAMS, beam) as system:
        system.set_tip_load([0.0, 0.0, 150.0, 0.0, 0.0, 0.0])
        result = system.step()
        states = _final_states(system)
    return MirrorCaseRun(
        name="composite_bending",
        steps=1,
        dt=0.0,
        states=states,
        converged=result.converged,
        load_factor=result.load_factor,
        iterations=result.iterations,
    )


def run_rollup() -> MirrorCaseRun:
    """tests/rollup.cpp: a pure tip moment rolls the beam into a full circle."""
    beam = _beam(
        element_order=14,
        section_refinement=14,
        mass=_IDENTITY6,
        stiffness=ROLLUP_STIFFNESS,
        ref_axis=_straight_axis(),
    )
    with _system_for(_STATIC_PARAMS, beam) as system:
        system.set_tip_load([0.0, 0.0, 0.0, 0.0, ROLLUP_TIP_MOMENT, 0.0])
        result = system.step()
        states = _final_states(system)
    return MirrorCaseRun(
        name="rollup",
        steps=1,
        dt=0.0,
        states=states,
        converged=result.converged,
        load_factor=result.load_factor,
        iterations=result.iterations,
    )


def run_curved_bending() -> MirrorCaseRun:
    """tests/curved_bending.cpp: 15-node LSFE on a circular arc, tip Fz = +600 N."""
    beam = _beam(
        element_order=14,
        section_refinement=14,
        mass=_IDENTITY6,
        stiffness=CURVED_STIFFNESS,
        ref_axis=_curved_axis(),
    )
    # The C++ driver applies the 600 N tip load in equal increments and calls SolveStep after
    # every one of them (20 by default, 5 for its ``bisin`` mode).  Here one System.step() runs
    # step::Step, whose bisection does that incrementing internally and reaches full load.
    with _system_for(_STATIC_PARAMS, beam) as system:
        system.set_tip_load([0.0, 0.0, 600.0, 0.0, 0.0, 0.0])
        result = system.step()
        states = _final_states(system)
    return MirrorCaseRun(
        name="curved_bending",
        steps=1,
        dt=0.0,
        states=states,
        converged=result.converged,
        load_factor=result.load_factor,
        iterations=result.iterations,
    )


def run_static_load_bisection() -> MirrorCaseRun:
    """tests/static_load_bisection.cpp: rollup through step::Step, plus a failing cantilever.

    The C++ source also runs ``step::SolveStep`` directly and compares the two entry points bit
    for bit ("difference between the two paths: 0.000e+00").  The Python API exposes only
    ``System.step()`` (``step::Step``), so part 1 checks the bisection solution against the same
    expected tip value the C++ test uses for that comparison.
    """
    # Part 1: the rollup must give the same answer through the bisection as through SolveStep.
    rollup_beam = _beam(
        element_order=14,
        section_refinement=14,
        mass=_IDENTITY6,
        stiffness=ROLLUP_STIFFNESS,
        ref_axis=_straight_axis(),
    )
    with _system_for(_STATIC_PARAMS, rollup_beam) as system:
        system.set_tip_load([0.0, 0.0, 0.0, 0.0, ROLLUP_TIP_MOMENT, 0.0])
        rollup = system.step()
        states = _final_states(system)

    # Part 2: the cantilever section under My = 1e4 cannot reach full load; the bisection must
    # report the highest factor that did converge instead of 1.0 or 0.
    failing_beam = _beam(
        element_order=14,
        section_refinement=14,
        mass=BISECTION_CANTILEVER_MASS,
        stiffness=KYNEMA_STIFFNESS,
        ref_axis=_straight_axis(),
    )
    with _system_for(_STATIC_PARAMS_MAX_ITER_20, failing_beam) as system:
        system.set_tip_load([0.0, 0.0, 0.0, 0.0, 1.0e4, 0.0])
        failing = system.step()
        failing_tip = _final_states(system)[-1, :3].copy()

    return MirrorCaseRun(
        name="static_load_bisection",
        steps=2,
        dt=0.0,
        states=states,
        converged=rollup.converged,
        load_factor=rollup.load_factor,
        iterations=rollup.iterations,
        failing={
            "converged": failing.converged,
            "load_factor": failing.load_factor,
            "iterations": failing.iterations,
            "solve_attempts": failing.solve_attempts,
            "tip": failing_tip,
        },
    )


#: ctest name -> zero-argument builder/runnable returning a :class:`MirrorCaseRun`.
CASES = {
    "cantilever": run_cantilever,
    "composite_bending": run_composite_bending,
    "rollup": run_rollup,
    "curved_bending": run_curved_bending,
    "static_load_bisection": run_static_load_bisection,
}
