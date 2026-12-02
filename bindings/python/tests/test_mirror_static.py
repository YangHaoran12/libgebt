"""pytest mirror of the static C++ acceptance tests.

Every test runs ``CASES[<ctest name>]()`` from :mod:`mirror_static`, which builds the same physical
case through the public Python API, and asserts the *same* expected values with the *same*
tolerances as the corresponding C++ binary in ``tests/`` (each expectation below cites the file
it was copied from).  Nothing is invented: where the C++ test only asserts an inequality
(e.g. the bisection's load factor) the test asserts the same inequality plus the value the C++
binary itself prints, marked as measured rather than asserted.

Run alone with::

    python3 -m pytest bindings/python/tests/test_mirror_static.py -q

Each test prints the measured error; add ``-s`` to see the numbers on a green run.
"""

from __future__ import annotations

import numpy as np

from mirror_common import CaseRun
from mirror_static import CASES

# ---------------------------------------------------------------------------------------------
# Expected values and tolerances, copied from the C++ tests.
# ---------------------------------------------------------------------------------------------
# tests/cantilever.cpp:41-45 (kynema-fmb test_cantilever_beam.cpp:116,127,139): first three
# components of node 4 after each of the three steps.
CANTILEVER_EXPECTED = np.array(
    [
        [-8.15173937e-08, -1.86549248e-07, 6.97278045e-04],
        [-1.00926258e-06, -7.91711079e-07, 2.65017558e-03],
        [-5.05830945e-06, -2.29457246e-06, 6.30508154e-03],
    ],
    dtype=np.float64,
)
CANTILEVER_TOL = 1e-6  # tests/cantilever.cpp:109-111

# tests/composite_bending.cpp:43 and :48: ux, uy, uz of the tip node, absolute tolerance 1e-9.
COMPOSITE_EXPECTED = np.array(
    [-9.02726627566299e-02, -6.47488486259036e-02, 1.22973648292371e00], dtype=np.float64
)
COMPOSITE_TOL = 1e-9

# tests/rollup.cpp:57-61: converged, |ux + 10| < 1e-9 and |uz| < 1e-9.  The same comment
# quotes kynema's own tip value for the analytical answer (x = -10.0000000000645, z = 0) at
# 1e-12; the Python mirror reaches that too, so both gates are checked.
ROLLUP_EXPECTED_X = -10.0000000000645
ROLLUP_TOL = 1e-9
ROLLUP_KYNEMA_TOL = 1e-12

# tests/curved_bending.cpp:343-355: ux, uy, uz at full load; the driver fails the case when the
# relative error exceeds 1e-8 (the ~1e-9 of the equal-increment ramp is incrementation error).
CURVED_EXPECTED = np.array(
    [-23.6459716009047, 13.7208006040058, 53.5776450626987], dtype=np.float64
)
CURVED_REL_TOL = 1e-8

# tests/static_load_bisection.cpp:42 and :76-85: the rollup through Step() must behave like
# SolveStep (converged, |ux + 10| < 1e-9), and the My = 1e4 cantilever must fail without
# reporting 1.0 or 0.  The value 0.560364 is what the C++ binary prints for that case
# (tests/static_load_bisection.cpp:47 and the measured table in src/step/step.cpp); it is not a
# hard C++ assertion, so it is gated loosely below.
BISECTION_ROLLUP_TOL = 1e-9
BISECTION_FAILING_LOAD_FACTOR = 0.560364
BISECTION_LOAD_FACTOR_TOL = 1e-6  # the six printed digits

CTEST_NAMES = {"cantilever", "composite_bending", "rollup", "curved_bending",
               "static_load_bisection"}


def _check_close(got: float, want: float, tol: float, what: str) -> float:
    """tests/cantilever.cpp:48-49 CheckClose: |got - want| <= tol * max(1, |want|)."""
    limit = tol * max(1.0, abs(want))
    error = abs(got - want)
    assert error <= limit, f"{what}: got {got!r}, want {want!r}, |err|={error:.3e} > {limit:.3e}"
    return error


def test_cases_registry():
    """The contract: CASES maps the five ctest names to zero-argument callables."""
    assert set(CASES) == CTEST_NAMES
    for name, builder in CASES.items():
        assert callable(builder), name


def test_cantilever():
    """tests/cantilever.cpp: kynema cantilever, 3 dynamic steps, tip ux/uy/uz each step, 1e-6."""
    run = CASES["cantilever"]()
    assert isinstance(run, CaseRun)
    assert run.name == "cantilever"
    assert (run.n_nodes, run.steps) == (5, 3)
    assert run.dt == 0.005
    assert run.converged, "a cantilever step did not converge"
    assert len(run.tip_history) == 3, "the C++ test checks every one of the three steps"
    # The history is the tip of the state the CaseRun reports, not a separate solve.
    assert np.array_equal(run.states[-1, :3], run.tip_history[-1])

    worst = 0.0
    for step, got in enumerate(run.tip_history):
        for component, axis in enumerate("xyz"):
            worst = max(
                worst,
                _check_close(
                    got[component],
                    CANTILEVER_EXPECTED[step][component],
                    CANTILEVER_TOL,
                    f"cantilever step {step + 1} tip u{axis}",
                ),
            )
    print(f"cantilever: worst |err| = {worst:.3e} (C++ tolerance {CANTILEVER_TOL:g}, 9 checks)")


def test_composite_bending():
    """tests/composite_bending.cpp: tip ux/uy/uz, absolute tolerance 1e-9."""
    run = CASES["composite_bending"]()
    assert isinstance(run, CaseRun)
    assert run.name == "composite_bending"
    assert (run.n_nodes, run.steps, run.dt) == (15, 1, 0.0)
    assert run.converged, "composite bending did not converge"
    assert abs(run.load_factor - 1.0) <= 1e-10, f"full load not reached: {run.load_factor!r}"

    worst = 0.0
    for component, axis in enumerate("xyz"):
        got = run.tip()[component]
        want = COMPOSITE_EXPECTED[component]
        error = abs(got - want)
        assert error < COMPOSITE_TOL, f"composite tip u{axis}: got {got!r}, want {want!r}"
        worst = max(worst, error)
    print(f"composite_bending: worst |err| = {worst:.3e} (C++ tolerance {COMPOSITE_TOL:g})")


def test_rollup():
    """tests/rollup.cpp: the pure tip moment rolls the beam into a full circle."""
    run = CASES["rollup"]()
    assert isinstance(run, CaseRun)
    assert run.name == "rollup"
    assert (run.n_nodes, run.steps, run.dt) == (15, 1, 0.0)
    assert run.converged, "rollup did not converge"

    tip_x = run.tip()[0]
    tip_z = run.tip()[2]
    # The C++ test's own gate (tests/rollup.cpp:59-61).
    assert abs(tip_x + 10.0) < ROLLUP_TOL, f"rollup tip x = {tip_x!r}, expected -10"
    assert abs(tip_z) < ROLLUP_TOL, f"rollup tip z = {tip_z!r}, expected 0"
    # The kynema figure quoted in the same file, at its stated 1e-12.
    assert abs(tip_x - ROLLUP_EXPECTED_X) <= ROLLUP_KYNEMA_TOL
    assert abs(tip_z) <= ROLLUP_KYNEMA_TOL
    print(
        f"rollup: tip x = {tip_x:.13f} (kynema {ROLLUP_EXPECTED_X}, "
        f"|err| = {abs(tip_x - ROLLUP_EXPECTED_X):.3e}, tolerance {ROLLUP_KYNEMA_TOL:g}); "
        f"tip z = {tip_z:.3e}"
    )


def test_curved_bending():
    """tests/curved_bending.cpp: circular-arc tip displacement at full load, relative 1e-8."""
    run = CASES["curved_bending"]()
    assert isinstance(run, CaseRun)
    assert run.name == "curved_bending"
    assert (run.n_nodes, run.steps, run.dt) == (15, 1, 0.0)
    assert run.converged, "curved bending did not reach full load"
    assert abs(run.load_factor - 1.0) <= 1e-10, f"full load not reached: {run.load_factor!r}"

    worst_rel = 0.0
    for component, axis in enumerate("xyz"):
        got = run.tip()[component]
        want = CURVED_EXPECTED[component]
        rel = abs((got - want) / want)
        assert rel <= CURVED_REL_TOL, (
            f"curved tip u{axis}: got {got!r}, want {want!r}, rel={rel:.3e} > {CURVED_REL_TOL:g}"
        )
        worst_rel = max(worst_rel, rel)
    print(f"curved_bending: worst rel err = {worst_rel:.3e} (C++ tolerance {CURVED_REL_TOL:g})")


def test_static_load_bisection():
    """tests/static_load_bisection.cpp: Step() on a convergent case and on a failing one."""
    run = CASES["static_load_bisection"]()
    assert isinstance(run, CaseRun)
    assert run.name == "static_load_bisection"
    assert run.n_nodes == 15

    # Part 1: the rollup solved through step::Step must match the SolveStep answer.
    assert run.steps == 2
    assert run.converged, "the rollup did not converge through Step()"
    assert abs(run.tip()[0] + 10.0) < BISECTION_ROLLUP_TOL, (
        f"rollup through Step(): tip x = {run.tip()[0]!r}, expected -10"
    )
    assert abs(run.load_factor - 1.0) <= 1e-10, (
        f"a converged full-load solve must report load_factor 1.0, got {run.load_factor!r}"
    )

    # Part 2: the My = 1e4 cantilever must fail and report the highest factor that converged.
    failing = run.failing
    assert failing["converged"] is False, "the My = 1e4 cantilever was expected to fail"
    factor = failing["load_factor"]
    assert 0.0 < factor < 1.0, f"failed bisection reported load_factor = {factor!r}"
    assert abs(factor - BISECTION_FAILING_LOAD_FACTOR) <= BISECTION_LOAD_FACTOR_TOL, (
        f"failed bisection reached load_factor {factor!r}, C++ reports "
        f"{BISECTION_FAILING_LOAD_FACTOR}"
    )
    print(
        f"static_load_bisection: rollup lf = {run.load_factor:.6f}, tip x = {run.tip()[0]:.13f}; "
        f"failing My=1e4 lf = {factor:.6f} (C++ {BISECTION_FAILING_LOAD_FACTOR}), "
        f"iterations = {failing['iterations']}, attempts = {failing['solve_attempts']}"
    )
