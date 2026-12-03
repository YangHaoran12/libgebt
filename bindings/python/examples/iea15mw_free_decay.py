#!/usr/bin/env python3
"""Tutorial 2 -- free decay of the IEA-15-240-RWT blade.

This tutorial runs a two-phase analysis of the real IEA-15MW blade geometry through the
public Python API:

* **phase 1 (static preload)**: clamp the root, apply a tip force ``Fz`` and solve the
  static equilibrium with ``Model(dynamic=False)``;
* **phase 2 (free decay)**: build a *new* dynamic model from the same discretisation,
  use the phase-1 displacement of every node as its initial displacement ``u0``, remove
  the load and integrate the free vibration, then estimate the period and the
  logarithmic decrement from the tip displacement ``uz(t)``.

Why a static preload is the initial displacement
------------------------------------------------
The dynamic solver needs a complete initial state at ``t = 0``: displacement, rotation,
velocity and acceleration.  The easiest physically meaningful state to produce is the
static equilibrium under the load of interest: solve once with ``dynamic=False``, read
every node's ``displacement`` (7 values: ``[ux, uy, uz, qw, qx, qy, qz]``), and start the
dynamic model from exactly that state with zero velocity.  Removing the load then gives a
clean free decay around the undeformed configuration.

A model's ``dynamic`` flag (and ``dt``/``rho_inf``) is fixed when the model is created and
cannot be switched later, so phase 1 and phase 2 are **two models**, not one model
restarted in another mode.  The phase-2 ``nodes`` list carries ``u0``; ``x0`` (the
reference geometry) is unchanged.

Explicit geometry: the YAML -> arrays translation lives in Python
------------------------------------------------------------------
The library never parses YAML or any other deck format.  Translating an input deck into the
flat arrays ``add_beam`` takes is the caller's job, and this tutorial shows the user-facing way
to do it: ``gebt.read_windio_blade_yaml`` reads the windIO deck and returns explicit
``nodes``/``sections``/``quadrature``/``mu`` lists in exactly the shape ``add_beam(nodes=...,
sections=..., quadrature=...)`` accepts.  It reads only the four windIO blade keys the case
needs -- ``outer_shape_bem.reference_axis.{x,y,z}``, ``outer_shape_bem.twist`` and
``elastic_properties_mb.six_x_six.{stiff_matrix,inertia_matrix}`` -- and produces:

* 11 nodes on a cosine distribution ``0.5 (1 - cos(pi i / 10))``, each a reference-axis point
  plus a ``[qw, qx, qy, qz]`` quaternion built from the unit tangent (central differences,
  one-sided at the ends);
* 20 sections at the 2-point Gauss-Legendre points of 10 equal segments: the windIO 21
  upper-triangle values interpolated at ``s``, expanded to a symmetric 6x6, re-expressed in
  libgebt's beam frame (the deck's span is +z, the beam's local 1 axis is +x) and rotated by
  the NEGATED reference twist about local 1 (kynema's ``AddRefAxisTwist(grid, -twist)``);
* the matching 20 quadrature points, ``xi = 2 s - 1`` with weights summing to 2.

That is a **simplified** discretisation chosen for a tutorial, not a mirror of kynema's
pipeline.  kynema-fmb's builder fits a spline, refines the sections and builds its own
segmented rule; its final model is dumped in ``xval/data/iea15mw_beam.tsv`` (11 nodes, 50
refined already-twist-rotated sections, 50 quadrature points, ``mu``), which is what the C++
cross-validation test (``tests/xval_iea15mw.cpp``) and the Python mirror
(``tests/mirror_dynamic.py``) run.  ``--data PATH`` switches this tutorial to that dump, so the
two paths can be compared on the same screen.  The YAML path is the one a user starts from; the
TSV path is regression data.

The static and dynamic models are unchanged: ``add_beam`` uses the arrays verbatim -- the
library does no reference-axis fit, no root placement, no section refinement and no quadrature
generation on the explicit path.  Phase 2 hands the same arrays back, only adding ``u0`` to
each node.

What is measured
----------------
* ``A0`` -- the initial tip amplitude (the static deflection, released from rest);
* ``A_end`` -- the tip displacement at the last recorded step;
* the zero crossings of ``uz(t)``, from which a period is estimated (successive
  crossings are half a period apart);
* ``A1`` -- the first peak after the first zero crossing, and the logarithmic decrement
  ``delta = ln(A0 / A1) / n_cycles``.

``rho_inf = 0.4`` adds a little numerical damping (generalized-alpha); neither reader supplies
material damping (``mu = 0``), so this free decay is damped mostly by the integrator, not by
the section damping.  The static equilibrium shape is also not a pure first mode (it contains
higher-mode content), so the peak-to-peak decay is only a rough estimate -- which is
exactly what a tutorial needs.  The precise golden comparison against kynema-fmb lives in
the pytest mirror (``bindings/python/tests/mirror_dynamic.py``), not here.

Run
---
::

    GEBT_LIB=$PWD/build/libgebt.so PYTHONPATH=$PWD/bindings/python \\
        python3 bindings/python/examples/iea15mw_free_decay.py
    # ... --quick               200 steps instead of 2000 (no period estimate)
    # ... --steps 1000          explicit step count
    # ... --force=-200e3       a different tip load
    # ... --yaml path/to/IEA-15-240-RWT.yaml     another windIO deck
    # ... --data path/to/iea15mw_beam.tsv      the kynema builder dump (regression data)
    # ... --plot               also write iea15mw_free_decay.png (needs matplotlib)

The last line of the output is ``PASS`` or ``FAILED`` (``tests/test_examples.py`` greps
for it and requires exit status 0).  Reading the YAML needs PyYAML (``pip install pyyaml``);
nothing beyond numpy is required otherwise.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np

import gebt

#: Default analysis parameters (the tutorial defaults, not the golden-test ones).
DEFAULT_FORCE = -100.0e3  # N, downward tip force
DEFAULT_STEPS = 2000  # 2 s at dt = 1 ms
QUICK_STEPS = 200  # 0.2 s: a smoke test, too short for a zero crossing
DT = 1.0e-3  # s
RHO_INF = 0.4  # generalized-alpha spectral radius (some numerical damping)

#: Static phase: one step, tight Newton tolerances (the load is applied in one go and
#: the solver bisects internally if needed).
STATIC_PARAMS = dict(
    dynamic=False,
    dt=1.0,  # unused by a static solve, but must be positive
    rho_inf=1.0,  # unused by a static solve
    atol=1e-10,
    rtol=1e-8,
    max_iter=20,
    static_load_retries=20,
)
#: Dynamic phase: loose enough to keep the 2000-step tutorial quick, tight enough that
#: every step of the decay converges.
DYNAMIC_PARAMS = dict(
    dynamic=True,
    dt=DT,
    rho_inf=RHO_INF,
    atol=1e-8,
    rtol=1e-6,
    max_iter=15,
)

#: A first-flap period outside this band would mean the analysis is wrong.
PERIOD_RANGE = (1.0, 20.0)


def default_yaml_path():
    """``<repo>/xval/data/iea15mw_blade.yaml``, located relative to this file.

    The script may be started from any working directory; ``--yaml`` overrides the path.
    """
    repo_root = Path(__file__).resolve().parents[3]  # examples -> python -> bindings -> repo
    return repo_root / "xval" / "data" / "iea15mw_blade.yaml"


def default_data_path():
    """``<repo>/xval/data/iea15mw_beam.tsv``, located relative to this file.

    The script may be started from any working directory; ``--data`` overrides the path.
    """
    repo_root = Path(__file__).resolve().parents[3]  # examples -> python -> bindings -> repo
    return repo_root / "xval" / "data" / "iea15mw_beam.tsv"


def read_geometry(path, kind):
    """Read the blade discretisation, printing a clear error and returning ``None`` on failure.

    ``kind`` is ``"yaml"`` (windIO deck, translated by :func:`gebt.read_windio_blade_yaml`) or
    ``"tsv"`` (the kynema builder's final discretisation).
    """
    path = Path(path)
    if not path.is_file():
        print(f"error: IEA-15MW geometry file not found: {path}", file=sys.stderr)
        if kind == "yaml":
            print(
                "       pass --yaml <path>, or run from a source checkout that contains "
                "xval/data/iea15mw_blade.yaml",
                file=sys.stderr,
            )
        else:
            print(
                "       pass --data <path>, or run from a source checkout that contains "
                "xval/data/iea15mw_beam.tsv",
                file=sys.stderr,
            )
        return None
    try:
        if kind == "tsv":
            return gebt.read_iea15mw_beam_tsv(path)
        return gebt.read_windio_blade_yaml(path)
    except ImportError as error:
        print(f"error: reading windIO YAML requires PyYAML: {error}", file=sys.stderr)
        return None
    except ValueError as error:
        print(f"error: malformed IEA-15MW geometry file: {error}", file=sys.stderr)
        return None


def static_preload(beam, force):
    """Phase 1: solve the static equilibrium under a tip force.

    Returns ``(result, displacement)`` where ``displacement`` is the ``(n_nodes, 7)``
    displacement/rotation state the static solve converged to.
    """
    model = gebt.Model(**STATIC_PARAMS)
    try:
        body = model.add_beam(
            nodes=beam["nodes"],  # [(s, x0_7), ...]
            sections=beam["sections"],  # [(s, M6, C6), ...]
            quadrature=beam["quadrature"],  # [(xi, weight), ...]
            damping=beam["mu"],  # 6 stiffness-proportional coefficients
            root="fixed",  # clamped first node (explicit mode: PrescribedBC identity)
        )
        model.finalize()
        with model.system() as system:
            tip = model.tip_node(body)
            system.set_node_load(tip, [0.0, 0.0, force, 0.0, 0.0, 0.0])
            result = system.step()
            states = system.node_states()
            displacement = np.array(states["displacement"], dtype=np.float64)
    finally:
        model.close()
    return result, displacement


def free_decay(beam, displacement, steps):
    """Phase 2: integrate the free vibration from the static displacement.

    Every node keeps its reference pose ``x0`` but gets ``u0 = displacement``; the loads
    are zero (never assigned), so the blade oscillates about its undeformed shape.
    Returns ``(times, tip_uz, nonconverged_steps, iteration_counts)``.
    """
    nodes = [
        (float(s), np.asarray(x0, dtype=np.float64), displacement[index])
        for index, (s, x0) in enumerate(beam["nodes"])
    ]
    model = gebt.Model(**DYNAMIC_PARAMS)
    try:
        body = model.add_beam(
            nodes=nodes,
            sections=beam["sections"],
            quadrature=beam["quadrature"],
            damping=beam["mu"],
            root="fixed",
        )
        model.finalize()
        with model.system() as system:
            tip = model.tip_node(body)
            times = [system.time]
            tip_uz = [float(displacement[tip][2])]
            nonconverged = 0
            iterations = []
            for _ in range(steps):
                result = system.step()
                if not result.converged:
                    nonconverged += 1
                iterations.append(result.iterations)
                times.append(system.time)
                tip_uz.append(float(system.node_states()["displacement"][tip][2]))
    finally:
        model.close()
    return np.asarray(times), np.asarray(tip_uz), nonconverged, iterations


def zero_crossings(times, values, threshold):
    """Times at which ``values`` crosses zero, using a hysteresis band.

    A crossing is only accepted after the signal has left the band ``[-threshold,
    threshold]`` with the opposite sign, so the small higher-mode wiggles around a zero
    crossing do not register as extra cycles.  The reported time is linearly interpolated
    at the actual sign change, which may be a few samples before the threshold excursion
    that triggered it.
    """
    crossings = []
    state = 1 if values[0] > threshold else (-1 if values[0] < -threshold else 0)

    def crossing_time(index, direction):
        """Interpolate the zero crossing that precedes the state flip at ``index``."""
        before = index - 1
        while before > 0 and values[before] * direction > 0.0:
            before -= 1
        value_before, value_after = values[before], values[before + 1]
        if value_after == value_before:
            return float(times[before])
        fraction = -value_before / (value_after - value_before)
        return float(times[before] + fraction * (times[before + 1] - times[before]))

    for index in range(1, len(values)):
        if state <= 0 and values[index] > threshold:
            crossings.append(crossing_time(index, +1))
            state = 1
        elif state >= 0 and values[index] < -threshold:
            crossings.append(crossing_time(index, -1))
            state = -1
    return crossings


def analyse(times, tip_uz):
    """Initial/final amplitudes, zero-crossing period, first peak and log decrement."""
    amplitude0 = abs(float(tip_uz[0]))
    amplitude_end = abs(float(tip_uz[-1]))
    result = {
        "A0": amplitude0,
        "A_end": amplitude_end,
        "crossings": [],
        "period": None,
        "A1": None,
        "peak_time": None,
        "delta": None,
    }
    if amplitude0 == 0.0:  # no preload -> nothing to analyse
        return result
    crossings = zero_crossings(times, tip_uz, threshold=0.1 * amplitude0)
    result["crossings"] = crossings
    if len(crossings) >= 2:
        # Successive crossings have opposite directions, so each gap is half a period.
        period = 2.0 * float(np.mean(np.diff(crossings)))
        result["period"] = period
        mask = (times > crossings[0]) & (times < crossings[1])
        if np.any(mask):
            window = np.abs(tip_uz[mask])
            peak = int(np.argmax(window))
            amplitude1 = float(window[peak])
            peak_time = float(times[mask][peak])
            result["A1"] = amplitude1
            result["peak_time"] = peak_time
            cycles = peak_time / period
            if amplitude1 > 0.0 and cycles > 0.0:
                result["delta"] = float(np.log(amplitude0 / amplitude1) / cycles)
    return result


def save_plot(times, tip_uz, analysis, path):
    """Plot ``uz(t)`` and save it as a PNG; skip with a note if matplotlib is missing."""
    try:
        import matplotlib

        matplotlib.use("Agg")  # headless: the tutorial may run over SSH / in CI
        import matplotlib.pyplot as plt
    except ImportError:
        print("   note: matplotlib is not installed; skipping --plot")
        return False

    figure, axes = plt.subplots(figsize=(9.0, 4.5))
    axes.plot(times, tip_uz, color="tab:blue", linewidth=1.0, label="tip $u_z(t)$")
    axes.axhline(0.0, color="0.7", linewidth=0.8)
    axes.plot(
        [times[0]], [tip_uz[0]], "o", color="tab:red", markersize=5,
        label=f"$A_0$ = {analysis['A0']:.3f} m",
    )
    axes.plot(
        [times[-1]], [tip_uz[-1]], "s", color="tab:orange", markersize=5,
        label=f"$A_{{end}}$ = {analysis['A_end']:.3f} m",
    )
    for crossing in analysis["crossings"]:
        axes.axvline(crossing, color="0.85", linewidth=0.7, zorder=0)
    title = "IEA-15MW free decay"
    if analysis["period"] is not None:
        title += f" -- T ~ {analysis['period']:.3f} s"
        if analysis["delta"] is not None:
            title += f", delta ~ {analysis['delta']:.3f}"
    axes.set_title(title)
    axes.set_xlabel("time [s]")
    axes.set_ylabel("tip displacement $u_z$ [m]")
    axes.grid(True, alpha=0.3)
    axes.legend(loc="best", fontsize=8)
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)
    print(f"   plot written to {Path(path).resolve()}")
    return True


def record(checks, name, passed, detail=""):
    """Append one assertion result and print it."""
    checks.append((name, bool(passed)))
    suffix = f"  ({detail})" if detail else ""
    print(f"  [{'ok' if passed else 'FAIL'}] {name}{suffix}")


def run(args):
    """Run the tutorial; return the process exit status (0 = all checks passed)."""
    checks = []
    steps = QUICK_STEPS if args.quick else DEFAULT_STEPS
    if args.steps is not None:
        steps = int(args.steps)
    force = float(args.force)

    if args.data is not None:
        source_kind = "tsv"
        source_path = Path(args.data)
    else:
        source_kind = "yaml"
        source_path = Path(args.yaml) if args.yaml is not None else default_yaml_path()
    beam = read_geometry(source_path, source_kind)
    if beam is None:
        print("FAILED")
        return 1

    print("IEA-15MW blade free decay (tutorial 2)")
    print(f"  source: {Path(source_path).resolve()}")
    if source_kind == "yaml":
        print("          windIO YAML -> explicit arrays (gebt.read_windio_blade_yaml)")
    else:
        print("          kynema builder TSV dump (regression data)")
    print(
        f"  discretisation: {beam['n_nodes']} nodes, {beam['n_sections']} sections, "
        f"{beam['n_quad']} quadrature points"
    )
    if source_kind == "yaml":
        print("  note: the YAML path uses this tutorial's simplified discretisation (cosine-spaced")
        print("        nodes, 2-point Gauss-Legendre per segment); it is NOT a golden mirror of")
        print("        kynema's builder.  Pass --data ... to run the exact TSV discretisation.")
    print(f"  damping mu = {np.array2string(beam['mu'], precision=3)}")
    print(f"  tip force Fz = {force:g} N, dt = {DT:g} s, rho_inf = {RHO_INF:g}, steps = {steps}")

    print("\nPhase 1/2: static preload (Model(dynamic=False), explicit geometry, root='fixed')")
    phase1_start = time.perf_counter()
    static_result, displacement = static_preload(beam, force)
    phase1_time = time.perf_counter() - phase1_start
    tip = len(beam["nodes"]) - 1
    print(
        "  StepResult("
        f"converged={static_result.converged}, iterations={static_result.iterations}, "
        f"solve_attempts={static_result.solve_attempts}, "
        f"load_factor={static_result.load_factor:.4f})"
    )
    print(f"  tip displacement u0 = {np.array2string(displacement[tip], precision=6)}")
    print("  u0 = [ux, uy, uz, qw, qx, qy, qz] (quaternion scalar first)")
    print(f"  elapsed: {phase1_time:.3f} s")

    print("\nPhase 2/2: free decay (Model(dynamic=True), u0 = phase-1 displacement, zero load)")
    phase2_start = time.perf_counter()
    times, tip_uz, nonconverged, iterations = free_decay(beam, displacement, steps)
    phase2_time = time.perf_counter() - phase2_start
    analysis = analyse(times, tip_uz)
    print(
        f"  {steps} steps of {DT * 1e3:g} ms -> t_end = {times[-1]:.3f} s; "
        f"non-converged steps: {nonconverged}"
    )
    if iterations:
        print(
            f"  Newton iterations per step: mean {np.mean(iterations):.2f}, "
            f"max {np.max(iterations)}"
        )
    print(f"  elapsed: {phase2_time:.3f} s")
    print("  first samples (t [s], tip uz [m]):")
    for index in range(min(4, len(times))):
        print(f"    t = {times[index]:8.3f}   uz = {tip_uz[index]: .6e}")
    print("  last samples (t [s], tip uz [m]):")
    for index in range(max(0, len(times) - 4), len(times)):
        print(f"    t = {times[index]:8.3f}   uz = {tip_uz[index]: .6e}")

    print("\nAnalysis")
    ratio = analysis["A_end"] / analysis["A0"] if analysis["A0"] else float("inf")
    print(f"  initial amplitude A0 = {analysis['A0']:.6e} m")
    print(
        f"  final amplitude  Aend = {analysis['A_end']:.6e} m "
        f"(Aend/A0 = {ratio:.3f})"
    )
    print(f"  zero crossings: {[round(crossing, 4) for crossing in analysis['crossings']]} s")
    if analysis["period"] is not None:
        print(
            f"  period estimate T = {analysis['period']:.4f} s "
            f"(accepted range {PERIOD_RANGE[0]:g}-{PERIOD_RANGE[1]:g} s)"
        )
        peak_text = f"  first peak A1 = {analysis['A1']:.6e} m at t = {analysis['peak_time']:.3f} s"
        if analysis["delta"] is not None:
            peak_text += f"; delta = ln(A0/A1)/n_cycles = {analysis['delta']:.4f}"
        print(peak_text)
    else:
        print(
            "  note: no zero crossing yet -- the run is shorter than the first half period, "
            "so the period/log-decrement estimate is skipped"
        )

    record(checks, "static preload converged", static_result.converged)
    record(
        checks,
        "free decay converged at every step",
        nonconverged == 0,
        f"{steps - nonconverged}/{steps}",
    )
    record(
        checks,
        "tip displacement is finite",
        bool(np.all(np.isfinite(tip_uz))),
        f"max|uz| = {np.max(np.abs(tip_uz)):.3e} m",
    )
    record(checks, "static preload actually deformed the blade", analysis["A0"] > 0.0)
    record(
        checks,
        "final tip amplitude is smaller than the initial one",
        analysis["A_end"] < analysis["A0"],
        f"Aend/A0 = {ratio:.3f}",
    )
    if analysis["period"] is not None:
        record(
            checks,
            f"period estimate is in {PERIOD_RANGE[0]:g}-{PERIOD_RANGE[1]:g} s",
            PERIOD_RANGE[0] <= analysis["period"] <= PERIOD_RANGE[1],
            f"T = {analysis['period']:.4f} s",
        )
        if analysis["A1"] is None:
            decay_detail = "no peak found"
        else:
            decay_detail = f"A1/A0 = {analysis['A1'] / analysis['A0']:.3f}"
            if analysis["delta"] is not None:
                decay_detail += f", delta = {analysis['delta']:.4f}"
        record(
            checks,
            "first peak amplitude decays (log decrement > 0)",
            analysis["A1"] is not None and analysis["A1"] < analysis["A0"],
            decay_detail,
        )
    else:
        print("  [--] period/log-decrement checks skipped for this short run")

    if args.plot:
        print("\nPlot")
        save_plot(times, tip_uz, analysis, "iea15mw_free_decay.png")

    print()
    passed = all(ok for _, ok in checks)
    print("PASS" if passed else "FAILED")
    return 0 if passed else 1


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Tutorial 2: IEA-15MW blade free decay after a static tip preload."
    )
    source = parser.add_mutually_exclusive_group()
    source.add_argument(
        "--yaml", default=None,
        help="windIO blade deck to read in Python (default: "
        "<repo>/xval/data/iea15mw_blade.yaml)",
    )
    source.add_argument(
        "--data", default=None,
        help="compare against kynema's builder dump instead of the YAML "
        "(default: <repo>/xval/data/iea15mw_beam.tsv)",
    )
    parser.add_argument(
        "--force", type=float, default=DEFAULT_FORCE,
        help=f"static tip force Fz in N (default {DEFAULT_FORCE:g}; "
        "write --force=-200e3 for another negative value)",
    )
    parser.add_argument(
        "--steps", type=int, default=None,
        help=f"free-decay steps (default {DEFAULT_STEPS}, {QUICK_STEPS} with --quick)",
    )
    parser.add_argument(
        "--quick", action="store_true",
        help=f"run {QUICK_STEPS} steps instead of {DEFAULT_STEPS} (no period estimate)",
    )
    parser.add_argument(
        "--plot", action="store_true",
        help="also write iea15mw_free_decay.png (requires matplotlib)",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.force == 0.0:
        print("error: --force must be non-zero", file=sys.stderr)
        print("FAILED")
        return 1
    if args.steps is not None and args.steps < 1:
        print("error: --steps must be at least 1", file=sys.stderr)
        print("FAILED")
        return 1
    try:
        return run(args)
    except ImportError as error:
        # Raised when libgebt.so cannot be found or loaded (see gebt.load_library).
        print(f"error: cannot load libgebt: {error}", file=sys.stderr)
        print("FAILED")
        return 1


if __name__ == "__main__":
    sys.exit(main())
