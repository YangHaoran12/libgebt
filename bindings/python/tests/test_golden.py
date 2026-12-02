"""Numerical acceptance: reproduce ``xval/golden/dynamic_composite.tsv`` through the Python API.

The case is the same one ``tests/capi_single_beam.cpp`` drives through the C ABI: a clamped
straight composite beam, 5 nodes (element_order 4), 5-point Gauss-Legendre over the whole beam
(section_refinement 4), uniform section, transverse tip force 150, dt = 0.005, rho_inf = 0,
max 15 Newton iterations, atol 1e-7, rtol 1e-5, 200 steps.  The acceptance criterion is the
mixed one recorded in the golden header: ``|actual - golden| <= atol + rtol * |golden|``.
"""

from __future__ import annotations

import os
from contextlib import ExitStack
from dataclasses import dataclass, field

import numpy as np
import pytest

import gebt

GOLDEN_COLUMNS = ["ux", "uy", "uz", "qw", "qx", "qy", "qz"]
TIP_FORCE = 150.0
EXPECTED_NODES = 5
EXPECTED_CONSTRAINT_ROWS = 6
EXPECTED_STEPS = 200


@dataclass
class Golden:
    columns: list = field(default_factory=list)
    steps: list = field(default_factory=list)
    values: list = field(default_factory=list)
    rtol: float = 1e-6
    atol: float = 1e-8
    step_gap: int = 1


def _load_golden(path: str) -> Golden:
    """Parse a golden TSV exactly like ``xval/golden.hpp`` (metadata order-independent)."""
    golden = Golden()
    with open(path, encoding="utf-8") as stream:
        for line in stream:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                body = line[1:].strip()
                key, sep, value = body.partition(":")
                if not sep:
                    continue
                key = key.strip()
                value = value.strip()
                if key == "columns":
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


def test_golden_parser_sanity(golden_dir):
    """The parser itself must see the metadata and the 1..200 step sequence the C test checks."""
    golden = _load_golden(os.path.join(golden_dir, "dynamic_composite.tsv"))
    assert golden.columns == GOLDEN_COLUMNS
    assert len(golden.steps) == EXPECTED_STEPS
    assert golden.steps[0] == 1
    assert golden.steps[-1] == EXPECTED_STEPS
    assert golden.step_gap == 1
    assert golden.rtol == 1e-6
    assert golden.atol == 1e-8
    assert all(len(row) == len(GOLDEN_COLUMNS) for row in golden.values)


def test_dynamic_composite_matches_golden(golden_dir, make_model, add_standard_beam):
    golden = _load_golden(os.path.join(golden_dir, "dynamic_composite.tsv"))
    assert golden.columns == GOLDEN_COLUMNS
    assert len(golden.steps) == EXPECTED_STEPS
    rows = dict(zip(golden.steps, golden.values))

    with ExitStack() as stack:
        model = stack.enter_context(make_model())
        assert add_standard_beam(model, element_order=EXPECTED_NODES - 1) == 0
        model.finalize()
        assert model.num_nodes == EXPECTED_NODES
        sim = stack.enter_context(model.system())
        assert sim.num_nodes == EXPECTED_NODES
        assert sim.num_constraint_rows == EXPECTED_CONSTRAINT_ROWS

        sim.set_tip_load([0.0, 0.0, TIP_FORCE, 0.0, 0.0, 0.0])
        out = np.empty(sim.num_nodes, dtype=gebt.NODE_DTYPE)

        worst_abs = 0.0
        worst_ratio = 0.0
        worst_step = 0
        worst_column = ""
        last_step = golden.steps[-1]
        for step in range(1, last_step + 1):
            result = sim.step(strict=True)  # the golden was generated fully converged
            if step not in rows:
                continue  # step_gap > 1: only the recorded steps are compared
            assert result.iterations > 0
            sim.read_node_states(out=out)
            displacement = out[-1]["displacement"]
            want = np.asarray(rows[step], dtype=np.float64)
            # A quaternion and its negation are the same rotation: normalise the sign against the
            # golden, exactly as tests/capi_single_beam.cpp does.
            sign = -1.0 if float(np.dot(displacement[3:7], want[3:7])) < 0.0 else 1.0
            actual = np.concatenate([displacement[0:3], sign * displacement[3:7]])
            difference = np.abs(actual - want)
            tolerance = golden.atol + golden.rtol * np.abs(want)
            ratios = difference / tolerance
            index = int(np.argmax(ratios))
            if ratios[index] > worst_ratio:
                worst_ratio = float(ratios[index])
                worst_step = step
                worst_column = golden.columns[index]
            worst_abs = max(worst_abs, float(np.max(difference)))
            assert np.all(difference <= tolerance), (
                f"step {step}: {golden.columns[index]} differs by {difference[index]:.3e} "
                f"> tol {tolerance[index]:.3e}"
            )

        print(
            f"\ndynamic_composite golden: {len(golden.steps)} steps x "
            f"{len(golden.columns)} columns, atol={golden.atol:g} rtol={golden.rtol:g}"
        )
        print(
            f"  worst |d| = {worst_abs:.3e}, worst ratio-to-tol = {worst_ratio:.3f} "
            f"at step {worst_step} ({worst_column})"
        )
        assert worst_ratio < 1.0
        assert worst_abs <= 1e-8  # measured ~5.3e-10 on the reference case
        assert sim.time_step_index == last_step
        assert sim.time == pytest.approx(last_step * 0.005, abs=1e-12)
