"""Shared contract for the Python mirrors of the C++ tests.

Each mirror module (``mirror_static.py``, ``mirror_dynamic.py``) exposes a
``CASES`` mapping from the *C++/ctest case name* to a zero-argument callable
that builds and runs the same physical case through the public Python API and
returns a :class:`CaseRun`.

The C++ side of the parity check (``tests/state_dump.cpp``) prints exactly the
same fields for the same case names, so ``test_parity.py`` can compare the two
ends without any case-specific glue.

State convention: ``states`` is an ``(n_nodes, 7)`` float64 array holding the
final accepted state of every node as ``[ux, uy, uz, qw, qx, qy, qz]`` — the
displacement part of ``gebt_node_data.displacement``.  For static cases this is
the converged configuration of the last solve, ``steps`` is the number of
solve calls and ``dt`` is 0.0.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class CaseRun:
    """One case executed through the Python API, in the C++ dump format."""

    name: str
    steps: int
    dt: float
    states: np.ndarray  # (n_nodes, 7) = [ux, uy, uz, qw, qx, qy, qz]

    def __post_init__(self) -> None:
        self.states = np.ascontiguousarray(self.states, dtype=np.float64)
        if self.states.ndim != 2 or self.states.shape[1] != 7:
            raise ValueError(f"{self.name}: states must be (n_nodes, 7), got {self.states.shape}")

    @property
    def n_nodes(self) -> int:
        return int(self.states.shape[0])

    def tip(self) -> np.ndarray:
        return self.states[-1]

    def to_text(self) -> str:
        """Render the same text format as tests/state_dump.cpp."""
        lines = [f"case {self.name}", f"steps {self.steps}", f"dt {self.dt!r}",
                 f"nodes {self.n_nodes}"]
        for row in self.states:
            lines.append(" ".join(f"{value!r}" for value in row))
        return "\n".join(lines) + "\n"


def parse_dump(text: str) -> CaseRun:
    """Parse the output of tests/state_dump.cpp into a CaseRun."""
    lines = [line for line in text.splitlines() if line.strip()]
    if len(lines) < 4:
        raise ValueError("dump is too short")
    header = {}
    for line in lines[:4]:
        key, _, value = line.partition(" ")
        header[key] = value
    if "case" not in header or "steps" not in header or "dt" not in header or "nodes" not in header:
        raise ValueError(f"malformed dump header: {lines[:4]}")
    n_nodes = int(header["nodes"])
    rows = []
    for line in lines[4:4 + n_nodes]:
        rows.append([float(value) for value in line.split()])
    if len(rows) != n_nodes:
        raise ValueError(f"expected {n_nodes} state rows, got {len(rows)}")
    return CaseRun(name=header["case"], steps=int(header["steps"]),
                   dt=float(header["dt"]), states=np.asarray(rows, dtype=np.float64))
