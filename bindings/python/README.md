# gebt — Python API for libgebt

ctypes binding over the C ABI in [`include/gebt/gebt_c.h`](../../include/gebt/gebt_c.h).
Pure Python; the only runtime dependency is **numpy** (data exchange: structured node arrays and
zero-copy load buffers). There is no build step and no pybind11/cffi.

## Setup

The package needs two things: the compiled shared library and `bindings/python` on
`PYTHONPATH`.

```sh
# 1) build the shared library (from the repository root)
cmake -S . -B build -DBUILD_SHARED_LIBS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

# 2) point the loader at it (all three settings are optional)
export GEBT_LIB=$PWD/build/libgebt.so
export PYTHONPATH=$PWD/bindings/python
python3 -c "import gebt; print(hex(gebt.abi_version()))"   # -> 0x10000
```

`import gebt` does **not** load the library; it is loaded on the first `gebt.abi_version()`
call or `gebt.Model(...)` creation. The loader searches, in order:

1. `GEBT_LIB` (if set it is authoritative — a wrong path raises `ImportError` instead of
   silently loading a stale build);
2. the package's bundled `gebt/_libs/libgebt.so` (used by the future wheel);
3. `<repo>/build/libgebt.so`, found by walking up from the package directory (development tree);
4. `ctypes.util.find_library("gebt")` (installed library).

If none is found, `ImportError` explains how to build and point `GEBT_LIB` at the result. An
ABI major-version mismatch (or a `.so` without the `gebt_*` symbols) is also an `ImportError`.

## Minimal example

```python
import numpy as np
import gebt

mass = np.diag([8.538e-2, 8.538e-2, 8.538e-2, 1.4433e-2, 0.4097e-2, 1.0336e-2])
stiffness = np.diag([1368.17e3, 88.56e3, 38.78e3, 16.96e3, 59.12e3, 141.47e3])

model = gebt.Model(dynamic=True, dt=0.005, rho_inf=0.0, atol=1e-7, rtol=1e-5, max_iter=15)
model.add_beam(
    element_order=4,                                    # p + 1 == 5 nodes
    quadrature="gauss-legendre", style="whole-beam", section_refinement=4,
    ref_axis=[(0.0, (0.0, 0.0, 0.0)), (1.0, (10.0, 0.0, 0.0))],   # (s, (x, y, z)), s in [0, 1]
    sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],   # (6, 6) or 36 row-major float64
    damping=np.zeros(6),
    root="fixed",                                       # "fixed" | "free" | ("prescribed", u7)
)
model.finalize()

with gebt.Simulation(model) as sim:          # or: sim = model.system()
    sim.set_tip_load([0.0, 0.0, 150.0, 0.0, 0.0, 0.0])
    states = sim.node_states()               # (N,) structured array, 264 B per record
    for _ in range(3):
        result = sim.step()                  # StepResult; non-convergence does not raise
    tip = sim.node_states()[-1]
    print(result.converged, tip["displacement"][:3])
```

## API overview

| object | what it is |
|---|---|
| `gebt.Model` | geometry/topology/constraint **definitions** (`gebt_model`). `add_beam(**kw)` returns the body index, `add_constraint(...)` the constraint id; `finalize()` freezes it. |
| `gebt.System` | one simulation (`gebt_system`), a deep snapshot of a finalized model. Many per model, independent. |
| `gebt.Simulation` | convenience shell: one model + one system, context manager. `close()` releases only its own system. |
| `gebt.SolutionParams` | `gebt_params` as a dataclass (`dynamic`, `dt`, `rho_inf`, `atol`, `rtol`, `max_iter`, `static_load_retries`, `gravity`); `Model(...)` also takes the fields as keyword arguments. |
| `gebt.StepResult` | `converged`, `iterations`, `solve_attempts`, `load_factor`, `linear_solve_failed`, `errors` (with `step(capture_errors=True)`). |
| constraints | `gebt.Fixed(node)`, `gebt.Prescribed(node, u=(3,), q=(4,) wxyz)`, `gebt.RigidJoint(node_a, node_b)`, `gebt.RevoluteJoint(node_a, node_b, axis=(0, 0, 1))`. |
| `gebt.NODE_DTYPE` | numpy structured dtype of one node record (`id`, `position[7]`, `displacement[7]`, `velocity[6]`, `acceleration[6]`, `loads[6]`; 264 B, `align=True`). `gebt.NODE_COLUMNS == 32`. |

`System` methods: `step(strict=False, capture_errors=False)`, `set_node_load(node, loads6)`,
`add_node_load`, `set_node_loads((N,6))`, `add_node_loads`, `clear_loads`,
`set_tip_load(loads6)`, `set_prescribed(constraint_id, u=None, q=None)`,
`prescribed_pose(constraint_id)`, `read_node_states(out=None)`, `node_states()`,
`constraint_loads()`, `save()`, `restore()`, plus `num_nodes`, `num_constraint_rows`, `time`,
`time_step_index`, `close()` and `with`.

Load conventions: global frame `[Fx, Fy, Fz, Mx, My, Mz]`, positive pulls towards `+component`;
`set_*` **assigns**, `add_*` accumulates. Quaternions are `[w, x, y, z]` (scalar first);
6x6 matrices are 36 doubles, **row major**; section order is
`[axial, shear1, shear2, bend1, bend2, torsion]`; `s` is parametric in `[0, 1]`.

### Prescribed motion (`System.set_prescribed`)

A `gebt.Prescribed` constraint can be driven between steps (e.g. a rotating hub). The C ABI's
`gebt_system_set_prescribed` always takes a complete `[u3, q4]` pose, so `System` caches the last
commanded pose per constraint — initially the `u`/`q` the `Prescribed` descriptor was added with
— and only replaces the components you pass:

```python
model = gebt.Model(dynamic=True, dt=0.01, rho_inf=0.9)
model.add_beam(..., root="free")
cid = model.add_constraint(gebt.Prescribed(0))   # node 0: u = 0, q = identity
model.finalize()
sim = model.system()
for step in range(1, 11):
    angle = 0.1 * 0.01 * step
    sim.set_prescribed(cid, q=[np.cos(angle / 2), 0, 0, np.sin(angle / 2)])  # u unchanged
    sim.set_prescribed(cid, u=[-1e-6, 2e-3, 0.0])                           # q unchanged
    sim.set_prescribed(cid, [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0])            # full pose shorthand
    sim.step()
```

`constraint_id` is the **model-level** id returned by `Model.add_constraint` (add order); a
non-`Prescribed` id raises `GebtRangeError` (an `IndexError`/`ValueError`). `q` is normalised
before it reaches C, as the C side does. `sim.prescribed_pose(cid)` reads the cached pose, and
the cache follows `save()`/`restore()` (the C save slot includes the prescribed values).

### Body / node numbering (`Model`)

ABI v1 has no body→node map (only `Model.num_nodes`), but the numbering follows from add order:
a beam added with `element_order = p` contributes `p + 1` nodes. `Model` reconstructs it in pure
Python, which is what the joint examples use to place constraints on beam ends:

```python
model.body_node_range(body)      # (start, stop), e.g. (0, 5) for element_order = 4
model.body_nodes(body)           # [0, 1, 2, 3, 4]
model.root_node(body)            # 0
model.tip_node(body)             # 4
model.num_bodies                 # number of beams added so far
```

These are Python bookkeeping over the descriptor list (no extra C ABI); the ids are the ones the
finalized model and every `System` use.

## Notes and limitations (ABI v1)

- **Handles are not thread safe** (each owns a mutable `last_error` slot and the solver state is
  unsynchronised): use one handle per thread. Distinct systems created from one model are
  independent and may be stepped concurrently.
- **`set_tip_load` means "last node"**: ABI v1 has no body/tip query. For a multi-beam model use
  `model.tip_node(body)` (see above) and `set_node_load`.
- **Non-convergence is not an exception**: check `StepResult.converged` (or pass
  `strict=True` to raise `gebt.NotConverged`, which carries `.result`).
- Errors are `GebtError` subclasses that are also the matching builtin exceptions, e.g.
  `GebtRangeError(IndexError, ValueError)`, `GebtStateError(RuntimeError)`, and the C-side
  `last_error` text is included in `str(error)`.
- `read_node_states(out=...)` requires a one-dimensional, C-contiguous `NODE_DTYPE` array with at
  least `num_nodes` records; a smaller buffer raises `gebt.GebtSizeError`, a wrong dtype/shape
  raises `ValueError`. `set_node_loads((N,6))` passes the array to C by pointer (no copy when it
  is already C-contiguous float64).
- `add_node_loads` loops over nodes: the C ABI has no bulk-accumulate entry point.

## Tests

```sh
# from the repository root
GEBT_LIB=$PWD/build/libgebt.so PYTHONPATH=$PWD/bindings/python \
    python3 -m pytest bindings/python/tests -q
```

`tests/conftest.py` puts `bindings/python` on `sys.path` and defaults `GEBT_LIB` to
`build/libgebt.so`, so from a checkout the explicit `GEBT_LIB`/`PYTHONPATH` above are optional.
The suite covers the C ABI contract (`test_contract.py`: ABI version and layout, error mapping,
model freeze, buffer/index rules, non-convergence, independent systems, save/restore, lifetime,
the four constraint kinds), the `dynamic_composite` cross-validation golden
(`test_golden.py`: 200 steps, `|Δ| ≤ atol + rtol·|golden|`, measured worst ≈ 5.3e-10) and the
README example (`test_readme_example.py`).

`test_mirror_static.py` and `test_mirror_dynamic.py` mirror the C++ acceptance tests through the
Python API: `mirror_static.py` / `mirror_dynamic.py` hold the case builders and expose a `CASES`
dict keyed by ctest name (the shared `mirror_common.CaseRun` contract), so a parity harness can
pair them with the C++ side. `test_mirror_dynamic.py` additionally covers `System.set_prescribed`
and the `Model` body/node numbering, and records the multi-body cases the ABI cannot express in
`mirror_dynamic.SKIPPED` with the concrete reason.

## Cross-language parity

`tests/test_parity.py` checks that the **same case produces the same final state** through the C++
public API and through this Python package. The C++ end is `tests/state_dump.cpp`
(executable `gebt_state_dump`), which rebuilds each case through the `gebt::api` facade
(`InterfaceBuilder` / `BeamBuilder` / `BeamInterface` -- the same facade the C ABI calls), not the
low-level `gebt::Model` API the `tests/*.cpp` drivers use, and prints the final node states in
exactly the `mirror_common.CaseRun.to_text()` format the Python mirrors report.

Build the dump once (it is deliberately **not** a ctest, so `ctest` stays at 36 tests):

```sh
cmake -S . -B build      # only needed for a fresh checkout
cmake --build build -j   # builds build/gebt_state_dump
./build/gebt_state_dump --list
```

Run the parity test:

```sh
GEBT_LIB=$PWD/build/libgebt.so PYTHONPATH=$PWD/bindings/python \
    python3 -m pytest bindings/python/tests/test_parity.py -q
```

The executable is taken from `$GEBT_STATE_DUMP` when set, otherwise from
`<repo>/build/gebt_state_dump`; when it is not there the parity tests skip with the build command
(so the rest of the Python suite still runs). Every case in `mirror_static.CASES` +
`mirror_dynamic.CASES` (minus `mirror_dynamic.SKIPPED`, which has no Python mirror construction at
all) is compared: `steps`, `dt` and the node count must match, and every component of the
`[ux, uy, uz, qw, qx, qy, qz]` state must satisfy `|python - cpp| <= 1e-11 + 1e-9*|cpp|`. On this
checkout all 12 cases agree to exactly `0.0` (both ends end up in the same compiled facade); the
tolerance is the harness contract for a Python side built differently, e.g. from another commit.

Each run rewrites [`tests/PARITY.md`](tests/PARITY.md) with the per-case table (nodes, steps, worst
absolute/relative difference, tolerance, status), the skip list and the construction notes. The
joint cases (`two_beam_joint`, `bearing_chain`, `hub_multi_blade`, `revolute_joint`, `xval_massless`)
use the same zero-mass "ghost beam" on both sides to materialise the massless nodes ABI v1 cannot
create directly, and drop those inert rows from the compared state; `static_load_bisection`
compares part 1 (the full-load rollup), matching the `CaseRun` semantics documented in
`mirror_static.py`.
