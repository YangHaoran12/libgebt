# gebt — Python API for libgebt

ctypes binding over the C ABI in [`include/gebt/gebt_c.h`](../../include/gebt/gebt_c.h)
(currently **C ABI v1.3**, `GEBT_ABI_VERSION == 0x00010003`).
Pure Python; the required runtime dependency is **numpy** (data exchange: structured node arrays
and zero-copy load buffers). **PyYAML** is an optional dependency of the windIO reader
(`gebt.read_windio_blade_yaml`, `pip install pyyaml`); nothing else is needed. There is no build
step and no pybind11/cffi.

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
python3 -c "import gebt; print(hex(gebt.abi_version()))"   # -> 0x10003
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

## Tutorials

Two runnable, self-checking tutorials in [`examples/`](examples/README.md) walk through the API
end to end; each prints its measured numbers and ends with a single `PASS` / `FAILED` line, and
both are run by [`tests/test_examples.py`](tests/test_examples.py) in `--quick` mode:

| script | what it shows |
|---|---|
| [`examples/cantilever_static.py`](examples/cantilever_static.py) | `Model` -> `finalize()` -> `system()` -> `set_tip_load` -> `step()` on a clamped cantilever, verified against Euler-Bernoulli `F L^3 / (3 E I)` (one static step, < 2 % error). |
| [`examples/iea15mw_free_decay.py`](examples/iea15mw_free_decay.py) | the IEA-15MW blade read from windIO YAML with `read_windio_blade_yaml`: explicit geometry (`nodes=`/`sections=`/`quadrature=`), a static preload used as the initial displacement, then free decay with a period and log-decrement estimate (`--data` runs the kynema TSV dump instead; `--plot` optional). |

```sh
GEBT_LIB=$PWD/build/libgebt.so PYTHONPATH=$PWD/bindings/python \
    python3 bindings/python/examples/cantilever_static.py --quick
GEBT_LIB=$PWD/build/libgebt.so PYTHONPATH=$PWD/bindings/python \
    python3 bindings/python/examples/iea15mw_free_decay.py --quick
```

Options (`--quick`, `--length`/`--force`, `--steps`, `--yaml`, `--data`, `--plot`), expected
output and dependencies (numpy; PyYAML for the YAML tutorial; matplotlib only for `--plot`) are
documented in [`examples/README.md`](examples/README.md).

## API overview

| object | what it is |
|---|---|
| `gebt.Model` | geometry/topology/constraint **definitions** (`gebt_model`). `add_beam(**kw)` returns the body index, `add_node(**kw)` the final node id, `add_constraint(...)` the constraint id; `add_mass_element(...)`/`add_spring_element(...)` return the model for chaining; `finalize()` freezes it. |
| `gebt.System` | one simulation (`gebt_system`), a deep snapshot of a finalized model. Many per model, independent. |
| `gebt.Simulation` | convenience shell: one model + one system, context manager. `close()` releases only its own system. |
| `gebt.SolutionParams` | `gebt_params` as a dataclass (`dynamic`, `dt`, `rho_inf`, `atol`, `rtol`, `max_iter`, `static_load_retries`, `gravity`); `Model(...)` also takes the fields as keyword arguments. |
| `gebt.StepResult` | `converged`, `iterations`, `solve_attempts`, `load_factor`, `linear_solve_failed`, `errors` (with `step(capture_errors=True)`). |
| constraints | `gebt.Fixed(node)`, `gebt.Prescribed(node, u=(3,), q=(4,) wxyz)`, `gebt.RigidJoint(node_a, node_b)`, `gebt.RevoluteJoint(node_a, node_b, axis=(0, 0, 1))`, `gebt.RotationControl(node_a, node_b, axis=(0, 0, 1), control=0.0)`, `gebt.SphericalJoint(node_a, node_b)` (v1.2, 3 rows), `gebt.RevoluteJointTorque(node_a, node_b, axis=(0, 0, 1), torque=0.0)` (v1.2, 5 rows + torque). |
| `gebt.NODE_DTYPE` | numpy structured dtype of one node record (`id`, `position[7]`, `displacement[7]`, `velocity[6]`, `acceleration[6]`, `loads[6]`; 264 B, `align=True`). `gebt.NODE_COLUMNS == 32`. |
| `gebt.read_windio_blade_yaml` | windIO YAML reader (also `gebt.io.read_windio_blade_yaml`): reads `components.blade.outer_shape_bem.{reference_axis,twist}` and `...elastic_properties_mb.six_x_six.{stiff_matrix,inertia_matrix}` from a deck and returns `nodes`/`sections`/`quadrature`/`mu` in exactly the shape `add_beam` takes (11 nodes, 20 sections/quadrature points by default). Needs PyYAML. A deck translator lives *here*, in Python; the library never parses a deck (see "Explicit geometry (YAML in Python)"). |
| `gebt.read_iea15mw_beam_tsv` | reader for the regression dump `xval/data/iea15mw_beam.tsv` (also `gebt.io.read_iea15mw_beam_tsv`): the same dict shape, the FINAL kynema discretisation (11 nodes / 50 sections / 50 quadrature points). |
| `gebt.CONSTRAINT_KINDS` | `gebt_constraint.kind` by name: `fixed=0`, `prescribed=1`, `rigid_joint=2`, `revolute_joint=3`, `rotation_control=4`, `spherical_joint=5`, `revolute_joint_torque=6` (`CONSTRAINT_KIND_NAMES` is the inverse). |

`System` methods: `step(strict=False, capture_errors=False)`, `set_node_load(node, loads6)`,
`add_node_load`, `set_node_loads((N,6))`, `add_node_loads`, `clear_loads`,
`set_tip_load(loads6)`, `set_node_velocity(node, v6)`, `set_node_acceleration(node, vd6)`
(v1.2), `set_prescribed(constraint_id, u=None, q=None)`, `prescribed_pose(constraint_id)`,
`set_constraint_control(constraint_id, value)`, `read_node_states(out=None)`, `node_states()`,
`constraint_loads()`, `structural_matrices()` (v1.2), `save()`, `restore()`, plus `num_nodes`,
`num_constraint_rows`, `num_system_dofs` (v1.2), `time`, `time_step_index`, `close()` and `with`.

`Model` methods: `add_beam(**kw)` (v1.3 also `nodes=...`/`quadrature=[(xi, w), ...]` for explicit geometry), `add_node(**kw)`, `add_mass_element(node, mass)`,
`add_spring_element(node0, node1, stiffness, undeformed_length)`, `add_constraint(descriptor)`,
`finalize()`, `system()`, `clone()`, `close()`, plus `num_nodes`, `num_bodies`,
`num_standalone_nodes`, `standalone_nodes`, `body_node_range(body)`, `body_nodes(body)`,
`root_node(body)`, `tip_node(body)`, `params`, `finalized` and `with`.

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

### ABI v1.1 additions

v1.1 only appends to the v1.0 surface (no Python call changes shape; `add_beam` defaults are
unchanged, so existing code keeps its numerics).

**Standalone nodes.** `Model.add_node(*, x0=(0,0,0,1,0,0,0), u0=..., v0=(0,)*6, vd0=(0,)*6)`
appends a node that belongs to no beam and returns its **final global id**. Standalone nodes are
numbered `0 .. n-1` first (in `add_node` order) and every beam node follows, whatever order the
calls are made in. The motion is stored verbatim (`x0` reference pose, `u0` initial displacement +
rotation, `v0`/`vd0` initial velocity/acceleration). A model may consist of standalone nodes
alone.

**Point masses and springs.** `Model.add_mass_element(node, mass)` attaches a 6x6 material-frame
mass matrix (`(6,6)` or 36 row-major floats, same order as `gebt_section.mass`);
`Model.add_spring_element(node0, node1, stiffness, undeformed_length)` attaches an axial spring
whose force is `k * (l0/l - 1) * (x1 - x0 + u1 - u0)` (natural length, not slack). Both return the
model so they chain. Node ids are not checked at the add call: an out-of-range id makes
`finalize()` raise `GebtRangeError` (C `-2`) and a spring from a node to itself makes it raise
`GebtInvalidArgumentError` (C `-1`), because beam nodes are only numbered by the finalize pass.

**`RotationControl` (constraint kind 4).** `gebt.RotationControl(node_a, node_b, axis=(0, 0, 1),
control=0.0, derive_offset=True)` is a 6-row joint like `RigidJoint` whose relative rotation about
`axis` is driven to `control` radians. `control` is the **initial** commanded angle; at run time
drive it with `System.set_constraint_control(constraint_id, value)` (also on `Simulation`). The
angle is an **external input**, not solver state: `save()`/`restore()` does not roll it back — the
last value written stays in force and the next step obeys it. An unknown id, or an id naming
another constraint kind, raises `GebtRangeError` (an `IndexError`/`ValueError`), matching the C
layer's `GEBT_OUT_OF_RANGE`.

**Initial-condition flag.** `Model.add_beam(..., root_velocity_sets_acceleration=True)` maps to
the v1.1 `gebt_beam_input` tail field. `True` (the default) keeps the v1.0 rigid-body field:
`v0 = root_velocity + w x r` and `vd0 = root_acceleration + alpha x r + w x (w x r)` (centripetal
term included). `False` selects velocity-only: the velocity field is unchanged, but
`vd0 = root_acceleration + alpha x r`, so a zero root acceleration starts every node's
acceleration at exactly zero.

```python
import numpy as np
import gebt

# A 1 m spring-mass: standalone support + mass node, a point mass and an axial spring.
model = gebt.Model(dynamic=True, dt=1e-3, rho_inf=0.5, gravity=(0.0, 0.0, -9.81))
support = model.add_node()                                                  # id 0
mass_node = model.add_node(x0=(0.0, 0.0, -1.0, 1.0, 0.0, 0.0, 0.0))         # id 1
model.add_mass_element(mass_node, np.diag([2, 2, 2, 0.5, 0.5, 0.5]))
model.add_spring_element(support, mass_node, stiffness=50.0, undeformed_length=1.0)
model.add_constraint(gebt.Fixed(support))
model.finalize()
sim = model.system()
for _ in range(20):
    sim.step()
print(sim.node_states()[mass_node]["displacement"][:3])

# An initial root spin: False = velocity-only, no centripetal initial acceleration.
beam = gebt.Model(dynamic=True, dt=1e-3)
body = beam.add_beam(
    element_order=4, ref_axis=[(0.0, (0.0, 0.0, 0.0)), (1.0, (10.0, 0.0, 0.0))],
    sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)], root="free",
    root_velocity=[0.0, 0.0, 0.0, 0.0, 0.0, 2.0],      # wz = 2 rad/s
    root_velocity_sets_acceleration=False,             # vd0 == 0 when the root acceleration is 0
)
```

### ABI v1.2 additions

v1.2 also only appends to the v1.1 surface: existing calls keep their shape and defaults, and
`add_beam` without `twist=` behaves exactly as before.

**Reference twist.** `Model.add_beam(..., twist=[(s, angle), ...])` maps to the v1.2
`gebt_beam_input` tail arrays (`ref_twist_s` @360, `ref_twist` @368, `n_twist` @376). `s` is a
parametric station in `[0, 1]`, `angle` the twist in radians about the material 1-axis (the beam
tangent); the distribution is piecewise linear between stations and the usual complete one is
`[(0.0, angle), (1.0, angle)]`. The library rotates the **section matrices** (`M_star`, `C_star`)
by `R C R^T` at every refined section, so a twist changes the bending/torsion response without
touching any node's reference orientation -- do **not** pre-rotate the section matrices. Stations
are validated at `finalize()` (outside `[0, 1]`, or not strictly ascending ->
`GebtInvalidArgumentError`, a `ValueError`), exactly like the reference-axis keypoints, so a bad
distribution does not fail at `add_beam` but at `finalize()`.

```python
model.add_beam(
    element_order=5, ..., root="fixed",
    twist=[(0.0, np.pi / 2), (1.0, np.pi / 2)],   # uniform 90 deg about the beam tangent
)
```

**`SphericalJoint` (constraint kind 5).** `gebt.SphericalJoint(node_a, node_b)` is a 3-row ball
joint: it keeps the two node **positions** together and leaves all three rotations free.
`node_a` is the base and `node_b` the target; the reference difference is always derived from the
geometry, and `axis`/`offset`/`prescribed_*`/`derive_offset` are ignored by C (the Python
descriptor does not even expose them). It adds exactly 3 constraint rows.

**`RevoluteJointTorque` (constraint kind 6).** `gebt.RevoluteJointTorque(node_a, node_b,
axis=(0, 0, 1), torque=0.0, derive_offset=True, offset=(0, 0, 0))` is a 5-row hinge like
`RevoluteJoint` plus an applied torque about `axis`, written into the target node's rotational
residual. `torque` (N m) is the **initial** value stored in the descriptor's `control` slot; drive
it between steps with `System.set_constraint_control(constraint_id, torque)` (the setter now
accepts kinds 4 and 6; a plain `RevoluteJoint`, a `SphericalJoint` and every other kind still
raise `GebtRangeError`). Like the RotationControl angle it is an external input, not solver state:
`save()`/`restore()` does not roll it back and the next step obeys the last value written.

```python
torque_id = model.add_constraint(
    gebt.RevoluteJointTorque(base, root, axis=(0.0, 0.0, 1.0), torque=0.0)
)
model.finalize()
sim = model.system()
for step in range(1, 6):
    sim.set_constraint_control(torque_id, 40.0 * step)   # N m about +z
    sim.step()
```

**Structural matrices.** `System.num_system_dofs` (`gebt_system_matrix_dimension`) is
`6 * num_nodes` -- the structural block dimension, **not** the solver size (the constraint rows of
`num_constraint_rows` are assembled in a separate block and excluded). `System.structural_matrices()`
returns `(M, K, C)`: three dense `(n, n)` row-major float64 `numpy.ndarray`s (the C ABI's two-stage
dimension query is done internally). They are the structural mass/stiffness/damping operator of the
beam elements plus point masses and springs at the **current** state:

* constraint rows/columns are **not** included and **no elimination** is performed -- a
  constrained node keeps its rows/columns; apply your own boundary conditions for the reduced
  operator;
* `K` is the tangent at the current state (geometric/initial-stress terms included); call before
  stepping for the reference-configuration tangent;
* `C` is the stiffness-proportional damping `diag(mu)*C`-like operator and is zero when every
  `mu` is zero;
* the shape is independent of the constraint count (a 5-node beam is `30 x 30` whether it has 6
  or 23 constraint rows).

```python
mass, stiffness, damping = sim.structural_matrices()
assert mass.shape == (sim.num_system_dofs, sim.num_system_dofs) == (30, 30)
eigvals, eigvecs = np.linalg.eigh(stiffness, mass)   # generalised modes (K v = lambda M v)
```

**Per-node initial velocity/acceleration.** `System.set_node_velocity(node, v6)` and
`System.set_node_acceleration(node, vd6)` (`gebt_system_set_node_velocity` /
`gebt_system_set_node_acceleration`) overwrite the solver **state** of one node with a global-frame
6-vector `[vx, vy, vz, wx, wy, wz]` / `[ax, ay, az, alpha_x, alpha_y, alpha_z]`. They are meant for
initial conditions the rigid-body root field cannot express (e.g. the first eigenvector of
`K v = lambda M v`), i.e. call them after `system()` and before the first `step()`; since they edit
the state, `save()`/`restore()` covers them and calling them after a step changes the next step's
starting point. The values are visible immediately through `node_states()`, and an out-of-range
node raises `GebtRangeError` (an `IndexError`).

```python
sim = model.system()
mass, stiffness, damping = sim.structural_matrices()
_, eigvecs = np.linalg.eigh(stiffness, mass)
mode = eigvecs[:, 0] * 1e-3                         # scale to a 1e-3 amplitude
for node in range(sim.num_nodes):
    sim.set_node_velocity(node, mode[6 * node: 6 * node + 6])
sim.step()
```

These four capabilities are exactly the building blocks behind the four C++ cases that used to be
`mirror_dynamic.SKIPPED` entries, and they are now wired into the mirrors:
`xval_generator_torque` (kind 6), `xval_heavy_top` / `xval_heavy_top_regression`
(`SphericalJoint` + `add_mass_element`), and `xval_beam_damping` (`structural_matrices()` +
`set_node_velocity`).

### Explicit geometry (YAML in Python) -- ABI v1.3 additions

v1.3 appends four fields to `gebt_beam_input` (384 -> **416 B**): `nodes` (@384), `n_nodes` (@392),
`quadrature` (@400), `n_quadrature` (@408), plus the 16 B value type
`gebt_quadrature_point {xi, weight}`. `n_nodes >= 2` switches that beam body to **explicit
geometry**: the caller hands over the FINAL discretisation and the library uses it verbatim -- no
reference-axis fit, no root placement, no section refinement, no GL/GLL generator.
`n_nodes == 0` keeps the fitted path exactly as before, so every existing call is unchanged.

**Who translates a YAML deck?** Not the library -- it deliberately has no parser for windIO,
OpenFAST or any other input format. The translation from a deck to the flat arrays (nodes, 6x6
sections, `(xi, weight)` points, `mu`) belongs to the caller: a Python script, a preprocessor, or
the package's own `gebt.io` readers. That keeps "input-format adaptation" and "interface
numerics" separate: the interface takes 36-value matrices and explicit quadrature, the adapter
knows the YAML key layout. `read_windio_blade_yaml` is the user-facing one (it reads a windIO
deck with PyYAML and builds a tutorial-grade discretisation of it). `read_iea15mw_beam_tsv` is
the regression one: the geometry kynema-fmb's `BeamBuilder` produced from the IEA-15MW windIO
deck, dumped once by `xval/kynema/gen_iea15mw.cpp` and read by both the C++ cross-validation
test and its Python mirror.

**`Model.add_beam(nodes=..., quadrature=...)`.** The explicit path takes:

```python
model.add_beam(
    nodes=[
        # (s, x0_7) or (s, x0_7, u0_7), (s, x0_7, u0_7, v0_6), (s, x0_7, u0_7, v0_6, vd0_6)
        (0.0, (0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0)),
        (0.5, (5.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0)),
        (1.0, (10.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0)),
    ],
    quadrature=[(-0.5773502691896257, 1.0), (0.5773502691896257, 1.0)],  # (xi, weight), xi in [-1,1]
    sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],           # used AS GIVEN
    damping=np.zeros(6),
    root="fixed",                          # still applies: PrescribedBC at the FIRST node
)
```

* `nodes` -- one item per node. `s` is the node's element parameter coordinate in `[0, 1]`
  (`xi = 2 s - 1`) and must be non-decreasing; `x0_7 = [x, y, z, qw, qx, qy, qz]` is the GLOBAL
  reference pose; `u0_7` (default identity), `v0_6`/`vd0_6` (default zero) are the node's own
  initial motion. Because the nodes already sit in global coordinates, `root_position`,
  `root_velocity` and `root_acceleration` are ignored on this path.
* `quadrature` -- the `(xi, weight)` points, used verbatim in the given order (no generator, no
  reordering). At least one point; every `xi` in `[-1, 1]`. (The same keyword keeps its old
  meaning on the fitted path: the rule name/code.)
* `sections` -- required, and used with **no refinement and no interpolation**: they are already
  the final material-frame matrices. A reference twist (`twist=`) still rotates each supplied
  matrix at its own `s`, because the twist belongs to the section frame.
* `element_order`, `ref_axis`, `style`, `section_refinement` are ignored on this path -- pass
  nothing (the wrapper leaves them zero/NULL).
* Python-side checks are deliberately limited to cheap shape/domain checks with clear messages
  (item length, 7/6-component vectors, `s` non-decreasing, at least two nodes, `xi in [-1, 1]`);
  the value validation the facade owns (NaN/Inf, section/twist station ranges) still surfaces from
  `finalize()` as `GebtInvalidArgumentError` (a `ValueError`). Passing `quadrature=` points with
  `nodes=None` is a self-inconsistent descriptor: the wrapper forwards it and the library's
  `-1` surfaces as `GebtInvalidArgumentError` (a `ValueError`).

`Model.body_node_range` bookkeeping follows the explicit node count, so constraints/loads on body
`b` still work: body `b` owns exactly the nodes you passed, in the order you passed them.

#### Example: windIO deck -> explicit geometry (user input)

```python
import gebt

beam = gebt.read_windio_blade_yaml("xval/data/iea15mw_blade.yaml")   # needs PyYAML
print(beam["n_nodes"], beam["n_sections"], beam["n_quad"])           # 11 20 20
model = gebt.Model(dynamic=False, dt=1.0, rho_inf=1.0)
body = model.add_beam(nodes=beam["nodes"], sections=beam["sections"],
                      quadrature=beam["quadrature"], damping=beam["mu"], root="fixed")
model.finalize()
```

The returned dict has the same shape as the TSV reader's (`nodes` as `(s, x0_7)`, `sections` as
`(s, M6, C6)` in the material frame, `quadrature` as `(xi, weight)` with weights summing to 2,
`mu`, the counts and a `meta` block). The deck's span axis is +z; the reader re-expresses the
geometry and the 6x6 sections in libgebt's beam frame (reference axis on +x) and applies the
NEGATED reference twist about local 1, so the section matrices agree to round-off with the
`iea15mw_beam.tsv` dump at equal `s`. The discretisation, however, is the reader's own
(cosine-spaced nodes, 2-point Gauss-Legendre per segment) -- a tutorial-grade model, not a
mirror of kynema's fit.

#### Example: IEA-15MW blade from a structured dump

```python
import numpy as np
import gebt

beam = gebt.read_iea15mw_beam_tsv("xval/data/iea15mw_beam.tsv")   # or gebt.io.read_iea15mw_beam_tsv
model = gebt.Model(dynamic=True, dt=1e-3, rho_inf=0.4, atol=1e-10, rtol=1e-8, max_iter=20)
body = model.add_beam(
    nodes=beam["nodes"],              # 11 nodes with their element coordinate s
    sections=beam["sections"],        # 50 refined, already twist-rotated 6x6 sections
    quadrature=beam["quadrature"],    # 50 (xi, weight) points
    damping=beam["mu"],               # mu = 0 here
    root="prescribed",                # identity enforced root displacement == clamped
)
model.finalize()
sim = model.system()
sim.set_node_load(model.tip_node(body), [0.0, 0.0, -200.0e3, 0.0, 0.0, 0.0])
for _ in range(1000):
    assert sim.step().converged
```

`read_iea15mw_beam_tsv` returns `{"nodes": [(s, x0)], "sections": [(s, M, C)], "quadrature":
[(xi, w)], "mu": np.ndarray(6), "n_nodes", "n_sections", "n_quad"}`; `M`/`C` are `(6, 6)` float64
and `x0` a 7-float array. It validates the file's `# n_nodes` / `# n_sections` / `# n_quad`
declarations against the rows and raises `FileNotFoundError` for a missing file. This is the same
file `tests/xval_iea15mw.cpp` reads, so the C++ test and the Python mirror (and the parity dump)
run the identical discrete model.

### Body / node numbering (`Model`)

ABI v1.1 has no body→node map either (only `Model.num_nodes`), but the numbering follows from add
order: standalone nodes first (`0 .. n-1`), then `p + 1` nodes per beam added with `element_order
= p`. `Model` reconstructs it in pure Python, which is what the joint examples use to place
constraints on beam ends:

```python
model.add_node()                 # -> 0 (standalone nodes come first)
model.add_node()                 # -> 1
model.add_beam(element_order=4, ...)   # -> body 0, nodes 2..6
model.body_node_range(body)      # (2, 7)
model.body_nodes(body)           # [2, 3, 4, 5, 6]
model.root_node(body)            # 2
model.tip_node(body)             # 6
model.num_bodies                 # number of beams added so far
model.num_standalone_nodes       # number of standalone nodes added so far
```

These are Python bookkeeping over the descriptor list (no extra C ABI). Standalone nodes are
numbered first regardless of add order, so `body_node_range` accounts for every standalone node
added **so far**: the beam node ids are final once no more `add_node` calls follow, i.e. at
`finalize()`. The ids are the ones the finalized model and every `System` use.

## Notes and limitations (ABI v1.3)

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
the constraint kinds, standalone nodes, mass/spring elements, `RotationControl` plus its run-time
setter, the v1.1 initial-condition flag, the v1.2 additions -- reference twist, `SphericalJoint`,
`RevoluteJointTorque` with its run-time torque setter, the structural matrix export and the per-node
initial velocity/acceleration -- and the v1.3 additions: the 416 B `BeamInput` /
`gebt_quadrature_point` layout, explicit geometry vs the fitted path on the same discretisation,
the explicit node-record round trip and the Python-side / library-side error contract), the
`dynamic_composite` cross-validation golden
(`test_golden.py`: 200 steps, `|Δ| ≤ atol + rtol·|golden|`, measured worst ≈ 5.3e-10), the
README example (`test_readme_example.py`) and the runnable tutorials (`test_examples.py`:
both `examples/*.py` scripts run as subprocesses with `--quick`, expecting exit status 0 and a
`PASS` line).

`test_mirror_static.py` and `test_mirror_dynamic.py` mirror the C++ acceptance tests through the
Python API: `mirror_static.py` / `mirror_dynamic.py` hold the case builders and expose a `CASES`
dict keyed by ctest name (the shared `mirror_common.CaseRun` contract), so a parity harness can
pair them with the C++ side. `test_mirror_dynamic.py` additionally covers `System.set_prescribed`,
`System.set_constraint_control`, `RotationControl`, the mass/spring/standalone-node cases, the
v1.2 spherical joint / joint torque / structural-matrix eigenproblem, the v1.3 explicit-geometry
IEA-15MW blade, and the `Model` body/node numbering. `mirror_dynamic.SKIPPED` is empty: every
ctest case with a Python counterpart is also a parity candidate.

On this checkout the suite is **123 passed / 0 skipped**.  Fourteen `xval/*.tsv` golden
trajectories are reproduced through this package with the golden's own criterion
(`|Δ| ≤ atol + rtol·|golden|`), and every run reports the measured worst:

| golden (ctest) | steps × columns | measured max&#124;Δ&#124; | criterion (atol, rtol) |
|---|---|---|---|
| `dynamic_composite` (`xval_dynamic_composite`) | 200 × 7 | 5.3e-10 | 1e-8, 1e-6 |
| `rotating_beam_step_convergence` (`xval_rotating_beam`) | 10 × 42 | 2.6e-15 | 1e-12, 1e-9 |
| `rotating_beam_massless` (`xval_massless`) | 10 × 49 | 1.5e-15 | 1e-10, 1e-8 |
| `rotating_beam_rotation_control` (`xval_rotation_control`) | 10 × 49 | 1.4e-12 | 1e-10, 1e-8 |
| `rotating_beam_compound_rotation` (`xval_compound_rotation`) | 100 × 49 | 6.5e-9 | 1e-7, 1e-5 |
| `mass_external_force` (`xval_mass_force`) | 1000 × 6 (velocities) | 5.6e-17 | 1e-12, 1e-9 |
| `precession` (`xval_precession`) | 500 × 7 | 1.1e-16 | 1e-12, 1e-9 |
| `spring_mass` (`xval_spring_mass`) | 100 samples × 14 | 1.9e-15 | 1e-12, 1e-9 |
| `rotating_beam_revolute_joint` (`xval_revolute_joint`) | 5 × 56 | 6.2e-16 | 1e-12, 1e-9 |
| `heavy_top` (`xval_heavy_top`) | 100 samples × 7 | 2.5e-13 | 1e-9, 5e-7 |
| `heavy_top_regression` (`xval_heavy_top_regression`) | 40 samples × 7 | 1.6e-14 | 1e-10, 1e-6 |
| `rotating_beam_generator_torque` (`xval_generator_torque`) | 10 × 72 | 5.5e-14 | 1e-10, 1e-8 |
| `beam_damping` (`xval_beam_damping`) | 384 × 1 | 1.4e-15 | 1e-10, 1e-6 |
| `iea15mw` (`xval_iea15mw`, explicit geometry) | 100 samples × 77 | 1.3e-9 | 1e-9, 1e-6 |

The two cases that used to be documented skips (`xval_rotating_beam`, `xval_massless`) now pass
strictly because v1.1 can express their initial state exactly
(`add_beam(root_velocity_sets_acceleration=False)` sets the nodal velocities without the
centripetal initial acceleration the C++ fixtures leave at zero), and the four v1.2 cases above
pass because v1.2 added the constraint kinds, the structural matrix export and the per-node
initial velocity setter; `xval_iea15mw` passes because v1.3's explicit-geometry entry point takes
the dumped final discretisation verbatim (worst |Δ| = 1.3e-9 against the golden's 1e-9/1e-6
criterion, the same number the C++ `xval_iea15mw` test reports).  `xval_beam_damping` additionally checks the golden's eigensolution
metadata: the computed first mode matches the golden's `# vector initial_velocity` to 1.4e-14
(the C++ test's own bound is 1e-8), omega to 1.5e-13 relative, and the log-decrement/frequency
assertions (4e-4 / 1e-6) hold on the trajectory.

## Cross-language parity

`tests/test_parity.py` checks that the **same case produces the same final state** through the C++
public API and through this Python package. The C++ end is `tests/state_dump.cpp`
(executable `gebt_state_dump`), which rebuilds each case through the `gebt::api` facade
(`InterfaceBuilder` / `BeamBuilder` / `BeamInterface` -- the same facade the C ABI calls), not the
low-level `gebt::Model` API the `tests/*.cpp` drivers use, and prints the final node states in
exactly the `mirror_common.CaseRun.to_text()` format the Python mirrors report.

Build the dump once (it is deliberately **not** a ctest, so it is not part of the `ctest` gate):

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
checkout all **23** cases agree to exactly `0.0` except `xval_beam_damping` (1.6e-15), whose
initial velocity is an eigenvector from two different eigensolvers (numpy's Cholesky-reduced
`eigh` vs the C++ `GeneralizedEigenSolver`); the tolerance is the harness contract for a Python
side built differently, e.g. from another commit.

Each run rewrites [`tests/PARITY.md`](tests/PARITY.md) with the per-case table (nodes, steps, worst
absolute/relative difference, tolerance, status) and the construction notes; with
`mirror_dynamic.SKIPPED` empty there is no skip list left.  `xval_iea15mw` is included since ABI
v1.3: both ends read `xval/data/iea15mw_beam.tsv` and build the explicit model with the same
clamped root and tip load. The
mass/spring/rotation-control cases (`xval_mass_force`, `xval_precession`, `xval_spring_mass`,
`xval_rotation_control`, `xval_compound_rotation`, `xval_revolute_joint`) and `xval_massless`
create their hub/mass/ground nodes with `Model.add_node` (v1.1 standalone nodes), matching
`InterfaceBuilder::AddNode` on the C++ side; the v1.2 cases do the same for the heavy top's body
and ground and for the generator-train's shaft/azimuth/hub.  `xval_beam_damping` builds two
models on both sides (undeformed for the eigenproblem, then the eigen-derived dt) because the time
step is fixed at model/system creation. The three joint cases that predate v1.1
(`bearing_chain`, `hub_multi_blade`, `revolute_joint`) still use the same zero-mass "ghost beam" on
both sides to materialise their massless nodes, and drop those inert rows from the compared state;
`static_load_bisection` compares part 1 (the full-load rollup), matching the `CaseRun` semantics
documented in `mirror_static.py`.
