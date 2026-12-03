# libgebt

A lightweight geometrically exact beam (GEBT) solver: Eigen/C++20 core. Port of kynema-fmb's
beam formulation. The scope is structural beams, with Eigen 5.x as the only third-party
dependency. The C++ entry point is `include/gebt/`: the public facade lives in
`include/gebt/api/` and keeps Eigen out of the boundary. The **C ABI is implemented** in
`include/gebt/gebt_c.h` (pure C11, `GEBT_ABI_VERSION` **0x00010003** / ABI v1.3; v1.3 adds the
**explicit-geometry** entry point -- `gebt_beam_input.nodes`/`n_nodes` plus
`quadrature`/`n_quadrature` and the `gebt_quadrature_point` value type, 384 -> 416 B -- on top of
v1.2's reference-twist arrays, `SphericalJoint` (3 rows) and `RevoluteJointTorque` (5 rows +
torque) constraint kinds, dense structural mass/stiffness/damping export and per-node initial
velocity/acceleration, and v1.1's standalone nodes, point-mass/spring elements, `RotationControl`
and velocity-only root initial state; design recorded in
[docs/abi_overview.md](docs/abi_overview.md)), so Python and Julia bindings can be built on it.
The **Python wrapper is implemented** in [`bindings/python/gebt`](bindings/python/gebt)
(ctypes over that ABI, numpy is the only runtime dependency; design in
[docs/python_binding_options.md](docs/python_binding_options.md)). It mirrors ABI v1.3,
including the explicit-geometry entry point (`Model.add_beam(nodes=..., quadrature=...)`) and the
`gebt.read_iea15mw_beam_tsv` reader for the IEA-15MW blade discretisation:

```python
import numpy as np
import gebt

mass = np.diag([8.538e-2, 8.538e-2, 8.538e-2, 1.4433e-2, 0.4097e-2, 1.0336e-2])
stiffness = np.diag([1368.17e3, 88.56e3, 38.78e3, 16.96e3, 59.12e3, 141.47e3])
model = gebt.Model(dynamic=True, dt=0.005, atol=1e-7, rtol=1e-5, max_iter=15)
model.add_beam(
    element_order=4, section_refinement=4,
    ref_axis=[(0.0, (0.0, 0.0, 0.0)), (1.0, (10.0, 0.0, 0.0))],
    sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],
    damping=np.zeros(6), root="fixed")
model.finalize()
with gebt.Simulation(model) as sim:
    sim.set_tip_load([0.0, 0.0, 150.0, 0.0, 0.0, 0.0])
    for _ in range(3):
        result = sim.step()          # StepResult; non-convergence does not raise
    print(result.converged, sim.node_states()[-1]["displacement"][:3])
```

Runnable tutorials: [`bindings/python/examples/`](bindings/python/examples/README.md) -- a static
cantilever checked against Euler-Bernoulli and an IEA-15MW blade free-decay run that reads the
windIO YAML deck directly in Python (`gebt.read_windio_blade_yaml`; `--data` runs kynema's TSV
dump instead), both self-checking (`PASS`/`FAILED`) and exercised by `tests/test_examples.py`.

Run the Python test suite (pytest; `GEBT_LIB` defaults to `build/libgebt.so` in the tests):

```sh
GEBT_LIB=$PWD/build/libgebt.so PYTHONPATH=$PWD/bindings/python \
    python3 -m pytest bindings/python/tests -q
```

The pytest suite is **130 passed / 0 skipped**: the C ABI contract, the `dynamic_composite` golden,
the C++-test mirrors, the cross-language parity harness, the runnable tutorials, and **fourteen**
`xval/*.tsv` trajectories reproduced strictly through the Python API step by step
(`xval_rotating_beam`, `xval_massless`, `xval_heavy_top`, `xval_heavy_top_regression`,
`xval_generator_torque`, `xval_beam_damping` and `xval_iea15mw` included -- ABI v1.1's velocity-only
root initial state, ABI v1.2's spherical joint, joint torque, structural-matrix export and per-node
initial velocity, and ABI v1.3's explicit geometry closed the last gaps). `xval_iea15mw` is the
parity-dump case as well: the golden and the
dump are the final kynema discretisation (11 nodes with their element coordinate, 50 refined
twist-rotated sections, 50 quadrature points), which only the explicit entry point can express;
both the C++ test and the Python mirror read it from `xval/data/iea15mw_beam.tsv`, and the mirror
reproduces the C++ trajectory (worst |Δ| = 1.286e-9, worst ratio-to-tol 0.256, identical to the
C++ printout). `test_parity.py` compares **23** static/dynamic cases against the C++ facade in
`build/gebt_state_dump`; on this checkout every component agrees to exactly `0.0` except
`xval_beam_damping` (1.6e-15, an eigenvector from two different eigensolvers)
([PARITY.md](bindings/python/tests/PARITY.md)).

## Status

The numerical core is implemented and reproduces kynema-fmb's golden regression data.
`ctest` is **42/42** green on a Release build, in ~2.5 s for the whole suite. Release is
required: with `-O0` the same suite is roughly 100× slower.

### Core regressions (18)

The "kynema source" column names files in the kynema-fmb source tree at commit
`be5bd1b` — the version installed by spack at
`/home/yhr/spack/opt/spack/linux-skylake/kynema-fmb-main-local/`. No kynema-fmb
working copy is kept in this repository; fetch the sources from
<https://github.com/kynema/kynema-fmb> if you need to read them.

| test | kynema source | what it proves |
|---|---|---|
| `smoke` | — | quadrature tables, quaternion algebra, dof layout |
| `cantilever` | `regression/test_cantilever_beam.cpp` | tip displacements of the reference cantilever, 1e-6 |
| `composite_bending` | `verification/static_composite_beam_bending.cpp` | coupled-stiffness bending; all 3 components to **1e-15** |
| `rollup` | `verification/static_isotropic_beam_rollup.cpp` | **full circular rollup under a pure tip moment**, 1e-12 |
| `twisted_bending` | `verification/static_twisted_composite_beam_bending.cpp` | 90 deg reference twist, 3 components to **5.4e-15** |
| `curved_bending` | `verification/static_curved_composite_beam_bending.cpp` | circular-arc beam, F=600 reached by load bisection, **1e-13** |
| `kernels` | — | axial `EA·du/L`, symmetric mass, offset-CG gravity, configurational tangent vs finite differences, gyroscopic gating |

The other 12 core tests cover constraints, joints, load bisection, pitch/aero-load packages
and multi-blade hubs: `constraint_output`, `uniform_aero_load`,
`prescribed_pitch_static`, `joint_rank_rule`,
`bearing_chain`, `hub_multi_blade`, `revolute_joint`, `static_load_bisection`,
`two_beam_joint`, `constraint_jacobian`, `model_check`.

### Cross-validation against kynema-fmb (14)

`xval/` holds trajectories produced by kynema-fmb itself (`xval/golden/*.tsv`, with the
generators under `xval/kynema/`) and compares libgebt step by step on the same case with
the criterion `|Δ| ≤ atol + rtol·|golden|` — not a loose BeamDyn band. Fourteen cases run
in ctest; representative worst deviations are `xval_dynamic_composite` **5.3e-10** (200 steps),
`iea15mw` **1.3e-9** (real blade geometry, non-uniform sections) and `heavy_top`
**2.5e-13** (2 s / 10000 steps). Provenance, per-case tolerances and the regeneration
workflow are in [xval/README.md](xval/README.md).

### API / C ABI (10)

| test | what it proves |
|---|---|
| `api_constraints` | Fixed / Prescribed / RigidJoint / RevoluteJoint through the facade are bit-identical to the low-level construction; also the cubic reference-line fit |
| `api_elements` | v1.1 facade: initial-condition decomposition, standalone nodes, mass/spring elements and RotationControl, each against the equivalent low-level model |
| `api_v12` | v1.2 facade: spherical joint, revolute joint with a torque signal, per-node initial velocity/acceleration, dense structural matrix export and the reference-twist regression, each against the equivalent low-level model (worst difference 0.0) |
| `api_explicit` | v1.3 facade: explicit geometry (caller-supplied nodes + quadrature) reproduces the fitted path, the hand-built low-level model and the pre-rotated reference-twist model (worst difference 0.0) |
| `capi_single_beam` | the same golden through the C ABI |
| `capi_contract` | status codes, model freeze, independent systems, save/restore, the four v1.0 constraint kinds, older-descriptor rejection |
| `capi_elements` | v1.1 C ABI: standalone node + mass + spring, both initial-condition modes, RotationControl control field and run-time setter, all compared step by step with the C++ facade (worst difference 0.0) |
| `capi_v12` | v1.2 C ABI: kind 5/6 constraints, `ref_twist_s`/`ref_twist`, `gebt_system_copy_structural_matrices` and the node initial-condition setters, all compared step by step with the C++ facade (worst difference 0.0) |
| `capi_v13` | v1.3 C ABI: explicit geometry (`nodes`/`n_nodes`, `quadrature`/`n_quadrature`) vs the C++ facade's explicit entry point and vs the C ABI fitted path, static/dynamic/prescribed root, plus the error contract and the 416 B layout (worst difference 0.0) |
| `capi_header_c11` | `gcc -std=c11 -fsyntax-only` accepts the pure C11 header |

Total: **42/42** (`18` core + `14` cross-validation + `10` API/C ABI).

Build with CMake 3.21 or later, a C++20 compiler and Eigen 5.x:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

Add `-DBUILD_SHARED_LIBS=ON` at configure time to build `libgebt.so`. Set
`Eigen3_DIR` or `CMAKE_PREFIX_PATH` for an Eigen installation in a custom location.

## Relationship to kynema-fmb / intentional deviations

libgebt tracks kynema-fmb `be5bd1b` and, by default, follows its beam formulation, constraint
semantics, data layout and solver conventions; the regressions above reproduce its golden
values. Two places deviate deliberately, both recorded as design decisions (with the math)
rather than defects in [docs/intentional_deviations.md](docs/intentional_deviations.md):

- **No Bottasso multiplier scaling.** We solve the unscaled KKT system. In exact arithmetic this
  is equivalent to kynema's multiplier gauge and changes no solution; it avoids a factorization
  failure that the scaled form produced with Eigen's SparseLU on jointed models.
- **Principal-log rotation residuals** (`Log(R) = θa`) instead of kynema's `axial(R) = sinθ·a`.
  Same intended constraint manifold and physical reactions, but the Jacobian stays full rank at a
  half turn, where the `sin` form would silently accept a 180° misalignment.

Consequently, cross-validation against kynema-fmb compares states (`q`, `v`, `vd`), physical
reaction forces, energies and convergence status; it does not compare iteration counts, residual
histories or raw multipliers. The implemented C ABI is specified separately in
[docs/abi_overview.md](docs/abi_overview.md).

## What is here

```
include/gebt/
  api/        Eigen-free public facade: POD boundary types, builders, Interface/BeamInterface
  math/       types (Vec3/Mat6/Quat, tilde, axial, AX), quaternion ops, GLL/GL quadrature
  model/      Node, BeamElement, Constraint, Model::Finalize (dof numbering + CSR)
  state/      State, generalized-alpha parameters, predictor/corrector, tangent operator
  elements/   per-element views (nodes, qps, shape functions, jacobians, section matrices)
  system/     per-QP beam kernels: strain, forces, residual, tangent blocks
  solver/     assembly (KKT blocks), Eigen::SparseLU solve
  step/       one generalized-alpha step
  gebt_c.h    pure C11 ABI over the facade (two-level model/system handles)
src/          implementations, one .cpp per layer, plus src/api/ for the facade and C ABI
bindings/     Python API (ctypes over the C ABI) and its pytest suite
tests/        the 42 ctest regressions: core, xval_*, api_*, capi_*
xval/         kynema-fmb golden trajectories, generators and step-by-step comparison
docs/         audit, ABI decisions, intentional deviations and the doc index
```

## Conventions (pinned; see the porting report for the derivations)

- Quaternions are `[w,x,y,z]`, scalar first. Rotations compose left/space: `r <- exp(psi) r`.
- Section 6-vector order is `[axial, shear1, shear2, bend1, bend2, torsion]`, beam tangent = local 1.
- `State::tangent[i]` holds **T^T** (the left Jacobian of the exponential map), matching kynema.
  Beam stiffness blocks post-multiply by it with no extra transpose.
- Strain uses the relative rotation `r`; the material-frame section matrices are conjugated by the
  total rotation `r (x) q0`. Do not merge the two.
- Constraints are the index-3 DAE form (Lagrange multipliers), solved inside the
  generalized-alpha Newton loop. No external DAE integrator is involved.

## Modeling notes

- `Beams::Build` uses the provided reference nodes, orientations and section
  matrices. For a curved beam, place the nodes on the reference axis and set
  their orientations from the local tangent. To match the twisted-beam
  reference, rotate the section matrices about the material x axis at the
  required spanwise stations. [Twisted-beam fixture](tests/twisted_bending.cpp)
- `step::SolveStep` solves at the supplied load for one step. The caller can
  subdivide the load increment for a difficult static solve.
  [Curved-beam fixture](tests/curved_bending.cpp)
- The beam configuration tangent differentiates the normalized quadrature
  rotation and curvature used by the discretized residual. The finite-difference
  regression includes nonuniform rotation, damping and eccentric mass.
  [Kernel regressions](tests/kernels.cpp)

## Reference

- [docs/README.md](docs/README.md) — documentation index (current docs vs archive).
- [docs/upstream_parity_audit.md](docs/upstream_parity_audit.md) — parity audit against
  kynema-fmb `be5bd1b`.
- [docs/intentional_deviations.md](docs/intentional_deviations.md) — the two deliberate
  deviations, with math and measurements.
- [docs/abi_overview.md](docs/abi_overview.md) — C ABI design decisions (authoritative).
- `../gebt-porting-report.md` — architecture, theory, interfaces, roadmap, acceptance
  criteria (**historical / design background**).
- `../gebt_beam_element_report.md` (`/.zh.md`) — element-level derivation and source
  evidence (**historical / design background**).
