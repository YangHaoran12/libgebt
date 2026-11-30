# libgebt

A lightweight geometrically exact beam (GEBT) solver: Eigen/C++20 core. Port of kynema-fmb's
beam formulation. The scope is structural beams, with Eigen 5.x as the only third-party
dependency. The current entry point is C++ through `include/gebt/`. The
[planned C ABI](docs/api_design.md) covers structural model setup, loads, stepping and
results for Python and Julia drivers.

## Status

The numerical core is implemented and reproduces kynema-fmb's golden regression data:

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
| `dynamic_composite` | `verification/dynamic_composite_beam_bending.cpp` | 200 dynamic steps vs BeamDyn reference, all within the 20% band |
| `kernels` | — | axial `EA·du/L`, symmetric mass, offset-CG gravity, configurational tangent vs finite differences, gyroscopic gating |
| `constraint_jacobian` | — | constraint Jacobian blocks vs finite differences and prescribed half-turn solves |
| `model_check` | — | CSR pattern, node loads, constraint reactions and the dynamic predictor |

Build with CMake 3.21 or later, a C++20 compiler and Eigen 5.x.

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
histories or raw multipliers. The C ABI is described separately in
[docs/abi_overview.md](docs/abi_overview.md).

## What is here

```
include/gebt/
  math/       types (Vec3/Mat6/Quat, tilde, axial, AX), quaternion ops, GLL/GL quadrature
  model/      Node, BeamElement, Constraint, Model::Finalize (dof numbering + CSR)
  state/      State, generalized-alpha parameters, predictor/corrector, tangent operator
  elements/   per-element views (nodes, qps, shape functions, jacobians, section matrices)
  system/     per-QP beam kernels: strain, forces, residual, tangent blocks
  solver/     assembly (KKT blocks), Eigen::SparseLU solve
  step/       one generalized-alpha step
src/          implementations, one .cpp per layer
tests/        the regressions above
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

`../gebt-porting-report.md` — architecture, theory, interfaces, roadmap, acceptance criteria.
`../gebt_beam_element_report.md` (`/.zh.md`) — element-level derivation and source evidence.
