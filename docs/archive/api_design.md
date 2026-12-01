> **历史文档（已归档，2026-12-01）**：本文是 C ABI 的最初设计草案，写于实现之前，文中
> "planned C ABI / the C ABI is a design" 等表述均已过时。
> - **被谁取代**：handle 粒度、错误模型、数组布局与 Python 绑定的权威决策见
>   [abi_overview.md](../abi_overview.md)；已实现的接口以 `include/gebt/gebt_c.h` 与
>   `src/api/c_api.cpp` 为准。
> - **保留原因**：记录了 v1 范围取舍（先梁与边界条件、气动留在 Python/Julia 侧）与验收思路，
>   供回溯设计沿革；与权威文档冲突处一律以 abi_overview.md 为准。

# libgebt public API design

> **实现前必读**：C ABI 的最终决策（handle 粒度、错误模型、数组布局、Python 绑定）见
> [abi_overview.md](../abi_overview.md) 及其子备忘；本文是最初的设计草案，冲突处以决策记录为准。

libgebt is a geometrically exact beam solver built in C++20 with Eigen 5.x as its
only third-party dependency. The planned C ABI gives Python and Julia access to
the same structural solver as C++ callers. Kynema-fmb provides formulation and
regression references.

The current scope is beam elements with shared nodes, sectional mass, stiffness
and damping, fixed or prescribed boundary conditions, and static or dynamic
structural response. The first ABI exposes these beam operations.

Aerodynamics is deliberately NOT implemented in C++. The intended coupling is

    Python or Julia  ->  reads node motion  ->  computes aerodynamic loads
                     ->  writes node loads  ->  solves one step

so the structural side only has to expose node motion out and node loads in.
That is exactly what `NodeData` provides (`position[7]`, `displacement[7]`,
`velocity[6]`, `acceleration[6]`, `loads[6]`), and it is all kynema-fmb's own
aerodynamic module consumes (`node_u` from `state.q`, `node_x` from `state.x`
in `aerodynamics.hpp:231-300`; path and line numbers are for kynema-fmb `be5bd1b`,
the spack-installed version, whose headers live under
`/home/yhr/spack/opt/spack/linux-skylake/kynema-fmb-main-local/include/KynemaFMB/`).
A caller-supplied load vector is therefore not a
limitation of this library: it is the interface the coupling was designed around.

General multibody modeling stays outside this scope.

## Model setup and structural solve

| C ABI operation | Eigen implementation |
|---|---|
| Create model | Copy the caller's arrays into `Model`, register the boundary conditions, call `Model::Finalize()`, build `elements::Beams` and initialize `State`. |
| Set nodal loads | Replace `State::f` with one global `[Fx, Fy, Fz, Mx, My, Mz]` row per node. Assembly applies each row once, including nodes shared by multiple elements. |
| Set prescribed motion | Update the displacement and quaternion of an existing prescribed boundary condition through `Model::SetPrescribedDisplacement()`. |
| Solve one step | Call `step::SolveStep()` with the model, state, multipliers and step parameters. Return convergence and the iteration count independently of ABI errors. |
| Read node motion | Copy current positions, relative displacement and rotation, velocities and accelerations into caller-owned arrays. |
| Save or restore | Save or restore a copy of the structural `State`, constraint multipliers and prescribed boundary values for the same model. `State` includes the step index and nodal loads. |
| Destroy model | Release the opaque handle and its data with matching C ABI ownership. |

The caller supplies reference geometry and state, element connectivity, the
sectional mass and stiffness matrices in the material frame, and quadrature.
Normalize the element parametric positions into `[0,1]` and provide quadrature
abscissas on `[-1,1]`. The boundary loads and motion use global coordinates and
quaternions use scalar-first `[w,x,y,z]` order. The ABI checks buffer lengths,
node indices and input values before converting them into C++ types. The handle
owns the resulting storage.

Boundary conditions are established at creation. A fixed root can use
`AddFixedBC`. A moving root uses `AddPrescribedBC` and updates only the values
of that condition between steps. This preserves the topology used to build the
sparsity pattern. The C++ core's existing joint kernels are outside the first
C ABI.

`SolveStep()` performs one nonlinear solve at the applied load. It mutates the
trial state during Newton iteration. A driver can save before a trial and
restore on failure. Python or Julia can use the same calls to subdivide a
static load increment or drive a coupled iteration.

## Preprocessing, coupling and postprocessing

Python or Julia prepares the reference positions and section frames, reads
input files, and handles load histories and result analysis. The C ABI accepts
the nodal loads produced by the driver or an external aerodynamic solver. For
coupling, the driver reads the current node motion, evaluates loads, and
supplies those nodal loads for the next structural solve. The ABI needs only
the resulting nodal load array.

The native C++ model and solver are available today. The C ABI is a design,
and the Python loader can open a shared build while it awaits the C symbols.
The C++ facade declarations in `include/gebt/api/` belong to the earlier
design recorded by the [declaration check](api_compile_proof.txt).

## Acceptance

- Reproduce the three load steps in the [cantilever fixture](../../tests/cantilever.cpp)
  through the C ABI.
- Supply a nonzero load on a shared node and reproduce the native assembly's
  single application of that load. [Assembly regressions](../../tests/model_check.cpp)
- Use the one-step operation for the [curved-beam fixture](../../tests/curved_bending.cpp),
  with continuation controlled by the caller, and compare the full-load tip
  displacement.
- Save state, perform a step, restore and repeat it. Compare node motion and
  convergence within the solver tolerances.
- Check malformed arrays return ABI errors and a valid but non-converged solve
  returns the solver's convergence status.
