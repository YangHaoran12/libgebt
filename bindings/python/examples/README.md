# libgebt Python tutorials

Two runnable, self-checking tutorials for the Python API in [`../gebt`](../gebt). Each script
explains the API calls in its module docstring, prints its measured numbers, and ends with a
single `PASS` or `FAILED` line (exit status 0 only when every check passed). They are also run
by [`../tests/test_examples.py`](../tests/test_examples.py) in `--quick` mode.

| script | what it teaches |
|---|---|
| [`cantilever_static.py`](cantilever_static.py) | `Model` / `System` / `step` on the simplest case: a clamped, uniform cantilever in static equilibrium, verified against `F L^3 / (3 E I)`. |
| [`iea15mw_free_decay.py`](iea15mw_free_decay.py) | the real IEA-15-240-RWT blade read from a windIO YAML deck in Python (`gebt.read_windio_blade_yaml` -> explicit `nodes=`/`sections=`/`quadrature=`), a static preload as the initial condition, then free decay with a period and log-decrement estimate. |

## Setup

Build the shared library once (from the repository root), then point the binding at it:

```sh
cmake -S . -B build -DBUILD_SHARED_LIBS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
export GEBT_LIB=$PWD/build/libgebt.so
export PYTHONPATH=$PWD/bindings/python
```

If `GEBT_LIB`/`PYTHONPATH` are not exported, prefix each command instead. The scripts can be
started from **any** working directory: `iea15mw_free_decay.py` locates the blade data relative
to its own file.

Runtime dependencies: Python 3.10+, `numpy`, and **PyYAML** (needed by tutorial 2, which parses
the windIO deck; `pip install pyyaml`). `matplotlib` is only needed for `--plot`; when it is
missing the tutorial prints a note and skips the figure instead of failing. Tutorial 1 needs only
`numpy`.

## Tutorial 1 -- `cantilever_static.py`

A straight steel rod (length `L`, solid circular section of radius 0.1 m) is clamped at its
root and loaded by a transverse tip force. The script builds 5 GLL nodes and a 5-point
Gauss-Legendre rule through the fitted `add_beam` path, solves **one static step**, prints the
`StepResult` and the tip displacement, and compares `uz` with Euler-Bernoulli:

```sh
python3 bindings/python/examples/cantilever_static.py
python3 bindings/python/examples/cantilever_static.py --quick
python3 bindings/python/examples/cantilever_static.py --length 20 --force 500
```

Options:

| option | default | meaning |
|---|---|---|
| `--length L` | `10.0` m | beam length |
| `--force F` | `1000` N | transverse tip force `Fz` |
| `--quick` | off | only the one static step (skips the optional half-load linearity demonstration) |

Expected output (defaults):

```
...
StepResult(converged=True, iterations=4, solve_attempts=1, load_factor=1.0000, ...)
...
F = 1000 N,  F L^3/(3EI) = 2.021015e-02 m
GEBT tip uz      = 2.021473e-02 m
relative error   = 0.023%  (acceptance < 2%)
...
PASS
```

The acceptance band is 2 %. GEBT is a geometrically exact Timoshenko beam, so the computed
answer includes a small shear term (`F L / (k G A)`) that Euler-Bernoulli omits; with the
default `L/r = 100` it is negligible. Try `--length 1` to watch the shear term push the error
above the band (the tutorial then prints `FAILED`, which is the expected lesson).

## Tutorial 2 -- `iea15mw_free_decay.py`

The blade is read **from the windIO YAML deck**, the way a user starts a study:
`gebt.read_windio_blade_yaml("xval/data/iea15mw_blade.yaml")` parses
`components.blade.outer_shape_bem.{reference_axis,twist}` and
`components.blade.elastic_properties_mb.six_x_six.{stiff_matrix,inertia_matrix}` and returns the
explicit `nodes`/`sections`/`quadrature`/`mu` lists `add_beam` takes (11 cosine-spaced nodes;
20 sections and 20 quadrature points from 10 segments x 2-point Gauss-Legendre; the windIO
section matrices re-expressed in the beam frame and rotated by the negated reference twist).
The script then runs two models:

1. **static preload** -- `Model(dynamic=False)` with explicit geometry
   (`nodes=`, `sections=`, `quadrature=`, `damping=mu`, `root="fixed"`), a tip force
   `Fz = -100 kN`, one `step()`. Every node's `displacement` (7 values) is kept.
2. **free decay** -- a **new** `Model(dynamic=True, dt=1e-3, rho_inf=0.4)` whose explicit
   `nodes` carry the phase-1 displacement as `u0`; the load is zero, so the blade oscillates
   about its undeformed shape. The script records the tip `uz(t)` for 2000 steps and estimates
   the initial/final amplitude, the period from the zero crossings and the logarithmic
   decrement `delta = ln(A0/A1)/n_cycles`.

`--data PATH` switches the input to kynema-fmb's builder dump,
`xval/data/iea15mw_beam.tsv` (11 nodes, 50 refined sections, 50 quadrature points -- the exact
discretisation the C++ cross-validation test and the pytest mirror run). That is the
**regression** path; the YAML path is the user path. The two share the same section matrices at
equal `s` (they agree to round-off) and differ only in where the model is sampled and
integrated, so the answer is the same to about 1-2 % (period 1.77 s vs 1.80 s, static tip
deflection -8.12 m vs -8.20 m).

```sh
python3 bindings/python/examples/iea15mw_free_decay.py                      # windIO YAML
python3 bindings/python/examples/iea15mw_free_decay.py --quick              # 200 steps
python3 bindings/python/examples/iea15mw_free_decay.py --steps 1000
python3 bindings/python/examples/iea15mw_free_decay.py --plot               # writes iea15mw_free_decay.png
python3 bindings/python/examples/iea15mw_free_decay.py --yaml /path/to/IEA-15-240-RWT.yaml
python3 bindings/python/examples/iea15mw_free_decay.py --data xval/data/iea15mw_beam.tsv
python3 bindings/python/examples/iea15mw_free_decay.py --force=-200e3       # another preload
```

Options:

| option | default | meaning |
|---|---|---|
| `--yaml PATH` | `<repo>/xval/data/iea15mw_blade.yaml` | windIO deck to translate in Python; a missing file is a clear error |
| `--data PATH` | `<repo>/xval/data/iea15mw_beam.tsv` | use kynema's builder dump (regression data) instead of the YAML; mutually exclusive with `--yaml` |
| `--force F` | `-100e3` N | static tip force `Fz` (use `--force=-200e3` for negative overrides) |
| `--steps N` | `2000` (`200` with `--quick`) | free-decay steps; `N * dt` seconds at `dt = 1 ms` |
| `--quick` | off | 200 steps: a fast smoke test, too short for a zero crossing (period checks are skipped) |
| `--plot` | off | also save `iea15mw_free_decay.png` (matplotlib; skipped with a note if missing) |

Expected output (YAML mode, defaults, 2000 steps ~= 1.7 s on this checkout):

```
  source: .../xval/data/iea15mw_blade.yaml
          windIO YAML -> explicit arrays (gebt.read_windio_blade_yaml)
  discretisation: 11 nodes, 20 sections, 20 quadrature points
...
Phase 1/2: static preload ... converged=True, iterations=10 ...
Phase 2/2: free decay ... 2000 steps ... non-converged steps: 0
Analysis
  initial amplitude A0 = 8.120095e+00 m
  final amplitude  Aend = 6.206739e+00 m (Aend/A0 = 0.764)
  zero crossings: [0.4409, 1.3277] s
  period estimate T = 1.7735 s (accepted range 1-20 s)
  first peak A1 = 6.343915e+00 m at t = 0.944 s; delta = ln(A0/A1)/n_cycles = 0.4638
...
PASS
```

With `--data xval/data/iea15mw_beam.tsv` the same output header says
`discretisation: 11 nodes, 50 sections, 50 quadrature points` and the numbers are
`A0 = 8.202388e+00 m`, `Aend/A0 = 0.806`, `T = 1.8012 s`, `delta = 0.5363`.

Notes:

* The YAML path is **not** a golden mirror: it is a tutorial-grade discretisation (11 nodes,
  20 quadrature points) of the same windIO data. The strict golden comparison against kynema-fmb
  is the pytest mirror's job (`tests/mirror_dynamic.py`), fed by the TSV dump.
* Neither reader supplies material damping (`mu = 0`), so the decay comes from the
  generalized-alpha numerical damping (`rho_inf = 0.4`). The static equilibrium shape is not a
  pure first mode, so `delta` is a rough estimate.
* The period band 1-20 s is deliberately wide: the tutorial is a demonstration, not a
  regression test.

## Tests

```sh
# from the repository root
GEBT_LIB=$PWD/build/libgebt.so PYTHONPATH=$PWD/bindings/python \
    python3 -m pytest bindings/python/tests/test_examples.py -q
```

`test_examples.py` runs the tutorials with `--quick` from a temporary working directory, with
`GEBT_LIB` and `PYTHONPATH` pointing at this checkout, and asserts exit status 0 plus a `PASS`
line (the blade tutorial in both YAML and `--data` TSV modes). `test_io_yaml.py` then checks the
YAML reader itself: counts, node ordering, unit quaternions, section symmetry/positive
definiteness, and the missing-file error. The tests skip when `build/libgebt.so` (or, for the
blade tutorial, `xval/data/iea15mw_blade.yaml`) is not present, and the YAML tests skip when
PyYAML is not installed.
