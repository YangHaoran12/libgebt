# libgebt Python tutorials

Two runnable, self-checking tutorials for the Python API in [`../gebt`](../gebt). Each script
explains the API calls in its module docstring, prints its measured numbers, and ends with a
single `PASS` or `FAILED` line (exit status 0 only when every check passed). They are also run
by [`../tests/test_examples.py`](../tests/test_examples.py) in `--quick` mode.

| script | what it teaches |
|---|---|
| [`cantilever_static.py`](cantilever_static.py) | `Model` / `System` / `step` on the simplest case: a clamped, uniform cantilever in static equilibrium, verified against `F L^3 / (3 E I)`. |
| [`iea15mw_free_decay.py`](iea15mw_free_decay.py) | the real IEA-15-240-RWT blade: explicit geometry (`nodes=`/`sections=`/`quadrature=`), a static preload as the initial condition, then free decay with a period and log-decrement estimate. |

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

Runtime dependencies: Python 3.10+ and `numpy`. `matplotlib` is only needed for `--plot`; when
it is missing the tutorial prints a note and skips the figure instead of failing.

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

The 11-node / 50-section IEA-15-240-RWT blade discretisation is read from
`xval/data/iea15mw_beam.tsv` with `gebt.read_iea15mw_beam_tsv` (the same file the C++
cross-validation test and the pytest mirror use). The script then runs two models:

1. **static preload** -- `Model(dynamic=False)` with explicit geometry
   (`nodes=`, `sections=`, `quadrature=`, `damping=mu`, `root="fixed"`), a tip force
   `Fz = -100 kN`, one `step()`. Every node's `displacement` (7 values) is kept.
2. **free decay** -- a **new** `Model(dynamic=True, dt=1e-3, rho_inf=0.4)` whose explicit
   `nodes` carry the phase-1 displacement as `u0`; the load is zero, so the blade oscillates
   about its undeformed shape. The script records the tip `uz(t)` for 2000 steps and estimates
   the initial/final amplitude, the period from the zero crossings and the logarithmic
   decrement `delta = ln(A0/A1)/n_cycles`.

```sh
python3 bindings/python/examples/iea15mw_free_decay.py
python3 bindings/python/examples/iea15mw_free_decay.py --quick          # 200 steps
python3 bindings/python/examples/iea15mw_free_decay.py --steps 1000
python3 bindings/python/examples/iea15mw_free_decay.py --plot           # writes iea15mw_free_decay.png
python3 bindings/python/examples/iea15mw_free_decay.py --data /path/to/iea15mw_beam.tsv
python3 bindings/python/examples/iea15mw_free_decay.py --force=-200e3   # another preload
```

Options:

| option | default | meaning |
|---|---|---|
| `--data PATH` | `<repo>/xval/data/iea15mw_beam.tsv` | geometry dump; a missing file is a clear error |
| `--force F` | `-100e3` N | static tip force `Fz` (use `--force=-200e3` for negative overrides) |
| `--steps N` | `2000` (`200` with `--quick`) | free-decay steps; `N * dt` seconds at `dt = 1 ms` |
| `--quick` | off | 200 steps: a fast smoke test, too short for a zero crossing (period checks are skipped) |
| `--plot` | off | also save `iea15mw_free_decay.png` (matplotlib; skipped with a note if missing) |

Expected output (defaults, 2000 steps ≈ 2.6 s on this checkout):

```
Phase 1/2: static preload ... converged=True, iterations=11 ...
Phase 2/2: free decay ... 2000 steps ... non-converged steps: 0
Analysis
  initial amplitude A0 = 8.202388e+00 m
  final amplitude  Aend = 6.609437e+00 m (Aend/A0 = 0.806)
  zero crossings: [0.4412, 1.3418] s
  period estimate T = 1.8012 s (accepted range 1-20 s)
  first peak A1 = 6.240819e+00 m at t = 0.918 s; delta = ln(A0/A1)/n_cycles = 0.5363
...
PASS
```

Notes:

* `mu` in this dump is zero, so the decay comes from the generalized-alpha numerical damping
  (`rho_inf = 0.4`), not from material damping. The static equilibrium shape is not a pure
  first mode, so `delta` is a rough estimate -- the strict golden comparison against kynema-fmb
  is the pytest mirror's job (`tests/mirror_dynamic.py`), not this tutorial's.
* The period band 1-20 s is deliberately wide: the tutorial is a demonstration, not a
  regression test.

## Tests

```sh
# from the repository root
GEBT_LIB=$PWD/build/libgebt.so PYTHONPATH=$PWD/bindings/python \
    python3 -m pytest bindings/python/tests/test_examples.py -q
```

`test_examples.py` runs both scripts with `--quick` from a temporary working directory, with
`GEBT_LIB` and `PYTHONPATH` pointing at this checkout, and asserts exit status 0 plus a `PASS`
line. It skips when `build/libgebt.so` (or, for the blade tutorial, `xval/data/iea15mw_beam.tsv`)
is not present.
