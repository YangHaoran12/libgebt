# Implementation parity audit (kynema-fmb `be5bd1b`)

These reports compare the libgebt implementation against kynema-fmb at commit `be5bd1b`
(`git archive` of the pinned upstream tree). They were produced as a read-only audit: every
finding cites both sides as `file:line`, and findings are classified as

| class | meaning |
|---|---|
| A | equivalent (semantics and numerics agree) |
| B | deliberate deviation, with the reason and the evidence that it does not change results |
| C | unexplained deviation / defect (actionable) |
| D | not ported (upstream feature with no libgebt counterpart) |
| E | API-shape difference (rename/merge/signature/new type) |

Files:

- `01_driver.md` — generalized-alpha driver and state update (`step`, `state`)
- `02_kernels.md` — beam element kernels (`system/beams`, `masses`, `math`)
- `02b_dd1_check.md` — finite-difference check that resolved the one suspected tangent defect
- `03_solver.md` — assembly, constraints, dof layout, linear solve
- `04_api.md` — public API / data-model parity
- `05_tests.md` — inventory of kynema-fmb's own tests and the dynamic-case extraction

The consolidated summary, including the disposition of every C-class item, is
[`../upstream_parity_audit.md`](../upstream_parity_audit.md).

## Upstream sources are not vendored

The reports cite upstream paths such as `.refsrc/kynema-fmb-be5bd1b-src/system/beams/...`.
That directory is a local read-only mirror of kynema-fmb's `src/` at `be5bd1b` and is **not**
part of this repository. kynema-fmb is MIT-licensed; fetch it from
<https://github.com/kynema/kynema-fmb> and check out `be5bd1b` to reproduce the citations.
The golden files under `xval/golden/` were generated from that same version; see
[`../../xval/README.md`](../../xval/README.md) for provenance and regeneration.
