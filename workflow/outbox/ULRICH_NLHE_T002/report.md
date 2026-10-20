# ULRICH_NLHE_T002 v1.0 — Hall projection return

**Status: READY_FOR_REVIEW.** The full T=0 microscopic quadratic tensor and its
generic Ohmic/Hall projections passed the frozen calibration gates. Scientific
acceptance remains with the reviewer. No subsequent task was started.

## Scope, source and recovery

The canonical repository is `D:\Machine Learning And Quantum Geometry\quantum_geometry_discovery`. Work was recovered from **Review course
schedule and files**. Its QCNM_SEMI_T001, QCNM_SEMI_T001R and
ULRICH_NLHE_KUBO_T001 packets already matched byte-for-byte in this repository.
The interrupted T002 work had no scientific commands: only preflight and two
unexecuted drafts. All 513 prior preflight hashes matched. The drafts and
recovery record are included; the original other-chat files were left intact.
QCNM's sign/center gate remains closed.

The unchanged T001 `NonlinearDCGreenFunction` supplies the six independent raw
components. Its provisional S8 unit-integral convention is retained with
e=hbar=kB=1, T=0, no extra equal-index factor 1/2. All eleven cached `y;xx` grid
arrays were reused exactly; only the other five independent components were
newly evaluated on these grids. Direct input-exchange checks were completed
before mirrored xy/yx entries were assigned. The entire tensor is projected:

```text
O[a,b,c] = (raw[a,b,c] + raw[b,c,a] + raw[c,a,b])/3
H = raw - O
H[y,x,x] = (2/3) * (raw[y,x,x] - raw[x,x,y])
```

`project_quadratic_tensor` supports batch dimensions and arbitrary equal trailing
dimensions; it imports only NumPy and dataclasses. Invalid, nonfinite and
appreciably input-asymmetric tensors are rejected. `quadratic_current` and
`cubic_power` supply the field contractions. The benchmark adapter imports the
existing raw evaluator and independent T001 scalar-index diagnostic, without a
geometric answer or a second Kubo trace implementation. Full source and a
task-specific diff are included.

## Freeze and executed checks

`T002_DESIGN_FREEZE.json` was persisted at
2026-10-19T02:35:14.810995+00:00 before the tests or response samples. Its
file SHA256 is `c21b6a7748eec3b76137519337594c81105755b05cccacfcadb9670dc2e24275`.
It contains exact models/config, seed 20261018, PCG64 fields, fixed k points,
unitary, energy shift, thresholds, source hashes and cache identities. There
are eight random fields in each of dimensions 2/3/4, plus four explicit 2D
fields. All original settings and thresholds remained unchanged.

- Six unique tests passed; seven test executions include one targeted repeat.
- All 765 pipeline checks passed; no scientific gate failed.
- Synthetic batched dimension 2/3/4 tests saved 103 algebra residuals.
- Physical pointwise/mean projection checks saved 480 residuals.
- Raw checks: 20 scalar-index x;xy comparisons, 40 direct raw exchange
  comparisons, and 20 Hxy/Hyx comparisons across the frozen point bank.
- Basis/shift controls: 120 comparisons covering raw, Ohmic and Hall tensors.
- UI inversion null: 48 component checks across N12/N20 and all three tensors.
- All 16 U1/U2 fixed-point signal samples passed; no parameters were selected
  using their outcomes. No new final holdouts were opened.
- Ten primary conditions and the single predeclared U1 N12, mu=-2.9,
  Gamma=0.28 condition completed, with the latter strictly after primary gates.

| Check | Largest observed residual | Prescribed gate |
|---|---:|---:|
| Synthetic algebra, normalized | 5.95718498e-16 | 1e-12 |
| Physical projection, normalized | 9.96013613e-16 | 1e-12 (power: 1e-11) |
| Decomposition, normalized | 1.28865036e-16 | 1e-12 |
| Hall power, normalized | 3.40779793e-16 | 1e-11 |
| Raw x;xy eigenbasis, relative | 1.30063056e-14 | 1e-10 or absolute 1e-11 |
| Constant orbital covariance, relative | 6.78025155e-14 | 1e-10 or absolute 1e-11 |
| Common energy shift, relative | 3.22245763e-15 | 1e-10 or absolute 1e-11 |
| UI inversion, absolute | 1.74181657e-14 | max(1e-11, 1e-10 raw scale) |

Raw and contact exchange residuals were exactly zero. Maximum independent
x;xy absolute error was 5.82645043e-13.
The maximum UI normalized residual was 1.82726707e-16.
Minimum sampled gap was 2.88, above 1. Signal
ratios abs(H_yxx)/RMS(raw) ranged from 0.0055350826 to
1.1663722, against 1e-8. CSVs record individual scales,
thresholds and errors, including values that are not close to zero.

## Preserved test-quality repair

Post-run inspection found that the recovered test labelled `missing_exchange`
removed one ordering **and halved Hxy**. Its passing result did not isolate the
exchange sensitivity. The initial source, three original mutation rows, full
test output, frozen design and physical response arrays are preserved unchanged.
`REPAIR_01_FREEZE.json` records the diagnosis and new hashes prospectively.

One allowed repair changed this mutant to `Hx GR Hy + Hxy`, retaining the full
contact. Only the same frozen seed-913 mixed-source test was rerun. All three
isolated mutations were detected: missing/doubled Hxy changed the reference by
0.04956771920334; missing exchange changed it by 0.22647836762236. The unchanged
detection threshold was 4.784177393098637e-7. The accounted runner also now retains
an explicitly diagnosed repair even when the original test process passed.
No physical pilot, original algebra test bank or grid response was repeated.

## Scientific limitations and negative evidence

This checkpoint validates a T=0 **operational Hall-projected label** under the
chosen source convention. The main-text/S1 versus S8 normalization discrepancy
remains unresolved. T001 finite-temperature quadrature failed: GL96/GL128
relative error 0.66206936, absolute error 26.719782. That evidence is copied into
`upstream/T001_failed_finite_temperature/`; no finite-T repair was attempted.

Hall means remain mesh sensitive. At Gamma=0.18:

| Control | mu | Hall y;xx mean N12 | Hall y;xx mean N20 |
|---|---:|---:|---:|
| U1 | -2.90 | +0.000797256598 | -0.025742860275 |
| U1 | -3.35 | +0.026070942766 | -0.003625108601 |
| U2 | -3.05 | +0.045220253080 | -0.030266794914 |
| U2 | -3.50 | -0.045845099826 | +0.001261364061 |

All four active means change sign. No continuum or clean-limit conclusion is
warranted. The optional Gamma=0.28 U1 N12 Hall mean is +0.002216198361, a single
sensitivity condition rather than a broadening extrapolation. No convergence
plot is presented because this task authorizes only these sensitivity checks.
Pointwise algebra and basis agreement cannot establish BZ integration accuracy.
Constant orbital U(2) invariance does not establish momentum-dependent basis
covariance. No geometric formula, disorder/vertex correction, coefficient
tomography, regression or symbolic result is claimed.

## Artifacts, preservation and accounting

`full_tensor_components.csv` has 264 rows: 11 conditions x 3 tensor types x 8
components. The twelve compact NPZs contain all raw/Ohmic/Hall grid and
fixed-point arrays. `array_metadata.json` defines axes/shapes and the BZ mean.
All required diagnostic CSVs, original `metrics.json`, final
`summary_metrics.json`, commands/merged stdout-stderr, configs, versions,
source snapshots, diff, before/after Git status, state and ledger are included.
`EXECUTED_COMMANDS.md` records the five commands that actually ran. The completed
live task is closed against replay; neither reproduction nor a new task is
implicitly authorized.

All 3727 preexisting output files and
168 preexisting qgeom source files are
hash-preserved. The 103522 old ledger bytes remain an exact prefix.
All STARTED events have terminal records. The repository retains its prior
dirty changes and HEAD `edca66cc4f58d46df071b1d411eeab4a939c902a`; no commit, push or merge
was performed. Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3 were already available.
Execution used CPU, two numerical thread limits and one worker, without installs
or extra agents. Filesystem packaging and static inspection are outside the
defined scientific/test subprocess ledger.

Task use: **4.430609200033 / 100 seconds**, five accounted commands,
one diagnosed repair, every command below 30 seconds.
Project cumulative use: **714.865776000237 / 900 seconds**;
remaining **185.134223999763 seconds**. No budget was reset or increased.
U1/U2/UI remain exposed calibration models; the exposure register records no
new untouched Hamiltonian tests. Old QCNM gates and prior task states are retained.

## Proposed next experiment — not executed

After review of the source convention and T002, consider a separately bounded
T=0 integration-convergence study of the frozen Hall tensor, with mesh/broadening
choices and acceptance gates fixed prospectively. Resolve integration stability
before interpreting an integrated Hall coefficient or opening geometric discovery.
No such study is authorized by this return.
