# Return - Q1_2B_T001, version 1.0

Status: **READY_FOR_REVIEW**. Q1_2B stage 1 is not scientifically accepted.
Prior state 11 -> authorization 12 -> returned state 13. Historical CP4 acceptance
was incorporated only after matching its archive, code, selection, plan and exposure hashes.
Accepted historical checkpoints: [1,2,3,4], within their original absorption scope.

Task SHA-256: `bc919c7445bbd977eeb6f768c31f61bec6de371ed9f269b3081877421d547ee3`.
Source PDF SHA-256: `a73c7222c0b8c1c33162d97ba730330aefc56e3f1730c34b470434f653831dbb`.
Evaluation-plan SHA-256: `2d05e4432678adb0342f0584042e34dbf482fed8ce6b684e289c1a58d9415f89`.
Executed-source digest: `3b53e193e90a999578ca281c32367410da46dfe24a2435a241cca62eaf7aeb3c` (component hashes in provenance.json).

## 1. What actually ran

One control probe and one shared science batch completed all nine model/grid
blocks, 63 model/grid/q configurations and numerical eigensolves, and 64,512 base
momentum rows. The order was N=32,64,128, C0/CX/CY within each grid, then
q=0,+0.02,-0.02,+0.01,-0.01,+0.005,-0.005 within each block. Eight unittest
tests and all 2207 recorded checks passed. Zero repairs, repeats,
fits, coefficient updates, extra cases, old-suite reruns or neural runs occurred.
All requested coverage is complete; incomplete_coverage is empty.

Science attempt science-01 / c5e1f9e839ce41bb93fbdf8f00ca76e9 ran
2026-10-15T16:42:50.748467+00:00 through 2026-10-15T16:42:58.904914+00:00 UTC. The raw parent and
child commands, environment, logs and solver-call audit are included.
No new dependency was installed. No scientific plots were requested or generated.

## 2. Scientific result

**Measured:** source_match=true. The direct Kubo derivative agrees with the
separate analytic source comparison with maximum full-grid relative L2 error
7.337698121e-16. The largest prescribed finest-q error is 0.003697%
(limit 0.05%). The largest N128 projector/feature error is 1.017734%
(limit 2%). All measured errors decreased with the prescribed refinements.

**Source-defined:** the observable is the coefficient of i*q_x in the symmetric
xy/yx part of the manuscript's reduced static interband paramagnetic Eq. (12).
The current uses midpoint routing while the occupied momentum remains anchored
at k. K_A(0)=-Omega and K_A'(0)=0 are controls. This is not the completed static
symmetric conductivity or a nonzero first-order Hall law.

**Derived comparison, not a fit:** Y_src=Phi1-Phi2-Phi3, with
Phi1=(Sx/Delta)*gxy, Phi2=(Sy/Delta)*gxx, Phi3=partial_x(gxy).
The constants [1,-1,-1] were supplied as a fixed diagnostic. No coefficients
were estimated. The three calibration controls establish feature nontriviality,
not held-out generalization, basis discovery, or unrestricted uniqueness.

## 3. Evidence table

R(a,b)=||a-b||_2/||b||_2 across the entire momentum grid. The following are
relative errors in percent. metrics.json and checks.csv retain unrounded values,
reference norms, absolute RMS/max errors, q-step ratios/orders and all checks.

| Case | N | gxx | gxy | Dx(gxy) | Omega | Y_src_FD | Y_delta(0.005) |
|---|---:|---:|---:|---:|---:|---:|---:|
| C0 | 32 | 5.111597 | 3.204613 | 14.593088 | 4.983273 | 14.593088 | 0.003618 |
| CX | 32 | 5.111597 | 3.204613 | 14.593088 | 4.983273 | 14.570872 | 0.003607 |
| CY | 32 | 5.111597 | 3.204613 | 14.593088 | 4.983273 | 13.981770 | 0.003697 |
| C0 | 64 | 1.328573 | 0.799652 | 3.978419 | 1.289703 | 3.978419 | 0.003615 |
| CX | 64 | 1.328573 | 0.799652 | 3.978419 | 1.289703 | 3.972282 | 0.003604 |
| CY | 64 | 1.328573 | 0.799652 | 3.978419 | 1.289703 | 3.808750 | 0.003695 |
| C0 | 128 | 0.335490 | 0.199729 | 1.017734 | 0.325302 | 1.017734 | 0.003615 |
| CX | 128 | 0.335490 | 0.199729 | 1.017734 | 0.325302 | 1.016159 | 0.003604 |
| CY | 128 | 0.335490 | 0.199729 | 1.017734 | 0.325302 | 0.974133 | 0.003695 |

Observed q convergence orders: 1.999459 to 1.999870; grid
orders: 1.875018 to 2.002706. The coarse-grid derivative error
is about 14.6%; it is retained and decreases to about 1.018% at N128. The gate is
on the finest grid, not a claim that every coarse feature is within 2%.

| Gate | Recorded checks | Status |
|---|---:|---|
| preflight | 37 | PASS (complete coverage) |
| safety | 252 | PASS (complete coverage) |
| algebra | 1215 | PASS (complete coverage) |
| imaginary | 63 | PASS (complete coverage) |
| spot | 15 | PASS (complete coverage) |
| source | 24 | PASS (complete coverage) |
| parity | 279 | PASS (complete coverage) |
| gauge | 189 | PASS (complete coverage) |
| scalar | 36 | PASS (complete coverage) |
| q_accuracy | 18 | PASS (complete coverage) |
| grid_accuracy | 30 | PASS (complete coverage) |
| nontrivial | 3 | PASS (complete coverage) |
| integrity | 28 | PASS (complete coverage) |
| storage | 18 | PASS (complete coverage) |

N128 independent-control feature RMS values:

- C0, Phi3: 0.0185282831805755 > 1e-8.
- CX, Phi1: 0.001072530352779014 > 1e-8.
- CY, Phi2: 0.00617143449694742 > 1e-8.

## 4. Independent verification

q1_kernel.py constructs H, Jx, Jy, Hxx and Hxy directly and diagonalizes H
numerically. Ordered amplitudes are checked against independent matrix traces.
The direct derivative differentiates the upper spectral projector and energy
denominator before any geometric rewriting. This module imports no geometry or
analytic diagnostic. Finite-q values use actual shifted momenta and independent
signed contractions, without interpolation or extrapolation.

q1_geometry.py forms numerical occupied projectors and centered periodic
differences, including a further difference of numerical gxy. Its spectral
factors are calculated separately using eigenvector diagonal current elements.
q1_diagnostic.py uses analytic normalized-d derivatives only for diagnostics.
The old scientific modules are byte-identical.

Largest scaled algebraic residual: 2.118707119e-15; gauge residual:
6.904911096e-16; scalar-geometry residual: 8.586881206e-15;
imaginary residual: 5.654319434e-16. All are <=1e-10. Expected-zero
tests use max-absolute residual / max(1,max|comparison arrays|); both the raw
residual and scale are saved. Nonzero source comparisons use full-grid relative
norms; zero reference norms would stop execution.

Gauge phases use NumPy PCG64 seed 2026, drawn once in N32 case/q/C-order
(kx,ky,band) order. q0 reuses the same rotated base vectors; all shifted vectors
receive independent phases. No gauge check triggers an eigensolve.
Witnesses retain actual H/J/Hessian/eigenpair/P/Q/Qx/F/F-prime values from the
two exact spot checks and all origins, with explicit real/imaginary encoding.

Measured over all prescribed base/shifted configurations: minimum direct gap
2, minimum distance to mu
0.9843153578627554, and minimum absolute
cross-band denominator 1.995400240030825.
These measurements exceed the 0.5/0.25/0.5 stop thresholds. The analytical lower
bounds in the input notes remain separately labeled; no model was rejected.

## 5. Resource accounting

Science subprocess: 8.152869800 s.
Control subprocess: 1.005275000 s, including startup and
termination overhead; its intentional timeout was 1.0 s. Task total:
9.158144800/90 s; remaining 80.841855200 s. Project total:
78.985890300/600 s, preserving the prior 69.827745500 s;
remaining 521.014109700 s. Editing, source-PDF inspection and administrative
packaging are separate from numerical/test/control subprocess time.

The runner enforced the 45-second science cap, remaining cumulative budgets,
project lock, one-worker Windows Job Object containment, seven thread environment
caps of two set before numerical imports, persistent STARTED/terminal events and
duplicate-success refusal. The legacy control-success marker says CP2_CAPS_OK;
the probe also explicitly asserts QGEOM_TASK_ID=Q1_2B_T001.
Measured science PeakWorkingSetSize: 104173568 bytes.
The 2 GiB memory target is advisory. Repair cycles: 0/1. AI usage: unavailable;
wall time is not model usage or a monetary limit.

Pointwise arrays occupy 6716438 compressed bytes.
Final archive/new-task/project size gates are checked in the sibling
Q1_2B_T001_return.validation.json: <=10 MiB / <=32 MiB / <=100 MiB.
resource_accounting.json records the pre-seal inventory. No old evidence was
removed. Generated PDF preview PNGs were removed after visual inspection.

## 6. Reproduction and changes

Actual successful commands from the existing project root:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T001 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T001 --phase science
```

These document completed execution; do not reset budgets or rerun valid evidence.
Python 3.13.1, NumPy 2.2.2, standard-library unittest,
Windows-11-10.0.26100-SP0. No SciPy, PyTorch or plotting dependency is used.

New scientific files are q1_kernel.py, q1_geometry.py, q1_diagnostic.py,
q1_evaluate.py, tests/test_q1_2b.py and configs/Q1_2B_T001.json. run_task.py adds
one registry entry and the new decisive-stop names. prepare_q1.py and
package_q1.py are administrative only. changes.diff contains the actual edits;
executed_source/ matches every frozen execution hash. The pre-existing untracked
project was preserved; no Git commit was fabricated.

arrays/ contains nine actual compressed pointwise datasets with C-order grids.
Scalar grid fields have shape (N,N); Phi_FD/Phi_diag and Y_delta have shape
(N,N,3), last axis ordered as documented in the config. Y_K, KA0 and Y_delta
are complex128; numerical and diagnostic feature columns are float64.
N and case_id are scalar metadata. Full per-field shapes/dtypes and content hashes
are in metrics.json, alongside NPZ hashes and original local paths.

Nine base eigenpair/F/G NPZ caches remain under workflow/work/Q1_2B_T001/cache/.
They are not duplicated in the review packet. All 54 shifted raw eigenpair/F/G
blocks were streamed and released; their files do not exist. The raw-cache
manifest records their actual in-memory C-order hashes/shapes/dtypes with
storage=streamed_not_retained and path=null. Finite-q results and the required
pointwise Y_delta arrays are preserved. No nonexistent cache is claimed.

## 7. Failure analysis and integrity notes

No scientific failure or implementation repair occurred. The intentionally
terminated control probe is charged and kept separately. An administrative
MiKTeX text-extraction attempt could not initialize in the sandbox; bundled
Poppler rendered the source successfully. Initial temporary previews were
ephemeral and were regenerated in the task directory. These actions performed
no numerical physics. One patch attempt had an unmatched README context and
was corrected before the plan freeze; it made no partial changes.

All 794 old files outside the five declared mutable administrative
paths retained their hashes. The old ledger is an exact prefix of the final
append-only ledger, with no unmatched starts. The CP4 exposed-test log and
selection remain unchanged. CP4's supplied acceptance was incorporated only
after historical evidence matching; no new-branch acceptance is asserted.

## 8. State and proposed next step

Returned state version 13 marks Q1_2B_T001 READY_FOR_REVIEW and keeps the active
task as the completed ticket pending review. Historical accepted checkpoints,
budgets, immutable old data, and exposed-test status persist. Before-state,
authorization-state and after-state/ledger snapshots are included.

Retain the frozen plan, source snapshot, all nine pointwise arrays and local
base caches. The next action is online review. If accepted and separately
authorized, the supplied roadmap proposes fitting three coefficients from the
saved pointwise arrays, with no new physics needed. That fit is not authorized
or implemented by this return. Local execution stops here.
