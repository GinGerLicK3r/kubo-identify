# XIANG_FF_T001 — Finite-frequency raw observable + generic coefficient tomography (reorg-aware revision)

**Task ID:** `XIANG_FF_T001`  
**Version:** `2.0`, **supersedes** the original Xiang T001 handoff.  
**Status:** PROPOSED; forwarding this ticket authorizes exactly this local task.  
**Return:** `XIANG_FF_T001_return.zip`.  
**Scientific scope:** `q=0` finite-frequency response; **no** first- or second-order external-q calculation.

## 0. Mandatory preflight, no duplication

Inspect the live repository, current `AGENTS.md`, `workflow/state.json`, cumulative budget ledger, README, tests and current branch before changing anything. Confirm that the delivered reorganization is present and compatible with the actual source files. The uploaded reorg return says `READY_FOR_REVIEW` and has 18 passing tests; that does not prove the live remote checkout matches it. If the reorg is not in the local checkout, or is in conflict with new user edits, **return BLOCKED**—do not merge/reorganize anew as part of this task.

Preserve all historical accepted/failed Q1 and Mitscherling artifacts and the cumulative ledger. Never rerun completed large experiments. Do not begin other queued benchmarks, symbolic distillation, smooth functional learning or neural training.

Actual APIs and source paths are recorded in `REORGANIZATION_EVIDENCE_AND_API_MAP.md`. Use those APIs, not the hypothetical `BenchmarkSpec(...)` pseudocode in the old handoff.

## 1. Scientific question

Can a *new* source-faithful AC density-matrix `RawObservable` produce two real pointwise sine-quadrature targets on noncrossing two-band Hamiltonians, and can the **existing** generic coefficient-tomography engine measure their structural coefficients without using Xiang's final quantum-metric formula?

The new physics is finite **temporal** frequency \(\omega\), not spatial momentum \(q\). The new software needed is a reusable Liouville linear-response backend and a generic harmonic extractor. All regression/tomography and spectral geometry machinery remains unchanged.

## 2. Source and exact observable

Use the arXiv-v3 version of Xiang et al. (2024), **microscopic Eqs. (5)–(7)** only (see `SOURCE_EQUATIONS_AND_CONVENTIONS.md`). The paper begins from a quantum Liouville equation; don't relabel it a raw Matsubara Kubo kernel.

For drive \(E_\alpha(t)=E_0\cos(\omega t)\) and \(\hbar=e=1\), reconstruct the linear microscopic current

\[
\frac{j_\beta(t)}{E_0}
=\operatorname{Re}[\chi_{\beta\alpha}(\omega)e^{-i\omega t}]
=A_{\beta\alpha}\cos\omega t+B_{\beta\alpha}\sin\omega t.
\]

Extract the two independent configurations through **the same raw backend and extractor**:

\[
Y_{xx}(\mathbf k,\omega)=B_{xx}(\mathbf k,\omega)/\omega,
\quad
Y_{Sxy}(\mathbf k,\omega)=\frac{B_{xy}+B_{yx}}{2\omega}.
\]

Do not infer the value/sign of either coefficient from the published geometry formula. The expected target is a real scalar, while the raw microscopic susceptibility is complex and both cosine/sine components must remain accessible for diagnostics.

Fixed physical assumptions:

```
2 bands; spatial dimension 2; q = (0,0)
mu = 0; T = 0; lower occupied, upper empty for every k
e = hbar = k_B = a = 1
omega > 0; on full BZ omega/min_gap <= 0.60
primary eta=0 after nonresonance checks; auxiliary eta>0 only for convergence
```

The diagonal intraband occupation-gradient part of Eq. (6) vanishes in this insulating control; document it without pretending it is absent in the general density-matrix equation.

## 3. Reusable raw response implementation (genuinely NEW)

Allowed generic additions, with names adapted only when necessary:

```
src/qgeom/observables/liouville.py
src/qgeom/observables/harmonics.py
```

### L1 — band-harmonic route

Evaluate the two electric-field harmonics \(\omega_1=\pm\omega\) from Eq. (6) using energies, occupations, interband dipole vertices and denominators, then contract with bare current \(J_\beta\) according to Eq. (7). For nondegenerate bands reconstruct interband dipoles from

\[
v_{nm}=i(E_n-E_m)r_{nm}.
\]

Do not construct or call quantum metric or Berry curvature. Verify indices, signs, E0/2 amplitude factors and complex conjugation explicitly. Save complex \(\chi\), not only the sine projection.

### L2 — independent Liouville-superoperator route

In the **original orbital/pseudospin matrix basis**, construct the first-order source from the electric-dipole commutator with the equilibrium density matrix and solve the linear matrix equation

\[
(\omega+i\eta-\mathrm{ad}_H)\rho_{+}^{(1)}=\mathcal S_\alpha
\]

with the same Fourier convention and corresponding \(-\omega\) equation. Contract the raw current vertex \(J_\beta\). The code must explicitly document the definition/sign of \(\mathcal S_\alpha\) derived from Eq. (5), and must not get its answer by calling L1 or the geometry path. It may share H, analytic J, occupations and bare dipole conversion with L1.

**Do not treat simply rewriting the same band denominators as an independent L2 implementation.** Check the orbital-space matrix/superoperator route against L1 at several frequencies and tensor components.

### Generic harmonic extraction

A small, separately tested helper should accept a complex response amplitude and a declared time convention, then return cosine and sine coefficients and optional safe division by nonzero \(\omega\). A generic string/enum input for quadrature/tensor projection is fine. It must not import Xiang, geometry or discovery code.

### Xiang adapter only

Add `src/qgeom/benchmarks/xiang_2024_ff/{__init__.py,models.py,observable.py,structures.py,calibration.py}` as needed. `XiangFiniteFrequencyObservable` must satisfy the **existing** `RawObservable.evaluate_pointwise(model,state,config)` + `.tensor_metadata()` protocol. Its metadata must declare the equation source, \(\omega\), time/phase convention, tensor component, filling, \(\eta\), units and \(q=0\). Frequency is a **spectral coordinate** supplied through `PointState` or the band-state context, not an invisible global variable.

## 4. Independent structure path (REUSE existing)

Use `qgeom.core.bands.diagonalize_state` and `qgeom.geometry.projectors` spectral derivatives to obtain \(g_{xx},g_{yy},g_{xy}\) and band velocities. Put Xiang-specific `StructuralChannel` declarations in the benchmark adapter, with **no** energy-function multipliers:

```
XX channels (4):
  gxx
  gxx + gyy       # trace metric decoy
  (d_x E_plus)^2
  (d_x E_minus)^2

SXY channels (3):
  gxy
  (d_x E_plus)*(d_y E_plus)
  (d_x E_minus)*(d_y E_minus)
```

Record that a channel such as `trace_metric` is linearly dependent on a hypothetical simultaneous `gxx,gyy` triple; **do not add gyy as another column alongside all three**. Enforce real feature columns via the existing `StructureGrammar` and no source-derived coefficient functions.

No \(\Delta\), \(\omega\), inverse-gap, frequency denominators or known spectral coefficients may be multiplied into a geometric channel before tomography.

## 5. Frozen small periodic pilot

Use the same 2D periodic two-band model infrastructure with analytic \(J_x,J_y\). The Xiang adapter may define a *benchmark-only* mixed-harmonic Pauli Hamiltonian; don't copy an entire physics solver or import the Q1/Mitscherling benchmark adapter as a dependency.

For all three fixed calibration models (parameters in the JSON config),

\[
H(\mathbf k)=d_0I+d_x\sigma_x+d_y\sigma_y+d_z\sigma_z
\]

with

\[
\begin{aligned}
d_0&=a\sin k_x+b\sin k_y+c\sin(k_x+k_y),\\
d_x&=t_x\sin k_x+u\sin(k_x+k_y),\\
d_y&=t_y\sin k_y+v\sin(k_x-k_y),\\
d_z&=m+z_x\cos k_x+z_y\cos k_y+z_m\cos(k_x+k_y).
\end{aligned}
\]

The config values satisfy \(d_z\ge m-|z_x|-|z_y|-|z_m|>1.5\) and \(|d_0|<d_z\), so all models have a global gap around \(\mu=0\). Check numerically; do not replace a failing model after seeing the response.

Use periodic \(N=24\), \(k_j=-\pi+2\pi j/N\), endpoints excluded. Set exactly 3 frequencies per model:

```
omega/min_observed_gap = 0.10, 0.35, 0.60
```

For `xx` and `sym_xy`, compare L1 and L2 pointwise and integrated diagnostics. Source and structure paths stay separate. The integrated transverse signal may vanish by symmetry; this is not a failure if the pointwise checks pass.

## 6. Isospectral local-current-jet tomography using EXISTING solver

Use `qgeom.core.model.MatrixJetModel` (or the actual equivalent) with \(H_0=\operatorname{diag}(E_-,E_+)\) and a predeclared Hermitian \(J_x,J_y\) jet bank. These are local Taylor jets of smooth two-band Hamiltonians. For fixed energy pair and \(\omega\), vary diagonal and offdiagonal current entries independently. The metric on the structure side follows from the existing spectral-projector derivative, not from the label code.

Use exactly the **8 frozen `(E_minus,E_plus,omega)` triples** in the accompanying JSON config. Use **12 deterministic jets per tuple**, chosen before raw-label evaluation, and two disjoint 6-jet subsets. The bank generator/seed and design-only conditioning preflight are in the fixed config. The subsets must have full column rank for the 4-column XX and 3-column SXY designs.

A fixed candidate jet bank may be screened using **only the structural matrices** to choose a well-conditioned 12-jet subset. This is allowed because no raw Kubo labels have been seen; save the selection and its hash before any label computation. Do not optimize/reselect jets after observing coefficient values or response errors.

Reuse `qgeom.discovery.tomography.tomograph_coefficients` with exact shapes:

```
y       : (8,12)               # for each tensor projection
G_xx    : (8,12,4)
G_symxy : (8,12,3)
spectral_coordinates: {'E_minus':(8,), 'E_plus':(8,), 'omega':(8,)}
group_ids: 8 distinct IDs
subsets: list(range(0,6)), list(range(6,12))
```

If structure columns are scaled to make conditioning meaningful, calculate scales from the **structure bank alone**, preserve them and restore physical coefficients. Do not mean-center channels. The generic tomography module itself should remain unchanged.

Predeclared gates on each spectrum/tensor case:

```
full rank and each half-jet subset full rank
condition number (scaled design) <= 25
raw label reconstruction relative L2 <= 1e-10
half-jet coefficient relative disagreement <= 1e-8
near-zero output/coefficients: use existing absolute fallback, report its scale
```

Do not compare extracted coefficients against Xiang Eqs. (8)–(13). This ticket measures numerical coefficients only; there is **no** spline training, dependency selection or final Hamiltonian test.

## 7. Integrity checks

Preserve the original unmodified `qgeom.observables.kubo.symmetric_dc_integrand` and Q1 raw-label code. Run **new, narrowly scoped** tests for:

1. L1 vs L2 complex susceptibility across signed subgap frequencies and both tensor projections: relative L2 <=1e-10 (fallback absolute near zero).
2. Harmonic time reconstruction for at least phases \(0,\pi/2,\pi,3\pi/2\), residual <=1e-10.
3. \(\chi(-\omega)=\chi(\omega)^*\) at \(\eta=0\), under the recorded sign convention.
4. Gauge-phase changes leave labels and metric unchanged, <=1e-10.
5. Spectral-projector metric vs interband implementation, <=1e-10.
6. Hermiticity and gap/filled-band assertions; no in-resonance denominator.
7. A commuting-current/zero-interband-coupling control has zero sine response within tolerance.
8. A small \(\eta\to0^+\) diagnostic on exposed controls has measured convergence; no regulator-based fit.
9. Transitive import-boundary audit including new Xiang raw adapter and generic response helpers; no raw path to geometry/discovery.
10. The same actual `build_discovery_dataset` + `tomograph_coefficients` functions are used for Xiang and can still be invoked for an existing Q1/DC adapter through a cheap existing smoke fixture (no full re-run).

A failed crosscheck is a scientific STOP, not a reason to loosen accuracy thresholds or adjust signs to source formula.

## 8. Source and provenance chronology

1. Preflight live source, git branch, cumulative ledger.
2. Freeze response conventions, periodic model params, 8 spectral triples, 12-jet design/selection algorithm, and test thresholds into manifests **before** response evaluation.
3. Implement generic Liouvillian and harmonic helpers plus Xiang adapters.
4. Compare the two raw implementations on tiny control matrices.
5. Run bounded periodic and tomography calibration only if numerical integrity gates pass.
6. Save measured coefficients, singular values and failures. Return, stop.

Never use final paper formula as a fitting target. No fresh M9/M10, old Q1 exposed sets, or global experimental test split is consumed by this calibration.

## 9. Scientific resource policy — SUPERSEDES v1

Reorg return ledger at archive time:

```
579.430639400 / 600 numerical/test seconds
20.569360600 seconds remaining
```

The live ledger is authoritative; it may be larger now. Additional authorization for this ticket:

```
scientific + test subprocess wall time: <= 16 seconds total
per command: <= 10 seconds
project cumulative numerical/test ceiling: 600 seconds
workers: 1
numerical threads: <=2
repair/rerun cycles after first attempt: <= 1
```

Use `scripts/run_framework_checks.py` with new never-reused output labels for every scientific/test command. All failed commands count. Editing, reading documentation, hashing and packaging do not justify deleting/restarting old ledger entries. Do not run the original 18-test full regression again unless a new task/budget specifically permits it; reuse recorded outputs and run only new targeted tests.

If `live remaining < planned command timeout`, or the task cannot complete all required gates inside its authorization, **return `BUDGET_STOP` with partial evidence**. The correct response is to ask Wen for a separately authorized additional budget, not to silently relax tests or call the refactor a fresh 600-second project.

Do not install dependencies or push/merge GitHub branches in this task.

## 10. Required return

Return one compact archive `XIANG_FF_T001_return.zip` containing:

- `report.md` with `READY_FOR_REVIEW`, `FAILED`, `BLOCKED`, or `BUDGET_STOP`;
- `SOURCE_MAPPING.md`: exact microscopic Eq. (5)–(7) mapping, matrix indices, source and Fourier conventions;
- `RAW_RESPONSE_CONVENTIONS.json` and source/hash manifest;
- `PERIODIC_CALIBRATION_FREEZE.json` and `LOCAL_JET_BANK_FREEZE.json` created before labels;
- changed source code/tests or code diff, plus `GENERIC_API_CHANGE_JUSTIFICATION.md` for each generic change;
- `raw_backend_crosschecks.csv`, `harmonic_checks.csv`, `spectral_geometry_checks.csv`;
- `periodic_calibration.csv` and `tomography_coefficients.csv` if executed;
- `tomography_rank_condition.csv` and scaled-column metadata if executed;
- common-runner reuse assertion and import-boundary test output;
- exact commands/logs, dependency versions, git HEAD/status, updated cumulative budget ledger;
- missing gates and one proposed next step (not execution authorization).

No source-answer comparison and no smooth coefficient-function learner runs in this task.

**Stop after this task.**
