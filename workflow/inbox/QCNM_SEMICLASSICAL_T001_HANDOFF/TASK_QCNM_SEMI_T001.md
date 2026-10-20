# TASK_QCNM_SEMI_T001 — Reusable semiclassical construction + blind quadratic orbital-magnetization feasibility

Version `1.0`; status `PROPOSED`, authorized only when forwarded by Wen.

## Scientific objective

Show that the **existing**, observable-independent quantum-geometric discovery pipeline can accept **semiclassical/kinetic** raw labels without requiring a second discovery engine. The case study is electric-field-induced quadratic **orbital magnetization**, in the specific noninteracting wave-packet-plus-relaxation-time semiclassical approximation of Qiang *et al.* (2026).

We seek a band-/momentum-resolved coefficient of a uniform DC electric field, initially `M_z` from `E_x^2`, with the construction, order of limits, distribution model, and magnetic-moment definition explicit. All final geometric formulae from the paper are **answer keys to be withheld until an online post-freeze comparison**.

The candidate geometry is limited to the following four **primitive families**:

\[
\{g_{ij},\ \Omega_{ij},\ \partial_{k_l}g_{ij},\ \partial_{k_l}\Omega_{ij}\}.
\]

`Omega` means **Berry curvature**, not drive frequency. Component indices and permitted contractions are determined by tensor symmetry and the chosen `M_z; E_x,E_x` observable; source-final contractions may not be imposed.

## PRECONDITION: read the actual repository

1. Inspect git status, existing `AGENTS.md`/project instructions, code, tests, state, budget ledger and hashes. Preserve all historic experiments; do not reset the repository.
2. Reuse the latest authoritative modules: `qgeom.observables.base.RawObservable`, `qgeom.discovery.pipeline.build_discovery_dataset`, `qgeom.discovery.grammar.StructureGrammar`, `qgeom.discovery.tomography.tomograph_coefficients`, `qgeom.geometry.projectors`, `qgeom.discovery.symbolic`, `qgeom.validation.*`.
3. Inspect the actual current implementation before deciding names; the code map in the enclosed `REUSE_API_AND_FILES.md` is guidance, not a license to duplicate scientific code.
4. Do not push to GitHub without a separate instruction.

## Stage 0 — physics-source feasibility (mandatory hard gate)

The main article states that its chosen semiclassical magnetization construction sums an **electric-field-corrected orbital moment** against a **nonequilibrium distribution**. The distribution is treated by Boltzmann transport; the corrected moment requires a wave-packet calculation.

The allowed raw observable for this benchmark is schematically

\[
M_z(E_x)=\int_{\rm BZ}[dk]\sum_n\widetilde m_{z,n}(\mathbf k,E_x)\,f_n(\mathbf k,E_x).
\]

The corrected moment must be defined from the **centered field-dressed wave packet**, for electron charge `-e`, with consistent orbital embedding/position convention:

\[
\widetilde{m}_{z,n}=-\frac e2\operatorname{Re}\langle \widetilde W_{n\mathbf k}(E)|[(\hat{\mathbf r}-\widetilde{\mathbf r}_c)\times\hat{\mathbf v}]_z|\widetilde W_{n\mathbf k}(E)\rangle.
\]

This is the *microscopic definition of the observable*, **not the target geometric formula**. The position operator cannot be replaced by an arbitrary diagonal element of a Bloch-state matrix. The **field-induced correction to the packet center** must be included.

Before writing scientific label code, record in `RAW_MOMENT_FEASIBILITY.md`:

- the actual operator/wave-packet prescription used, bibliographic/equation provenance, and electric-field gauge;
- how `|W(E)>` and its field-dependent center are obtained from `H` independently of `g`, `Omega`, `partial g`, `partial Omega` and the paper's final response equation;
- the perturbative order retained in `m(E)` and `f(E)`, and which cross terms make up the requested `E_x^2` coefficient;
- whether the computed object is the **paper's specified semiclassical magnetization**, a defined truncated sector, or a broader physical orbital magnetization (do not conflate them);
- the current/position normalization, spinless/TR assumptions, occupation/collision model and limits.

**STOP/BLOCKED condition:** If the wave-packet correction is only available to the implementer through an already geometrically reorganized final response (e.g. a preassembled metric derivative or Christoffel expression), or its physical center cannot be defined consistently, do **not** generate `y_raw` from that formula. Return `BLOCKED_MICROSCOPIC_MOMENT` with a small source gap report. Do not replace it with a guessed orbital moment, a bare Berry-curvature formula, or a Kubo response of a different preparation.

The appendix/supplemental material is not bundled in this handoff. Fetching/using it requires explicit source logging. It may be inspected for the **operator-level wave-packet construction**, but copying a final geometric magnetization integrand is prohibited. Do not assert the appendix was verified if unavailable.

## Stage 1 — generic construction interface (once Stage 0 passes)

Implement an extensible construction protocol (details in `REUSE_API_AND_FILES.md`):

```python
class ResponseConstruction(Protocol):
    def evaluate_pointwise(self, model, state, observable, config) -> np.ndarray: ...
    def metadata(self) -> Mapping: ...
```

The adapter must preserve the existing `RawObservable.evaluate_pointwise(model,state,config)` API; e.g. a `ConstructionBackedObservable` wrapper delegates to a construction. Do **not** modify the tomography, dependency/spline or symbolic solvers for semiclassical-only special cases.

Build generic semiclassical tools for:

- uniform steady-state Boltzmann transport with a specified collision operator (RTA for this benchmark), including deterministic field-order extraction;
- gauge-consistent wave-packet orbital-moment evaluation from the microscopic definition, not from target geometry;
- assembling a selected field/tensor component with stated normalization into a `RawObservable` result;
- recording source-theory metadata (`construction_type`, `collision_model`, `field_order`, `fields`, `position_convention`, `observable`, `tau`, `mu`, `T`, units, wave-packet order).

No new discovery solver is allowed. Unit tests should demonstrate that both an old Kubo adapter and the new semiclassical adapter call **the same** `build_discovery_dataset` / tomography functions.

## Stage 2 — quadratic response calibration

Work in units `hbar=e=k_B=a=1`, where `e>0` is charge magnitude and the electron has charge `-e`. Use spatially uniform, static `E_x`; `E_y=0`. Fix

```text
T = 0.20
mu = 2.40
tau = 0.70
E_calibration = ±0.002, ±0.001, 0
BZ convention = [-pi, pi)^2, periodic
Pilot grids = N=24 and N=48 (no larger grid)
Band count = 2; gap threshold >= 1.0
```

These are proposed pilot settings, **not source-specific material predictions**. The first positive band should be partially occupied, not artificially gapped at the Fermi level.

The exact stationary RTA distribution is the solution of the specified homogeneous Boltzmann equation

\[
\dot{k}_x\partial_{k_x}f_n=-(f_n-f_n^0)/\tau,\qquad
\hbar\dot k_x=-eE_x.
\]

Implement either a stable characteristic solution or a perturbative field-order solver and cross-check against the other on small controls. Do not insert the final nonlinear magnetization formula to compute `f`.

Let `M(E)=M0+M1*E+M2*E**2+...` and **define the output coefficient explicitly** as `[E_x^2] M_z`. With a fully available field-dressed moment, a symmetric finite-field check is

\[
\frac{M_z(+E)+M_z(-E)-2M_z(0)}{2E^2}\longrightarrow M_2.
\]

**Important:** If the source construction provides `m(E)` only through linear order, this finite-field combination calculates a **truncated-sector** `M2` and cannot establish the missing `m^{(2)}f^{(0)}` term. Do not call such a result the full physical `M_2`. Enumerate all retained terms, and if the neglected sector is not justified by stated source assumptions/symmetry, return `BLOCKED_ORDER_COMPLETENESS`.

The label code must provide (a) a band/momentum-resolved integrand with an explicit definition; and (b) its BZ integral. On spinless time-reversal-symmetric controls also report the `k ↔ -k` pairing and verify which odd components cancel **only after integration or explicit TR pairing**, not by silently deleting pointwise terms.

## Stage 3 — geometry grammar and pointwise identifiability

Construct gauge-invariant structural primitives **on the geometry side only**:

```text
g_xx, g_xy, g_yy                   # 3
Omega_xy                           # 1
partial_x/y of each g component     # 6
partial_x/y Omega_xy                # 2
```

Twelve component primitives in all before symmetry filtering. `Omega_yx=-Omega_xy`; metric symmetry is exact. Use the existing spectral-projector derivative backend for `g` and `Omega`, and a gauge-invariant derivative backend for their first momentum derivatives. Where possible derive derivatives from analytic `dH`, `d2H` and cross-check periodic projector finite differences at both N values. Do not differentiate eigenvector phases.

The **candidate geometry family is exactly the four user-specified families**. Tensor contractions may include known *nongeometric* kinematic tensors such as `epsilon_ij`, the applied field indices, band velocity/energy derivatives, and the Boltzmann distribution derivatives. These prefactors must have explicit independent origins in the forward kinetic construction; no preassembled Christoffel structure or source-known contraction is allowed. Report each generated candidate name, indices, parity, tensor rank, transformation behavior, units and dependency graph.

Compile a deterministic bounded symmetry-compatible bank with at most 36 real scalar channels for the `M_z;E_x,E_x` target; do not silently decide the bank using the published answer. If more than 36 survive, stop for review of the grammar cap.

Record exact/numerical linear dependencies in the candidate bank using QR/SVD and explicit tensor identities; **do not** declare a unique coefficient for linearly dependent columns. If the physical label requires a feature outside these families, report `LIBRARY_INCOMPLETE`, preserve residuals, and stop rather than inventing a fifth geometric primitive.

Pointwise basis equivalence and BZ-integrated equivalence are different. Save tests for periodic total derivatives and integration-by-parts equivalence; set a fixed local-integrand convention before any coefficient fitting.

## Stage 4 — bounded independent pilot (only after previous gates)

Use two predeclared, smooth, gapped spinless-TR two-band lattice models and two momentum grids from `QCNM_T001_CONFIG.json`. Hash their model definitions and geometry-texture bank before inspecting label values.

Calculate the source-defined `E_x^2` **pointwise** band-resolved response on those controls, then the BZ integral. Verify:

- Hermiticity, eigenpair/projector algebra and positive direct gap;
- `H(k)=H^*(-k)` for declared spinless-TR controls;
- gauge phase invariance and embedding/center consistency of the orbital moment;
- electric-field sign/order extraction and small-E stability;
- RTA occupation solution against perturbative field expansion;
- geometry numerical-backend agreement and `N=24 -> N=48` behavior;
- finite nonzero signal where symmetry permits, otherwise record exact/near-zero negative result without swapping models;
- no source-final geometric formula in raw-label imports.

If the pointwise forward observable is demonstrably local in the finite Hamiltonian jet, an optional **small** fixed-spectrum geometry-jet tomography can use the existing solver. Otherwise use complete periodic Hamiltonians; local jets cannot replace a nonlocal wave-packet construction by assumption.

For tomography, use `tomograph_coefficients` **unchanged**, grouping measurements at fixed spectral/kinetic state; report design rank, condition number, full and half-split errors. Do not force full rank where two-band identities make it impossible. This calibration checks identifiability, not yet autonomous spectral-function discovery.

**Stop after Stage 4.** Do not train coefficient splines, execute symbolic search, compare to the paper's geometric result, or open extra Hamiltonian holdouts. T002 can later run the generic dependency-selection and symbolic engine once the forward label is trusted.

## Gates and interpretation

Use proposed pilot gates (report actual values even if failed):

- normalized Hermiticity/eigenprojector and gauge errors `<=1e-10` where algebraic; wave-packet/center check `<=1e-7` unless numerical evidence requires review;
- RTA residual `<=1e-8` and agreement across independent small-E extraction `<=1e-3` relative, with absolute fallback near zero;
- direct gap `>=1.0` for every model/grid;
- projector-metric and curvature backend disagreement `<=1e-8` if both analytic/spectral, and demonstrable improvement on N refinement for FD derivatives;
- well-conditioned tomography support only, with reported `rank`, `singular_values`, `condition_number`; no automatic feature dropping based on answer comparison.

A failed feasibility gate is a valid return. Do not relax tolerances or change Hamiltonians to make the numerical result positive.

## Budget and chronology

Read the live project ledger first; latest reviewed cumulative numerical time is approximately `708.8632171 / 900 s`. The authority is the **local** ledger, including interrupted/failed commands. Authorize at most **90 seconds** of new scientific/test subprocess time for T001, at most **30 seconds per command**, `2` numerical threads, `1` worker, max `1` diagnosis-and-rerun cycle. Stop at the first exhausted bound; no carryover or reset of prior usage.

No dependency installations or network/downloads without explicit user permission. If the required independent source construction or dependency is unavailable, return `BLOCKED` with a clear evidence gap. Do not execute broad parameter sweeps, cloud jobs, or subagents.

## Requested return

`QCNM_SEMI_T001_return.zip`, containing:

- `report.md` with one of `READY_FOR_REVIEW`, `BLOCKED_MICROSCOPIC_MOMENT`, `BLOCKED_ORDER_COMPLETENESS`, `LIBRARY_INCOMPLETE`, `FAILED`, `BUDGET_STOP`;
- `RAW_MOMENT_FEASIBILITY.md` with actual source audit and noncircular wave-packet construction;
- `SEMICLASSICAL_CONSTRUCTION_API.md` and generic-vs-benchmark code diff;
- `geometry_candidate_manifest.json` listing only the requested primitive families and admissible contractions;
- raw band-/k-resolved labels and integrated magnetization diagnostics **if the forward construction was valid**;
- RTA, wave-packet, gauge, TR, gap, derivative, field-step and (if run) tomography metrics;
- evidence that Kubo and semiclassical benchmarks use the same dataset/tomography API;
- tests, actual commands, stdout/stderr, versions, before/after git status, hashes, prior/current budget ledger and frozen test-exposure manifest;
- remaining physics ambiguities and the single next question.

Do not create a fake `exact_formula` result when no independent raw magnetization label exists.
