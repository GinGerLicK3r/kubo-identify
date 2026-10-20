# TASK_QCNM_SEMI_T001R — Reconstruct the paper's wave-packet route before ML

**Version:** 1.0  
**Checkpoint:** revision of `QCNM_SEMI_T001`, which returned `BLOCKED_MICROSCOPIC_MOMENT`  
**Status:** PROPOSED — execution is authorized only when Wen forwards this task  
**Return:** `QCNM_SEMI_T001R_return.zip`

## Scientific question

Can we obtain the field-linear correction to the band-resolved orbital moment by following the authors' **magnetic-field wave-packet construction and mixed electric–magnetic energy relation**, without using their final quantum-Christoffel/nonlinear-magnetization equation as a computational ingredient?

If so, can we define an honest, spinless-time-reversal-symmetric, relaxation-time `E_x^2` source-sector response that can later supply the existing generic formula-discovery framework with raw labels?

**The exact microscopic construction and the perturbative sector are the target of this task.** This is **not** a spline, symbolic-search, or formula-recovery task.

## Starting state; preservation

- Inspect the actual checkout, `AGENTS.md`, git status, prior QCNM T001 return, scientific state, caches, and cumulative budget ledger. Do not reset or overwrite any prior return.
- Prior T001 stopped correctly at the source gate: no scientific implementation, labels, or numerical training had been run. The prior local audit retrieved the official arXiv source archive and inspected supplement `Supp.pdf` (15 pages). Reuse this local source **if available** and hash-verify its bytes; do not presume it is still mounted.
- Expected prior `Supp.pdf` SHA-256 from T001 source log: `45dd4d641fe6214fae802f0aeebbe7d76e9da5253dc58e23edfc56d27c8b96cd`. If local bytes differ, record source version explicitly; do not silently merge versions.
- Previous cumulative scientific time was `708.8632171001938 / 900 s` according to the accepted T001 review; the local ledger takes precedence. Do not reset the clock.

## Why the scientific contract changes

The old ticket demanded the direct expectation of a centered electric-field-dressed packet `|W(E)>`. **The paper does not organize its intermediate derivation in that order.** Its documented construction is:

1. Introduce a *weak uniform magnetic perturbation* and a localized Bloch-band wave packet.
2. Calculate magnetic interband mixing and the physical wave-packet-center shift, including the full Bloch position operator.
3. Use the supplemental **mixed electric/magnetic energy relation** to obtain the field-linear correction to the orbital moment (the exact relation, signs, normalization, and center terms must be transcribed and verified locally).
4. Independently solve the stationary relaxation-time Boltzmann equation for the field-induced distribution.
5. Assemble only the perturbative magnetization sector justified by these ingredients and by explicit time-reversal parity.

This route is **source-assisted at the microscopic-construction level**. It is not an independent reproduction of every intermediate step of the paper; the subsequent geometric identification remains a separate, withheld target.

## Stage A — audited equations and mixed-response equivalence (mandatory; no scientific job)

Consult only the allowed source sections from the **same** paper version:

- Main text Eq. (1): paper's definition of magnetization as corrected band moment weighted by nonequilibrium occupation.
- Supplement SI.A, equations **S1–S20**: magnetic perturbation, field-mixed wave packet, Bloch position operator, packet center shift.
- Supplement SI.B, equation **S28**, with only the *minimum earlier operator-level intermediates strictly needed to understand it*: how a field-linear correction to orbital moment follows from the magnetic-packet center/energy construction.
- Supplement SII, **S35–S42**: stationary Boltzmann/RTA calculation.

Descriptions in `SOURCE_METHOD_MAP.md` reflect the earlier T001 source audit. **Do not use equation numbers as substitutes for reading the actual source.** In `SOURCE_EQUATION_TRANSCRIPTION.md`, write the exact operator equations in your own scientific notation, define every symbol, give source page/equation location, and separately derive every equality relied upon. In case of uncertainty, mark it `UNVERIFIED`.

**Required central proof/check**

Specify a scalar magnetic-field parameter `B_z` and electric field `E_x` and identify the source-defined wave-packet energy or energy correction `mathcal E_wp(E_x,B_z)`.

Determine whether, under the paper's gauge/center prescription,

\[
m_{z,n}^{(1)x}(\mathbf k)\equiv
\left.\frac{\partial\widetilde m_{z,n}}{\partial E_x}\right|_{0}
\quad\stackrel{?}{=}\quad
-\left.\frac{\partial^2\mathcal E_{\rm wp}}{\partial B_z\partial E_x}\right|_{0}
\]

is the correct relation, or whether packet-center, energy-reference, or additional moment terms change it. The displayed equality is **a candidate to test, not a supplied source equation or authorization to hardcode it**. Reconstruct the paper's actual S28 relation and check factors of `e`, `hbar`, signs, `1/2`, and cross-product orientation. Identify exactly which term is the **B-induced position shift**. Never substitute a preassembled `Gamma`, `partial g`, or source final magnetoelectric tensor.

Provide one clear statement:

- `DERIVED_SOURCE_EQUIVALENCE` (paper's mixed-derivative construction is demonstrably the required source-defined field-linear moment), or
- `SOURCE_DEFINED_SECTOR_ONLY` (you can compute a precisely defined source sector but cannot establish equality to the full centered moment), or
- `BLOCKED_MICROSCOPIC_MOMENT` (even the source-defined moment cannot be evaluated independently of the answer).

If `BLOCKED`, stop **before scientific label code** and return the analysis.

## Stage B — perturbative order and spinless-TR proof (mandatory before calling anything quadratic magnetization)

Write, explicitly and with coefficient-not-derivative convention,

\[
\widetilde m_z(E)=m_0+E m_1+E^2m_2+\cdots,\qquad
f(E)=f_0+E f_1+E^2 f_2+\cdots;
\]
\[
[E^2](\widetilde m_z f)=m_0f_2+m_1f_1+m_2f_0.
\]

The source evaluates the orbital-moment correction only through *leading order in E*. Do not pretend it supplies `m2` pointwise. If claiming that the **integrated** quadratic response equals `int(m1*f1)`, establish the following using source-consistent spinless TR and the same band pairing:

- `epsilon_n(-k)=epsilon_n(k)` for each nondegenerate TR-related band;
- `f0`, `f2` are even under the declared pairing; `f1` is odd;
- `m0` and the equilibrium-corrected `m2` are odd under the declared pure-field time-reversal transformation *if* the wave-packet preparation actually has that covariance;
- phase-space measure, other field-dependent factors, orbital embedding, and boundary terms introduce no untracked even sector.

If the above is proved, `int(m0*f2)=int(m2*f0)=0` may follow **after k and -k pairing**. Their pointwise values do NOT vanish in general. If any prerequisite is unproven, label the output **`RTA_tau_linear_m1_f1_sector`** and not `full_quadratic_M`.

For the source's RTA convention, derive `f1` directly from
\[
\dot{k}_x\partial_{k_x}f=-(f-f_0)/\tau,
\quad\hbar\dot k_x=-e E_x,\ e>0,
\]
with the exact charge-sign and coefficient convention recorded. Check `f1` and the formally required `f2` parity without using the paper's geometrically reorganized response.

**Do not assert that agreement with the final paper proves the TR cancellation.** It requires a separate transformation proof.

## Stage C — minimal reusable implementation (only if A and the sector definition are valid)

Use/extend generic `RawObservable` and `ResponseConstruction`, as described in `REUSE_API_MAP.md`. Prefer reusing established core modules. Build only the minimal necessary generic pieces:

1. Localized field-free band-packet envelope and normalization, with consistent lattice-orbital embedding.
2. Magnetic perturbation and first-order B-induced packet mixing using the actual SI.A operator equations.
3. Full Bloch-position operator on the packet: the momentum derivative **and** Berry-connection matrix, with center computed by wave-packet expectation. Do not replace it by a diagonal Berry connection alone.
4. Mixed `E_x B_z` energy/moment-correction evaluator following source S28 *only after its equivalence has been recorded*.
5. Generic steady-state RTA `f1` (and `f2` diagnostic) independent of the moment implementation.
6. Source-sector label `y_n(k) = m1_n(k)*f1_n(k)` and optional BZ integral, with clearly labeled normalization and observable scope.

**Nothing in raw label code may import** `qgeom.geometry` metric/curvature primitives, their derivatives, `StructureGrammar`, or paper-specific geometric response equations. Operator-level interband position/Berry connections appearing because of SI.A are permitted, but not reorganization into the candidate target geometry.

Keep the original `QCNM_SEMI_T001` code/source state and its evidence untouched. Preserve old numerical Q1, Mitscherling, Xiang and optical tests.

## Stage D — tiny validity controls only (when C succeeds)

Use the *existing, already-frozen* spinless-TR two-band controls `S1_PHS_TR` and `S2_PHS_TR` from the original `QCNM_SEMI_T001_CONFIG.json`; do not replace them to obtain a favorable response. Use units `e=hbar=k_B=a=1`, `T=0.20`, `mu=2.40`, `tau=0.70`, and first `N=24` only. `N=48` refinement may be run **only if** the initial pilot fits the task budget and all source/validity gates passed.

Mandatory controls before interpretation:

- Hermiticity/eigenpairs, gap `>=1`, normalization and convergence of packet envelope-width/derivative steps;
- random band-phase invariance of physical `m1` and `y`;
- invariance under a constant spatial-origin shift; account for orbital embedding;
- B-field sign reversal/linearity, mixed-derivative sign, and (where applicable) B-gauge comparison;
- k ↔ -k TR-parity of `m0`, computed `m1`, `f1`, `f2`, and `m1*f1` (record residuals rather than silently enforcing parity);
- RTA residual and agreement of `f1` with a separately calculated small-E characteristic/perturbation expansion;
- finite vs near-zero response on original models **without** changing the model or tensor component;
- checkpoint that `m1` originated from operator/mixed-derivative construction, not `g`, `Omega`, or `partial g`.

Use at most **four fixed momentum points per model** initially. Do not run full Brillouin-zone sweeps, ML coefficient fitting, or symbolic search in this ticket. If operator checks pass, saving a small raw sample table is allowed and useful for the next task.

## Stage E — scientific boundary and next checkpoint

This task stops after proof plus minimal source-construction calibration. Do not undertake geometry tomography, source-answer comparison, coefficient splines, symbolic regression, or a large Hamiltonian campaign.

Retain the originally requested **candidate geometry families** for later:

\[
\{g_{ij},\ \Omega_{ij},\ \partial_{k_l}g_{ij},\ \partial_{k_l}\Omega_{ij}\}.
\]

Do not insert a predefined Christoffel contraction into the bank. The next task (only after online review) can use the same generic tomography/symbolic engine to discover the geometric expression from the new raw labels.

## Sources, provenance and prohibition

The locally accessible paper is arXiv `2602.03597v1` / PRL **136**, 056302 (2026). The allowed equations and quarantined final sections are in `SOURCE_METHOD_MAP.md` and `BLINDNESS_AND_CLAIM_BOUNDARY.md`.

This benchmark is **not historically source-blind**: its topic and some intermediate equations were already encountered in T001, and we have discussed its physics online. What matters is a verifiable computational boundary: no source-final expression, no `partial g`/`Gamma` as raw-label shortcut, no fitting to known analytical coefficients.

If the exact source equation requires inaccessible supplementary pages, report the missing page rather than guessing it. Do not install dependencies/download source without Wen's authorization beyond any existing permissions/cached source.

## Budget and return

Read and preserve the live cumulative ledger. Project ceiling remains **900 scientific-command seconds**. This single revision authorizes at most **45 additional scientific/test seconds**, **20 seconds per command**, **2 threads**, **1 worker**, and at most **one repair cycle**. Do not reset prior consumption. No new full-grid runs are authorized.

Return exactly `QCNM_SEMI_T001R_return.zip`, including:

- `report.md`, with `READY_FOR_REVIEW`, `SOURCE_DEFINED_SECTOR_ONLY`, `BLOCKED_MICROSCOPIC_MOMENT`, `BLOCKED_ORDER_COMPLETENESS`, `FAILED` or `BUDGET_STOP`;
- `SOURCE_EQUATION_TRANSCRIPTION.md` with explicit source equation locations and source hashes;
- `MIXED_EB_MOMENT_DERIVATION.md`, showing or refuting the operator-to-moment equivalence;
- `E2_ORDER_AND_TR_PROOF.md`, distinguishing full integrated response from sector-only labels;
- `CONSTRUCTION_VALIDATION.csv` and `RAW_LABEL_SPOTS.csv` **only if actually executed**;
- changed generic/benchmark code, unit tests/diff, exact commands/logs and dependencies;
- no geometric final-answer use, updated cumulative ledger, git status, hashes, test-exposure record;
- one unresolved uncertainty and a single proposed next task.

Do not push to GitHub without Wen's separate approval.
