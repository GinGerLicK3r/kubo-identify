# OPTICAL_SYMBOLIC_T001 — independent compact-expression discovery from tomographed coefficients

**Version:** 1.0  
**State:** PROPOSED; local Codex is authorized only when the user forwards this task.  
**Active question:** Can a reusable algebraic symbolic-discovery engine infer a compact expression for **each already-measured optical spectral coefficient independently**, without any supplied answer formula, and verify it against untouched microscopic Kubo data?  
**Return:** `OPTICAL_SYMBOLIC_T001_return.zip`.

## 1. Why this is the next checkpoint

The accepted OPTICAL_T001 microscopic kernel and six-channel tomography solve the **structural** part of the inverse problem. Later OPTICAL_T002/T002R spline experiments recovered accurate sampled coefficient values but failed strict uniform interpolation gates; OPTICAL_T003's warped-coordinate positive-rational and Shepard approximations also failed on **exposed** development spectra.

**Do not rerun those fits.** This task is a different problem: starting from the **measured** numerical coefficients, identify the shortest algebraic expression supported by the data. The user specifically wants a search over increasing counts of `+`, `-`, `*`, `/`, with a rational-polynomial reconstruction accelerator for longer expressions.

The scientific output is not a spline. It is a machine-readable and human-readable **candidate equation** with independent numerical verification. Failed identification is an acceptable answer.

## 2. Exact known input; two separate targets

Use these immutable existing coefficient-tomography datasets (verify SHA-256 before opening):

| role | repository-relative path | rows | SHA-256 |
|---|---|---:|---|
| exposed TRAIN | `workflow/outbox/OPTICAL_T002R/train_pooled.npz` | 736 | `31fcc1f4e35da6baa98216878a524bc39537d03629ddff4bf51a6a0e60192638` |
| exposed DEVELOPMENT | `workflow/outbox/OPTICAL_T002R/validation_new_tomography.npz` | 128 | `3dc7ad729cbab72e0a778d301cec7f6cc04a037c9146090c461663e786757d69` |

If current repository paths differ, locate by exact content hash, log the located path, and stop if a hash cannot be matched. **Do not synthesize or recompute those arrays from the online return.** The zip from T003 contains verified reference copies if local repository paths have moved; preserve their provenance.

Each NPZ has:

```text
Delta                 (N,)             float64
omega                 (N,)             float64
coefficients_0        (N, 6)           float64
coefficients_1        (N, 6)           float64
structures            (N, 16, 6)       float64
labels_0              (N, 16)          float64
labels_1              (N, 16)          float64
```

Full channel order is unchanged:

```text
["g_xx", "g_yy", "g_xy", "Omega_xy", "v_lower_x_sq", "v_upper_x_sq"]
```

The **two independent symbolic tasks** are:

```text
C_L : y = coefficients_0[:, 0]  (longitudinal real-absorptive xx -> g_xx coefficient)
C_H : y = coefficients_1[:, 3]  (imaginary absorptive xy -> Omega_xy coefficient)
```

`C_L` and `C_H` must be searched **separately**. Do not use one coefficient's fitted expression, fitted poles, or candidate constants to constrain the other. They may share only the generic solver, raw inputs, and numerical policies. No joint fit is authorized.

Input variables are exactly raw, dimensionless `(Delta, omega)` at fixed `eta = 0.12`. No inverse gap, detuning coordinate, Fermi/Lorentzian weight, predefined denominator, paper-derived function, optical final equation, or old spline evaluation may be a learner input.

**Scope:** determine functions `C_L(Delta,omega; eta=0.12)` and `C_H(Delta,omega; eta=0.12)`. Varying `eta` is outside this task. A fit at fixed eta cannot establish an eta-general formula.

All sixteen local-jet responses and all six structural columns remain in downstream reconstruction. The previous TRAIN-only structural identification is treated as an accepted prerequisite, not re-learned or artificially pruned here.

## 3. Required generic algorithm: staged expression-complexity search

Implement the engine under `src/qgeom/discovery/`, not inside the optical benchmark. The engine accepts `X` of named raw scalar coordinates, one numerical target `y`, train/development roles, numerical uncertainty estimates, a generic operator grammar, and budgets. It must not import a Kubo kernel or quantum geometry.

The search grammar for this task:

```text
terminal variables: Delta, omega
numerical literals: 0, 1, -1, 2, -2, 1/2, -1/2
binary operations: +, -, *, /
optional unary negation: counted as an operation unless represented by a signed literal
```

### 3A. Expression trees

Search by increasing **number of algebraic operations**, not by increasing number of terms or by an arbitrary decrease in loss.

Example: `Delta + Delta/omega` has **2 binary operations** (division and addition), even though it has 3 variable leaves.

- Enumerate simplest valid expressions first, allowing reused variables and nested parentheses.
- Canonicalize commutative forms, remove identical trees, simplify trivial identities/cancellations, and reject invalid division/singular evaluations.
- Do **not** rely on a one-branch greedy expression expansion. Use bounded breadth-first/beam search with a Pareto frontier in (complexity, accuracy).
- Set `max_binary_ops=4`, `beam_width=96`, `max_unique_evaluated=12000`, deterministic tie-breaking and seed 20261018.
- A fitted global scale or offset is allowed as a **separate, counted parameter/operation**. Do not hide arbitrarily many free numeric constants inside a nominal one-step tree.

Tree search is a compact-form baseline and should stop at the predeclared cap if no eligible candidate is found. Do not grow the beam unboundedly.

### 3B. Algebraic rational reconstruction accelerator

For longer expressions permit a generic rational form

\[
F(x)=\frac{P(x)}{Q(x)},\qquad x=(\Delta,\omega),
\]

where `P` and `Q` are multivariate polynomials with total degree bounded by a predeclared schedule. **No particular term or denominator factor is supplied.**

Use the linearized constraints

\[
y_iQ(x_i)-P(x_i)=0
\]

and robust rank-revealing least squares/SVD/QR with column scaling. Fix the overall `P/Q` scale by `Q(x_anchor)=1` at a predetermined interior anchor (chosen from the raw TRAIN domain only); this is a gauge convention, not a physical constraint. Fit on TRAIN only.

Bounded degree schedule:

```text
numerator total degree p = 0,1,2,3,4,5
 denominator total degree q = 0,1,2,3,4,5
require p + q <= 9
require total unknown polynomial coefficients <= 55
order by p + q, then total parameter count, then (p,q)
```

For each degree pair:

- use full **generic total-degree monomial sets**, not a paper-tailored subset;
- solve the cross-multiplied linear problem, with up to 2 predeclared weighted refinements to reduce true rational prediction loss;
- evaluate `P/Q` on the original coefficient scale, never accept based on cross-multiplied residual alone;
- detect nonidentifiable/gauge/near-singular fits by rank and condition estimates; preserve rejected candidates;
- reduce common factors and canonicalize expressions **after fitting**;
- reject candidate expressions with unsupported denominator near-zeros, huge cancellation or nonfinite values in the physical sample domain;
- scan a fixed 51x51 raw domain mesh for potential real-domain poles, plus exposed points; call this a **numerical pole screen**, not a proof of denominator nonvanishing.

This accelerator is **not** the OPTICAL_T003 positive-Bernstein rational approximation (which was in warped spectral coordinates with restricted shape). Reuse useful generic polynomial utilities if present, but make this algebraic reconstruction a separate generic `SymbolicDistiller` implementation. It is permissible to use SymPy for canonical simplification if already installed; do not install it without permission.

### 3C. Selection and stopping

**Loss improvement is insufficient.** A candidate can be nominated only if it passes all fixed coefficient and response gates below. Search all candidates of lower/equal declared complexity before declaring a minimum-complexity winner.

After fitting, simplify each candidate expression and measure:

- counted arithmetic operations of the simplified expression;
- number of independent fitted constants;
- polynomial degrees (when relevant);
- numerical rank/condition;
- training coefficient residual;
- exposed-development coefficient residual;
- 16-jet microscopic-response reconstruction error for **every** exposed spectrum;
- numerical pole/coverage checks.

A candidate passing at smaller complexity takes precedence over a more complicated candidate with marginally smaller numerical loss. Within complexity ties select fewer fitted free constants, then lower exposed-development error, then deterministic candidate ID.

Unknown fitted constants may be rationalized into **small rational numbers** using a generic, bounded rational-recognition policy (`max_denominator=100000`, tolerance based on training uncertainty), but the rationalized candidate must be independently re-evaluated on all train/development points. Do **not** recognize arbitrary named constants or silently round toward a published optical result. If rational recognition changes the error beyond the gate, keep the unreduced numeric candidate or reject it.

Stop if no candidate satisfies gates within the fixed search budget. Return `FAILED_NOT_IDENTIFIED`, the complete Pareto frontier, and diagnostics. Do not change the degree/operation search range on the basis of exposed errors.

## 4. Fixed accuracy gates — genuine equation discovery, not 1% interpolation

Tomography is already accurate near double precision. Symbolic candidates must therefore be checked far more strictly than the old 1% spline gates.

For each candidate independently, on the exposed TRAIN and DEVELOPMENT coefficient values require:

```text
train coefficient relative L2               <= 1e-8
exposed-development coefficient relative L2 <= 1e-8
exposed-development maximum reconstructed
    per-spectrum raw-response relative L2   <= 1e-6
```

Use the pre-existing TRAIN-defined absolute-error fallback where raw responses are nearly zero, and save reference norms, raw errors and the chosen error branch. For coefficient samples close to zero, also report the maximum stabilized pointwise relative error, with a floor `1e-8 * TRAIN coefficient RMS`; do not divide by an arbitrarily tiny coefficient.

The raw-response reconstruction must use the **saved labels** `labels_t` and full six-column `structures` matrix, replacing **only** the one active channel coefficient with the symbolic prediction; inactive coefficients are set to their previously established training-only numerical-zero baseline. Preserve all 16 jets per spectrum, no cherry-picking.

If none passes all gates, stop before reading any reserved data. A near-exact polynomial/rational interpolation on TRAIN alone is not enough.

## 5. Freeze before any untouched evaluation

If BOTH coefficients independently pass Section 4, write an immutable

```text
OPTICAL_SYMBOLIC_T001_DISCOVERY_FREEZE.json
```

containing source/config/data hashes, active-channel associations, unambiguous canonical expressions, fitted/rationalized constants, denominators/domains, all exposed metrics, complexity/rank, software versions, current budget and chronology.

**Only then** may any reserved input be evaluated. A candidate for one target passing while the other fails does NOT open the final tests. Persist partial success and stop.

Preserve the reserved gates and unchanged parameters from the frozen `OPTICAL_T002R_CONFIG.json`:

1. 96 untouched fresh spectral configurations using original 16-jet bank;
2. 24 predesignated spectral configurations evaluated on a new independent 16-jet bank (seed `20261204`);
3. finally, unopened periodic Hamiltonians `OPT_F1`/`OPT_F2`, 32x32 grids, frequencies `[1.35, 2.45, 3.7, 5.1, 6.6]` for both targets.

No retuning after the first reserved read. If any gate fails, preserve the failure and do not open later stages.

Reserved spectral coefficient/response criterion:

```text
for each target, coefficient relative L2 <= 1e-7
for each spectrum and target, raw-response relative L2 <= 1e-6
```

Fresh-jet bank criterion:

```text
all 24 x 2 blocks relative L2 <= 1e-6
```

Full periodic test criterion:

```text
all 20 model/frequency/target blocks relative L2 <= 1e-6
(equal-block RMS and absolute residuals also reported)
```

If existing raw numerical error or domain-coverage limitations prevent these tolerances, stop and report the discrepancy; do not relax them after the fact. The original raw optical tensor is a **specified absorptive interband kernel**, not necessarily the complete physical retarded conductivity.

The 96 spectral configurations, 24 independent-jet bank cases, and OPT_F1/OPT_F2 must remain sealed unless the staged freeze authorizes opening. Previous T002/T002R failures and the 128 T002R validation spectra are **exposed development**, not new tests. The archived T003 `STOP.json` must remain immutable; create a separate work/outbox namespace for this task.

## 6. Generic package integration and API contract

The generic implementation must be usable for any scalar coefficient table `C_a(s1,...,sp)`; the optical adapter supplies only array extraction, raw variable names, source-specific labels/structures and freeze/test context.

Generic core modules allowed to change/create:

```text
src/qgeom/discovery/symbolic.py                   # retain existing protocol; implement concrete backend
src/qgeom/discovery/expression_trees.py           # algebraic AST enumeration and simplification
src/qgeom/discovery/rational_reconstruction.py    # generic P/Q linearized solver
src/qgeom/validation/symbolic_validation.py       # numeric/pole/complexity tests
src/qgeom/results/formula.py                      # optional structured symbolic result
```

Benchmark adapter:

```text
src/qgeom/benchmarks/optical_tensor/symbolic_distillation.py
configs/OPTICAL_SYMBOLIC_T001.json
```

Do not recreate Kubo solvers, projector-geometry primitives, tomography engines, or spline learners. Keep the old LASSO/spline/rational approximator code and negative evidence intact.

Desired public API (names adaptable to existing conventions):

```python
learner = SymbolicExpressionSearch(
    operators=("add", "sub", "mul", "div"),
    tree_max_ops=4,
    rational_degree_budget=..., 
    acceptance=...,
)

res_L = learner.fit(
    raw_coordinates={"Delta": train_delta, "omega": train_omega},
    coefficient_values=train_cL,
    development_coordinates={...},
    development_values=dev_cL,
    name="C_L",
)

res_H = learner.fit(..., name="C_H")

print(res_L.expression)
print(res_H.expression)
```

Make the result serializable (`to_spec/from_spec`) and evaluable on fresh named raw variables. Record explicit domain/pole restrictions and validity status.

Result status progression:

```text
symbolic_candidate            # found on exposed data, not a proof
prospectively_tested          # all reserved tests passed
analytically_verified         # only after a separate exact microscopic identity proof
```

Do not mark the last status in this task. The online scientific advisor will compare frozen formulas to the analytical answer afterward.

## 7. Generic tests required

All new test fixtures must be unrelated to optical coefficients. Minimum:

1. Recover a simple one-variable constant, addition, multiplication and quotient with the correct operation count.
2. Demonstrate that `x+x/y` has **2 binary operations**, not 3, and that a greedy one-branch search can miss a shorter valid alternative.
3. Recover a nontrivial synthetic two-variable rational `P/Q` with unknown polynomial coefficients without prescribing its factors.
4. Reject a higher-degree rational interpolant that fits TRAIN but fails DEVELOPMENT.
5. Reject a candidate with an unsupported denominator zero or near-zero inside domain.
6. Reject nonidentifiable/ill-conditioned rational solves rather than inventing coefficients.
7. Restore physical scales and serialize/deserialize rational constants/expressions exactly enough to reproduce predictions.
8. Show that loss improvement alone does **not** trigger scientific acceptance.
9. Demonstrate `C_L` and `C_H` searches remain independent: modifying one table does not change the other's fitted result.
10. Reject sealed spectral/jet/periodic inputs prior to an immutable discovery freeze; test failed freeze has no back door.
11. Run small existing Q1/Mitscherling/Xiang/optical smoke tests, with no full rerun.
12. Enforce generic symbolic module import isolation from benchmark, optical, Kubo, geometry modules.

## 8. Budget and bounded execution

Read the authoritative local numerical ledger; the latest reviewed cumulative scientific-command use is:

```text
662.9472033 / 900 seconds
remaining ~= 237.0528 seconds
```

This task authorizes **at most 110 further scientific-command seconds**, including synthetic tests and training/validation expression search, with `<=30 seconds` per command, `<=2` threads, `1` worker, and `<=1` repair cycle. The cumulative ceiling stays at 900 seconds. These are ceilings, not estimates.

Use cached tomography data. Do **not** regenerate TRAIN or exposed DEVELOPMENT raw Kubo labels. Fresh final evaluations are conditional on passing the freeze gates and remaining within the same budget. If the remaining budget cannot cover a final stage, **return BUDGET_STOP with the sealed tests still unexposed**, rather than exceeding the ceiling or creating a new task autonomously.

Do not install packages or invoke paid APIs without user approval. Do not push to GitHub automatically. Reconcile interrupted ledger entries conservatively; never reset cumulative usage.

## 9. Return package and stopping rule

Return one archive:

```text
OPTICAL_SYMBOLIC_T001_return.zip
```

with at least:

- `report.md` (SOURCE / DERIVED / MEASURED / PROPOSED explicitly separated);
- `DATA_ACCESS_AND_EXPOSURE_AUDIT.json`;
- `symbolic_search_config.json`, complete candidate-count/complexity/fit diagnostics;
- `expression_frontier_CL.csv` and `expression_frontier_CH.csv`;
- `rational_degree_path_CL.csv` and `rational_degree_path_CH.csv`;
- candidate JSON + LaTeX expressions for **both** targets if found;
- degree/operation complexity, fitted numeric constants, rational recognition/retesting and pole/rank checks;
- TRAIN and exposed DEVELOPMENT coefficient metrics + complete 16-jet response errors;
- `OPTICAL_SYMBOLIC_T001_DISCOVERY_FREEZE.json` if and only if both pass;
- reserved spectral/fresh-jet/final-periodic metrics **only if their gates actually opened**;
- generic source code/diff and tests, exact reproduction commands, version/source hashes;
- updated project ledger and unchanged previous evidence;
- final status `READY_FOR_REVIEW`, `FAILED_NOT_IDENTIFIED`, `BLOCKED`, or `BUDGET_STOP`.

After packaging, **stop**. Do not proceed to another observable, neural network, spline retuning, or automated exact proof.

## 10. Scientific interpretation

Passing exposed-data symbolic gates means only that short analytical **candidates** have been identified at fixed broadening. Passing sealed tests means numerical formula recovery in the tested domain. Calling a formula exact requires independent algebraic verification of the microscopic kernel, and extension to arbitrary `eta` requires new data/verification.

Do not conflate low-complexity interpolation, generalizable symbolic recovery, and analytical identity.
