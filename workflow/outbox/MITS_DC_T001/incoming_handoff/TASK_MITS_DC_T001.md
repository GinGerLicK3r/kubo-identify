# MITS_DC_T001 — Raw-matrix Kubo discovery of finite-Γ longitudinal DC transport

Status: **AUTHORIZED when Wen forwards this file to the local verifier.**

Modify the existing GitHub repository **in place**. Do not create a second package, do not reset prior evidence, and do not push/merge to GitHub unless Wen explicitly asks after review.

## 1. Scientific question

Can the existing formula-discovery framework recover a compact pointwise representation of a **homogeneous q=0 DC longitudinal conductivity at finite lifetime broadening Γ**, when the labels are generated only from the unreorganized 2×2 matrix Kubo expression and the feature library is independently built from band energies, velocities, and projector geometry?

This is deliberately different from the completed first-order-in-external-q branch:

- old branch: clean static nonuniform response, derivative in external q, metric and metric-derivative structures;
- this branch: **homogeneous DC response**, finite Γ, an internal energy integral, and coexistence of quasiparticle intraband and interband-coherence channels.

The source benchmark is:

Johannes Mitscherling, *Longitudinal and anomalous Hall conductivity of a general two-band model*, Phys. Rev. B **102**, 165151 (2020), DOI 10.1103/PhysRevB.102.165151.

The paper explicitly states that the symmetric interband contribution at finite Γ is controlled by the quantum metric, but **the local verifier must not use the paper's final band/geometric formulas in this task**. The purpose is to see whether the repository discovers that structure from the raw matrix Kubo labels.

## 2. Strict source boundary

### Allowed source-side formulas

Use only the following ingredients from the paper for label generation:

1. The symmetric DC conductivity in the original subsystem/matrix basis, paper Eq. (82), specialized to α=β=x:

\[
\sigma^{xx,s}=-\pi\,\mathrm{Tr}_{\epsilon,\mathbf k}
\left[f'(\epsilon)\,A(\epsilon,\mathbf k)\,v_x(\mathbf k)\,A(\epsilon,\mathbf k)\,v_x(\mathbf k)\right].
\]

2. The retarded/advanced Green functions for a constant scalar broadening Γ:

\[
G^{R/A}(\epsilon,\mathbf k)
=
\left[(\epsilon+\mu\pm i\Gamma)I-H(\mathbf k)\right]^{-1}.
\]

3. The spectral matrix

\[
A(\epsilon,\mathbf k)
=-\frac{G^R-G^A}{2\pi i}.
\]

4. The current/velocity vertex in the chosen embedding convention,

\[
v_x(\mathbf k)=\partial_{k_x}H(\mathbf k).
\]

5. For the **feature-side primitive spectral basis only**, the scalar Lorentzian band spectral functions corresponding to paper Eq. (58):

\[
A_n(\epsilon,\mathbf k)
=
\frac{\Gamma/\pi}
{(\epsilon+\mu-E_n(\mathbf k))^2+\Gamma^2},
\qquad n=\pm.
\]

### Forbidden until this task is returned

Do **not** inspect, transcribe, encode, or use the paper's final conductivity decomposition or its final quantum-metric/Berry-curvature weighting formulas. In particular, do not use the final formulas around Eqs. (63)–(71) to:

- generate labels;
- choose candidate support;
- choose the LASSO regularization;
- set coefficients;
- subtract an intraband or interband contribution;
- repair a failed fit;
- choose or replace test Hamiltonians.

For this ticket, **do not perform a post-freeze source-answer comparison locally**. Return the frozen learned formula to the online advisor; the online advisor will compare it with the source paper afterward. This prevents source-answer leakage into the experiment.

## 3. Primary target: pointwise Kubo integrand

Do not integrate over the Brillouin zone before fitting.

For each Hamiltonian and each fixed thermodynamic condition define the pointwise target

\[
y_{xx}(\mathbf k)
=
-\pi\int d\epsilon\; f'(\epsilon)
\operatorname{tr}\left[
A(\epsilon,\mathbf k)v_x(\mathbf k)
A(\epsilon,\mathbf k)v_x(\mathbf k)
\right].
\]

Use

\[
f(\epsilon)=\frac{1}{e^{\epsilon/T}+1},
\qquad
-f'(\epsilon)=\frac{1}{4T}\operatorname{sech}^2\!\left(\frac{\epsilon}{2T}\right).
\]

Use internal units \(e=\hbar=k_B=a=1\). Record this convention explicitly.

The label path must operate directly on 2×2 matrices. It must not diagonalize `H` and then reconstruct the trace from band formulas. Diagonalization may be used elsewhere for diagnostics and features, but not inside the production label routine.

## 4. Hamiltonian family and frozen split

Use the periodic two-band family

\[
H(\mathbf k)=d_0 I+d_x\sigma_x+d_y\sigma_y+d_z\sigma_z,
\]

with

\[
\begin{aligned}
d_0 &= c_x\cos k_x+c_y\cos k_y,\\
d_x &= a_x\sin k_x,\\
d_y &= a_y\sin k_y,\\
d_z &= m-b_x\cos k_x-b_y\cos k_y.
\end{aligned}
\]

Use these exact deterministic models unless the current repository already contains the same models under equivalent names:

| model | cx | cy | ax | ay | m | bx | by | role |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| M1 | 0.25 | -0.15 | 1.00 | 0.85 | 3.00 | 0.90 | 1.00 | train |
| M2 | -0.20 | 0.30 | 0.80 | 1.15 | 3.20 | 1.05 | 0.80 | train |
| M3 | 0.35 | 0.10 | 1.10 | 0.75 | 3.40 | 0.85 | 1.10 | train |
| M4 | -0.30 | -0.22 | 0.90 | 1.05 | 3.10 | 0.95 | 0.90 | validation |
| M5 | 0.15 | 0.32 | 1.20 | 0.90 | 3.50 | 1.00 | 0.85 | final test |
| M6 | -0.35 | 0.18 | 0.78 | 1.22 | 3.30 | 0.88 | 1.02 | final test |

Pre-task analytical/numerical inspection indicates all six are safely gapped; nevertheless compute and persist the observed minimum direct gap before fitting. If any minimum direct gap is below 1.0 in the implementation actually used, stop and return for review. Do not replace the model.

Use the same internal-orbital embedding for all models. Treat the two components as internal pseudospin/subsystem degrees of freedom with no nontrivial intracell displacement, so that \(v_x=\partial_{k_x}H\) is the intended Peierls current vertex. If the repository's basis conventions differ, document the mismatch and stop rather than silently changing the vertex.

## 5. Fixed thermodynamic/scattering conditions

For this first benchmark use one temperature and a small fixed set of chemical potentials and broadenings:

\[
T=0.15,
\qquad
\Gamma\in\{0.18,0.40\},
\qquad
\mu\in\{-1.50,\;0.00,\;1.70\}.
\]

This gives six condition blocks per Hamiltonian.

Do not add conditions after looking at validation/test errors. Do not tune conditions to make the final formula easier to identify.

The purpose of these conditions is to expose both near-band quasiparticle transport and finite-Γ interband coherence while keeping the first implementation bounded.

## 6. Independent feature path

The feature path must not call the raw matrix Kubo label function.

From independent eigendecomposition/projectors compute:

- \(E_+(\mathbf k),E_-(\mathbf k)\);
- \(\Delta=E_+-E_-\);
- band velocities \(v_{+,x}=\partial_{k_x}E_+\), \(v_{-,x}=\partial_{k_x}E_-\);
- optional y velocities for decoys;
- \(g_{xx}\), \(g_{yy}\), \(g_{xy}\) from periodic finite differences of projectors.

Prefer centered periodic finite differences of projectors for the production geometry features. An analytical two-band metric may be used only as a numerical diagnostic.

Record gauge-invariance checks for the projector path.

## 7. Primitive energy features

Independently evaluate the scalar band spectral functions \(A_\pm(\epsilon,\mathbf k)\), then numerically compute

\[
I_{++}(\mathbf k)=\int d\epsilon\;[-f'(\epsilon)]A_+^2,
\]

\[
I_{--}(\mathbf k)=\int d\epsilon\;[-f'(\epsilon)]A_-^2,
\]

\[
I_{+-}(\mathbf k)=\int d\epsilon\;[-f'(\epsilon)]A_+A_-.
\]

These are permitted primitive energy features because they do not contain the quantum metric or the paper's final decomposition.

## 8. Manually supplied candidate library

This task uses the **manual energy-basis × geometric-structure route**, not a neural network.

Take \(E_0=1\) and include the following candidate columns exactly.

### Same-band velocity candidates

1. `Ipp_vpx2` = \(I_{++}v_{+,x}^2\)
2. `Imm_vmx2` = \(I_{--}v_{-,x}^2\)
3. `Imm_vpx2` = \(I_{--}v_{+,x}^2\)  — decoy
4. `Ipp_vmx2` = \(I_{++}v_{-,x}^2\)  — decoy
5. `Ipp_vpy2` = \(I_{++}v_{+,y}^2\)  — decoy
6. `Imm_vmy2` = \(I_{--}v_{-,y}^2\)  — decoy

### Quantum-metric candidate family

For each \(q\in\{-2,-1,0,1,2,3\}\), include

\[
\Phi^{xx}_{q}
=I_{+-}E_0^2(\Delta/E_0)^qg_{xx}.
\]

Name them `Ipm_Dm2_gxx`, `Ipm_Dm1_gxx`, `Ipm_D0_gxx`, ..., `Ipm_D3_gxx`.

### Geometric decoys

For \(q\in\{0,1,2\}\), also include

\[
I_{+-}E_0^2(\Delta/E_0)^qg_{yy},
\]

and

\[
I_{+-}E_0^2(\Delta/E_0)^qg_{xy}.
\]

Do not include Berry curvature as an ordinary candidate in this symmetric xx target. It belongs to the antisymmetric sector and would make the library less physically disciplined.

Do not add new columns after seeing results. Freeze the complete ordered candidate list and hash it before fitting.

## 9. Regression protocol

Reuse the package's existing fitting machinery whenever possible.

Required protocol:

1. concatenate all **training Hamiltonians only** over their six condition blocks;
2. RMS-scale columns using training data only; no centering;
3. no intercept;
4. full-library OLS baseline;
5. fixed Ridge path as a stability baseline;
6. LASSO path for sparse support selection;
7. identify each distinct nonempty LASSO support;
8. refit each support by OLS on the original training target;
9. evaluate those frozen support-refits on M4 validation blocks only;
10. acceptable model: every M4 condition block has relative \(L^2\) error < 1%;
11. among acceptable models select minimum support cardinality, then minimum aggregate validation error, then the earliest/larger-λ support as final tie-break;
12. persist and hash the selected support and physical-unit coefficients;
13. only then evaluate M5 and M6 exactly once each across all six condition blocks.

If no model satisfies the validation criterion, preserve the failure and stop. Do not tune on M5/M6.

Report both per-block relative \(L^2\) error and an absolute/RMS error so small-response blocks cannot be hidden by unstable relative normalization.

## 10. Energy quadrature

Use a deterministic quadrature shared by the matrix-Kubo labels and the primitive spectral integrals, but implemented through independent code paths.

Recommended first implementation: Gauss-Legendre quadrature over

\[
\epsilon\in[-4,4].
\]

At \(T=0.15\), this range makes the omitted Fermi-derivative tails negligible for this benchmark.

Perform a pre-fit convergence check on a fixed small subset using at least three quadrature orders, for example

\[
N_\epsilon\in\{64,96,160\}.
\]

For that subset report the relative change in:

- raw matrix-Kubo \(y_{xx}\);
- \(I_{++}\);
- \(I_{--}\);
- \(I_{+-}\).

Adopt the smallest order whose change to the next higher order is below 0.1% for all reported non-negligible quantities. Freeze it before fitting.

Do not use knowledge of the source answer to choose the quadrature.

## 11. Momentum grids

Use:

- `N=32` only for implementation/debug tests;
- `N=64` for the primary discovery/validation/final-test experiment;
- one bounded `N=96` refinement on a fixed subset of already-exposed train/validation cases after the N=64 formula is frozen, purely to diagnose finite-grid geometry bias.

Do not evaluate M5/M6 at N=96 in this ticket.

If finite-difference geometry error at N=64 is too large to interpret the regression, return the failure rather than silently increasing the final-test grid.

## 12. Required numerical and scientific checks

Before accepting any fit, verify:

1. `H(k)` and `vx(k)` are Hermitian to numerical tolerance.
2. Direct matrix Green-function inversion satisfies \([(\epsilon+\mu\pm i\Gamma)I-H]G^{R/A}\approx I\).
3. The spectral matrix \(A\) is Hermitian and positive semidefinite within tolerance.
4. `y_xx(k)` is real within tolerance; persist the maximum imaginary residual.
5. `y_xx(k)` is nonnegative within numerical tolerance for this xx setup; persist the minimum value.
6. Projector metric is gauge invariant.
7. Analytical metric diagnostic and finite-difference metric converge under N=32→64 on selected train cases.
8. Energy quadrature passes the pre-fit convergence rule.
9. The label module has no import/dependency on geometry or candidate-basis modules.
10. The feature module does not call the raw Kubo label routine.
11. Train/validation/final-test Hamiltonian roles are respected.
12. Final test M5/M6 are not evaluated before the freeze hash exists.

If practical, add a dependency-direction unit test enforcing items 9–10.

## 13. Repository/API changes

Modify the existing reusable architecture rather than adding a one-off script only.

Adapt names to the current repository, but conceptually add/reuse:

- `src/qgeom/kubo.py`
  - retarded/advanced 2×2 Green functions;
  - spectral matrix;
  - raw symmetric DC Kubo integrand.

- `src/qgeom/observables.py`
  - reusable `DCSymmetricConductivity` specification holding component, T, Γ, μ, energy quadrature, and the raw-matrix backend.

- `src/qgeom/spectral.py` or existing feature module
  - scalar Lorentzian band spectral functions;
  - primitive energy integrals `Ipp`, `Imm`, `Ipm`.

- `src/qgeom/basis.py`
  - reusable constructor for manual `energy function × geometric structure` candidate terms.

- `examples/mitscherling_dc_metric/`
  - exact six Hamiltonians;
  - frozen conditions and split;
  - candidate-library manifest;
  - runnable example.

- `tests/`
  - Green-function identities;
  - spectral-matrix Hermiticity/positivity;
  - gauge-invariant metric;
  - quadrature convergence;
  - source-leakage/dependency test where practical.

Do not duplicate correct regression, evidence, ledger, Hamiltonian, or projector infrastructure already in the repository.

The desired user-facing abstraction remains approximately:

```python
observable = DCSymmetricConductivity(
    alpha="x",
    beta="x",
    temperature=0.15,
    gamma=0.18,
    chemical_potential=-1.5,
    label_backend="raw_matrix_kubo",
)

library = CandidateLibrary([...manual spectral × geometry terms...])

result = discover_formula(
    train_models=train_models,
    validation_models=validation_models,
    test_models=test_models,
    observable=observable,
    library=library,
)

print(result.formula)
```

The result must say **empirically recovered from the supplied candidate library**, not "exact" or "proved".

## 14. Resource limits and project state

Preserve the existing cumulative project accounting. The latest accepted return reports

\[
339.612413\text{ s}/600\text{ s}
\]

of numerical subprocess time consumed, leaving 260.387587 s before this task.

For `MITS_DC_T001` authorize at most:

- one local coding agent; no subagents;
- CPU only;
- at most 2 numerical threads and one worker process;
- **150 s additional cumulative numerical/test subprocess wall time** across all attempts;
- at most 45 s per individual research command;
- at most 2 diagnosed fix-and-rerun cycles after the initial implementation attempt;
- working-memory target 2 GiB;
- no new dependency installation/download without explicit approval;
- return archive target ≤ 15 MiB; generated local cache/evidence ≤ 150 MiB.

Stop immediately if any project or task budget is exhausted. Never reset the ledger after a failed or interrupted run.

## 15. Explicit non-goals

Do not do any of the following in this ticket:

- no neural network;
- no external-q expansion;
- no q1 Phu formula reuse;
- no anomalous Hall / Berry-curvature discovery yet;
- no multiband generalization;
- no disorder vertex corrections beyond the paper's constant scalar Γ model;
- no automatic basis generation;
- no symbolic-regression package;
- no source final-formula comparison locally;
- no retuning after exposing M5/M6;
- no GitHub push/merge.

## 16. Return packet

Return `MITS_DC_T001_return.zip` containing at minimum:

- `report.md` with a concise scientific summary and status;
- exact repository base commit/hash inspected;
- changed-file manifest and diff summary;
- frozen Hamiltonian/condition/split manifest;
- candidate-library manifest and hash;
- raw-Kubo source-equation mapping showing only the allowed source formulas;
- quadrature convergence table;
- N32/N64 geometry diagnostic and bounded N96 refinement result;
- OLS/Ridge/LASSO selection table;
- frozen selected support and coefficients in original physical units;
- validation errors for all six M4 blocks;
- final-test errors for all twelve M5/M6 blocks;
- maximum label imaginary residual and minimum label value;
- observed minimum gaps;
- tests and exact successful reproduction command;
- updated cumulative budget ledger;
- uncertainties and one proposed next task only.

Return status must be one of:

- `READY_FOR_REVIEW`
- `FAILED`
- `BLOCKED`
- `BUDGET_STOP`

Stop after preparing the return. Do not start a Hall benchmark or neural extension.
