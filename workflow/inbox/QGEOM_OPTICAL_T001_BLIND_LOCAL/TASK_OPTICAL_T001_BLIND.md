# OPTICAL_T001 — Blind microscopic optical tensor calibration

Version: 1.0 | Status: PROPOSED, executable only when Wen forwards this task.

## One scientific question

Can the **existing generalized formula-discovery code** accept a new, complex, finite-frequency, uniform optical Kubo tensor and isolate real-valued microscopic response targets and independently computed structural features, without importing any published geometric answer or building a second bespoke learning pipeline?

This ticket is **calibration only**. Do not fit continuous coefficient functions, symbolically regress, or compare against any published final formula. Report actual measurements or failure. Do not start T002 yourself.

## Source-information barrier — mandatory

You are deliberately given a source-side microscopic observable but **not** the associated paper identity, final band-geometric formula, coefficient functions, or answer key. Do not search literature to infer the expected formula during this task. Do not reverse-engineer a source answer into the label code, target definitions, structural grammar, weights, or tolerance selection. Existing Q1/Mitscherling/Xiang benchmarks may be inspected only to reuse software abstractions, never to transfer their learned answer into this benchmark.

The online advisor will independently inspect the paper's final result **only after** a model and test have been frozen in a subsequent checkpoint.

## Physical scope

- Two-dimensional periodic, smooth, Hermitian, nondegenerate **two-band** Bloch models; one occupied band, one empty band, zero temperature and chemical potential in the global gap.
- External momentum exactly `q=0` (no `q^1`, no `q^2`).
- Positive optical frequencies `omega` and a strictly positive retarded regulator `eta`; independent variables and units are explicit.
- `e=hbar=a=1` for this benchmark.
- Interband, uniform **optical** response only; no claims about Drude, transport with scattering, phonons, or interacting systems.

## Microscopic source-side label (only permitted answer source)

For each momentum point, compute band energies `E_n` and matrix current vertices directly from `H` and analytic momentum derivatives `J_a=partial_a H`, with `J_a^{nm}=<u_n|J_a|u_m>`.

The band-resolved interband tensor kernel is

\[
\sigma_{ab}(k,z)
=i\sum_{n\ne m}\frac{f_n-f_m}{E_m-E_n}
\frac{J_a^{nm}J_b^{mn}}{E_n-E_m+z},
\qquad z=\omega+i\eta.
\]

Sum **both ordered interband pairs**; set `f_lower=1`, `f_upper=0`. Evaluate this raw velocity-current formula without calling any geometry module or importing candidate channels. Record the precise choice of current prefactor and complex Fourier convention. If independent validation identifies a convention mismatch, stop for online review; do not adjust prefactors until the desired coefficients appear.

Construct the Hermitian absorptive tensor

\[
\sigma^{abs}=(\sigma+\sigma^\dagger)/2.
\]

Expose two **real** pointwise targets:

\[
y_L(k,\omega)=\operatorname{Re}[\sigma^{abs}_{xx}],\qquad
y_H(k,\omega)=\operatorname{Im}[\sigma^{abs}_{xy}].
\]

These definitions are measurement projections of the microscopic tensor, not a geometric formula. Keep an option to return the unprojected complex tensor for diagnostics. Neither scalar target is to be replaced by a formula involving the geometric channels.

**Do not** use a pre-existing feature-based `g`, `Omega`, QGT, or optical-weight implementation to calculate either label.

## Reusable source code architecture

Inspect the **actual Git checkout** and the previously returned reorganization/Xiang work first. Confirm present symbols and module paths; do not overwrite unrelated user changes.

Expected reused paths (adapt if repository differs):

- `qgeom.observables.base.RawObservable` — existing observable protocol;
- `qgeom.discovery.pipeline.build_discovery_dataset` — existing label/feature split;
- `qgeom.discovery.tomography.tomograph_coefficients` — existing overdetermined solver;
- `qgeom.discovery.grammar.StructureGrammar` — existing structure registry;
- `qgeom.geometry.projectors` — existing spectral projector derivative features;
- `qgeom.core.model.MatrixJetModel`, `PointState` — existing local-probe types;
- `qgeom.validation.*` — existing provenance and freeze infrastructure.

Implement a **generic** (no paper name inside) reusable `qgeom.observables.optical` module containing a raw complex optical tensor evaluator and a Hermitian-absorptive projection helper, or extend an existing generic frequency-domain Kubo implementation if one is already present. Its code must not import geometry/discovery/benchmark modules.

Add a small benchmark-specific adapter under `qgeom.benchmarks.optical_tensor/` with model controls, structure grammar, and calibration runner. Do **not** duplicate tomography, dependency selection, spline fitting, split management, freeze management, or the result object.

Any generic API edit must be accompanied by `GENERIC_API_CHANGE_JUSTIFICATION.md` explaining why it generalizes beyond this benchmark.

## Generic structural grammar — hypotheses, not final answer

Construct all of the following from an independent spectral-projector/interband geometry backend, with per-channel names and tensor/parity metadata:

1. `g_xx`
2. `g_yy`
3. `g_xy`
4. `Omega_xy` with a documented sign convention
5. `v_lower_x_sq`
6. `v_upper_x_sq`

The same six candidates, including all decoys, must be supplied to **both** scalar targets. Do not prune terms because they are believed to be absent. Do not multiply any structural channel by an inverse gap, positive/negative power of gap, frequency rational function, Lorentzian, or any source-derived coefficient.

Raw coefficient coordinates for future learning may include `E_lower`, `E_upper`, `omega`, `eta`; these are **raw** quantities, not engineered spectral-function candidates.

## Frozen exposed calibration probes

A. **Local jets:** at each spectral setting use the same instantaneous two-band energies and independently varied Hermitian current matrices `J_x,J_y`. At fixed energies, allow diagonal and complex interband current entries to vary independently. Use a deterministic bank of 16 jets from a frozen explicit seed `20261018` or a hard-coded table. Freeze the jets and structure design **before evaluating raw labels**. For the 6-column design, require rank six and scaled condition number below 100. If it fails, return an honest conditioning failure; do not silently generate more jets from observed labels.

Use exposed spectral settings only:

`(E_lower,E_upper,omega,eta)`:

- `(-1.2, 1.2, 0.8, 0.12)`
- `(-1.2, 1.2, 2.2, 0.12)`
- `(-1.7, 1.7, 1.0, 0.12)`
- `(-1.7, 1.7, 3.1, 0.12)`

All are gapped; `eta` is strictly positive. With the same design at each point, feed arrays of shape `(4,16)` for each scalar target and `(4,16,6)` for structures into the existing generic tomography solver. The returned coefficient tables are **calibration data, not yet learned functions**.

B. **Small periodic diagnostic:** reuse or instantiate a two-band periodic Hamiltonian

\[
H(k)=d_0(k)I+t_x\sin k_x\sigma_x+t_y\sin k_y\sigma_y+
(m+\cos k_x+\cos k_y)\sigma_z
\]

on an endpoint-excluded `N=12` Brillouin-zone grid. Use exposed parameter controls only: `(m,t_x,t_y,d0)=(3.4,1.0,0.9,0)` and `(3.4,1.0,-0.9,0)` for isospectral orientation comparison. Make only a tiny numerical audit, **not** a Brillouin-zone response dataset sweep. Record observed direct gaps and numerical response tensor hermiticity. The orientation pair is a symmetry diagnostic, not a source-answer key.

Do not expose any new final Hamiltonians or reserve their parameters during T001. The subsequent function-learning ticket will predeclare train/validation/held-out spectra and Hamiltonians.

## Required independent checks

1. `H` and all `J_a` Hermitian; eigensystem residuals and occupations verified.
2. The two ordered interband terms are evaluated and checked, not just one resonance denominator.
3. `sigma_abs` Hermitian to `<=1e-11` in direct matrix norm.
4. Both scalar labels real to `<=1e-11`, with absolute errors near zero response.
5. Gauge rephasings of eigenvectors leave the raw Kubo tensor invariant to `<=1e-11`.
6. A separately implemented finite-frequency Liouvillian/linear-response route may serve as a control using the existing Xiang backend **only if the same physical tensor, normalization, frequency convention, and contact-term scope are proven equivalent**. Report common mathematical ingredients; do not claim independent coupling derivation merely because solvers are separate.
7. A nongeometric current-matrix brute-force trace on at least one fixed local jet, separately coded or analytically expanded, cross-checks the raw optical kernel to `<=1e-11`.
8. Generic tomography: rank 6, scaled condition <=100, normalized residual `<=1e-10`, subset stability `<=1e-8` (fallback absolute check for numerical zero), for **both** targets at every exposed setting.
9. A static import/dependency audit confirms raw optical Kubo does not import geometric target modules.
10. Existing Q1, Mitscherling and Xiang smoke tests remain passing, without expensive experiment reruns.

If any check cannot be established under the task budget, return partial evidence with a blocker rather than lowering the gate.

## Experimental interpretation guard

A pointwise coefficient decomposition can be nonunique if structures are algebraically dependent on the chosen probe family. Report rank/condition number; do not equate a good regression residual with unique physics. Finite-`eta` spectra do not automatically obey clean-limit optical sum rules; don't force agreement with a zero-broadening identity.

Do not use integrated BZ optical-weight equalities to manufacture the pointwise label. Such integrated identities are a separate post-freeze diagnostic and can have ambiguity under adding BZ total derivatives.

## Resource authorization

**Read the authoritative cumulative local ledger first.** The latest reviewed total was approximately `584.184 / 600` scientific-command seconds, leaving about `15.816` seconds. There is no budget reset for a new observable or a refactor.

T001 authorizes **at most 10 additional scientific-command seconds**; max **8 seconds per scientific subprocess**, single process, 2 CPU threads, no more than one repair cycle, no subagents, no paid model calls, no dependency installations, no large frequency/grid sweeps. If the actual ledger leaves less, reduce or stop; never exceed the `600`-second project ceiling. Ordinary editing/review is not a license for hidden large numerical runs.

If implementing and fully validating the new observable cannot fit in this ceiling, implement the narrowest safe subset, mark it BLOCKED/BUDGET_STOP and request Wen's explicit budget authorization before continuing.

## Return requirements

Return a single `OPTICAL_T001_return.zip` containing:

- `report.md` separating SOURCE / DERIVED / MEASURED / UNVERIFIED statements;
- actual source patch/diff and tests, not invented interfaces;
- `raw_optical_tensor_checks.csv`;
- `tomography_calibration.csv` for both labels;
- design rank/condition and gauge diagnostics;
- exact command line(s), stdout/stderr, dependency versions;
- import/dependency audit;
- source/dataset/config hashes, git diff/status;
- updated cumulative budget ledger;
- scientific limitations and one proposed next action.

Return one status: `READY_FOR_REVIEW`, `FAILED`, `BLOCKED`, or `BUDGET_STOP`. Do not publish/push to GitHub automatically. Do not start a spline or symbolic-discovery task after this return.
