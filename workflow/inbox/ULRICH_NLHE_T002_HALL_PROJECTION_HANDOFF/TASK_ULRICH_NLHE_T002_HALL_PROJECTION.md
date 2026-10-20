# ULRICH_NLHE_T002 — Source-independent quadratic Hall-tensor projection

**Version:** 1.0  
**Status:** PROPOSED; forwarding this exact task is authorization for one bounded local Codex/verifier checkpoint.  
**Scientific branch:** Ulrich et al. 2026, two-band second-order DC Green-function Kubo response, at external spatial `q=0`.  
**Output:** `ULRICH_NLHE_T002_return.zip`  
**Precondition:** T001 raw matrix-Kubo backend has been accepted **only at T=0**, and the live repository plus budget ledger have been inspected.  
**Scope:** Hall tensor projection and controls **only**; do not start geometric identification, coefficient tomography, symbolic search, or a new paper benchmark.

## 1. Scientific question

Can the already validated noninteracting second-order Green-function Kubo evaluator produce a mathematically well-defined, numerically stable **Hall-projected** second-order tensor, rather than treating every transverse response as Hall?

For a real electric field, with a response tensor satisfying `sigma[a,b,c] = sigma[a,c,b]`, define

\[
 j_a^{(2)}=\sum_{b,c}\sigma^{a;bc}E_bE_c.
\]

The fully symmetric dissipative/Ohmic tensor is the mathematical projector

\[
\sigma_{\rm O}^{a;bc}
=\frac{1}{3}\left(\sigma^{a;bc}+\sigma^{b;ca}+\sigma^{c;ab}\right),
\qquad
\sigma_{\rm H}^{a;bc}=\sigma^{a;bc}-\sigma_{\rm O}^{a;bc}.
\]

For the intended component in 2D,

\[
\boxed{\sigma_{\rm H}^{y;xx}=\frac23\left(\sigma^{y;xx}-\sigma^{x;xy}\right)}.
\]

This is a **definition of the target tensor**, derived from index symmetry, not the authors' final geometric result. The Hall part has `E_a sigma_H[a,b,c] E_b E_c = 0` for every real E, at each k point and after integration.

## 2. Exact permitted raw Kubo source

Reuse without changing the T001 Green-function expression at `T=0`:

\[
 Y_{a;bc}(k)=-\int d\epsilon\,f'(\epsilon)
 \operatorname{Re}\operatorname{tr}
 \left[A H_a(-G^RG^R)
       \left(H_bG^RH_c+H_cG^RH_b+H_{bc}\right)\right].
\]

\[
 G^R=(\epsilon+\mu-H+i\Gamma I)^{-1},\quad
 A=-(G^R-G^A)/(2\pi i),\quad
 H_a=\partial_aH,\quad H_{bc}=\partial_b\partial_cH.
\]

Fix `e = hbar = k_B = 1`, `T = 0`, constant `Gamma > 0`, and the **provisional supplement S8 unit-integral spectral normalization** accepted in T001. Do not assert that the normalization discrepancy with the printed main text is resolved. Do not introduce an extra factor `1/2` for equal electric-field indices. The general source bracket already includes `b <-> c` and the single full `Hbc` contact.

In particular:

\[
Y_{y;xx}\ \text{uses}\ (H_y,H_x,H_x,H_{xx}),
\qquad
Y_{x;xy}\ \text{uses}\ (H_x,H_x,H_y,H_{xy}).
\]

Both are calculated **independently from the orbital-basis raw evaluator**; no geometric formula enters either label.

## 3. Files/APIs that already exist: REUSE THEM

The accepted T001 return contains:

```text
src/qgeom/observables/nonlinear_dc.py
    NonlinearDCGreenFunction
    quadratic_dc_at_energy
    retarded_green
    spectral_density

src/qgeom/benchmarks/ulrich_nlhe/models.py
    PeriodicControl, controls(config), momentum_grid(N)

src/qgeom/benchmarks/ulrich_nlhe/observable.py
    configured_observable(...)

src/qgeom/benchmarks/ulrich_nlhe/run.py
    accounted T001 pilot and provenance
```

Read the **live repository**; paths may have been reorganized since T001, and live code wins. Preserve its tested semantics.

Introduce a generic pure tensor-algebra module, conceptually:

```text
src/qgeom/observables/tensor_projection.py
```

with an API equivalent to:

```python
projection = project_quadratic_tensor(raw_tensor, input_symmetric=True)
projection.ohmic
projection.hall
```

`raw_tensor` shape must be `(..., ndim, ndim, ndim)`, with indices `(a,b,c)` at the end; `ndim` must not be hard-coded to 2 in the pure projection function. Validate finite arrays, axes, and last-two-index exchange symmetry. Return the complete tensors with their original shape. The tensor projector is numerical tensor algebra **only**; it must not import Kubo, geometry, papers/benchmarks, tomography, or symbolic regression.

If the live code already contains a suitable generic projector, reuse it rather than duplicate it. If adding one, make it generally useful for nonlinear response observables.

Implement the Ulrich benchmark adapter to obtain the full 2D tensor from the **existing** `NonlinearDCGreenFunction` component evaluator:

```text
x;xx, x;xy, x;yy,
y;xx, y;xy, y;yy
```

Assign off-diagonal `(b,c)=(x,y)` and `(y,x)` identically after independently confirming input exchange. Keep all arrays of both `sigma_O` and `sigma_H`, as well as raw, in artifacts. Do not create another paper-specific Kubo trace.

## 4. Algebraic correctness tests (before the physics pilot)

Construct deterministic synthetic `sigma[a,b,c]` arrays (real-valued, symmetric in the last two indices) in dimensions `2,3,4`, including a leading batch dimension. The projection must satisfy:

\[
P_O^2=P_O,\quad P_H^2=P_H,\quad P_OP_H=P_HP_O=0,\quad P_O+P_H=I,
\]

where `P_H = I - P_O`.

Further checks:

- `sigma_O` is symmetric under **all permutations** of a,b,c.
- `sigma_H` is symmetric under b,c and has **zero fully symmetric part**.
- For at least 8 fixed real E vectors per dimension, `E_a sigma_H^{a;bc} E_b E_c` is zero to the declared tolerance.
- A fully symmetric synthetic tensor has zero Hall part; a synthetic tensor with zero total symmetrization has zero Ohmic part.
- Reject arrays with nonfinite entries, incorrect shapes, and appreciable b/c asymmetry; do not silently average invalid tensors to make them pass.

In 2D check component identities, at each k:

\[
\sigma_{\rm H}^{y;xx}=\frac23(\sigma^{y;xx}-\sigma^{x;xy}),
\qquad
\sigma_{\rm H}^{x;xy}=-\frac12\sigma_{\rm H}^{y;xx}.
\]

This test is independent of the Kubo backend and geometric answer.

## 5. Physical calibration on previously exposed controls

Reuse exactly the T001 models `U1`, `U2`, `UI` and their frozen parameter sets. They are **exposed calibration models**, not final holdouts.

Use the T001 conditions without modification:

- `N = 12, 20`, periodic `[-pi,pi)^2`, endpoint excluded.
- `T=0`, `Gamma=0.18`.
- U1 `mu=-2.90,-3.35`; U2 `mu=-3.05,-3.50`; UI `mu=-3.00`.
- Optional one U1 `N=12, mu=-2.90, Gamma=0.28` repeat only after all primary gates pass.

At each (model, N, mu, Gamma) evaluate the six independent tensor components, compose the full response tensor, project `O` and `H` **pointwise** at each k, then record their BZ means without inferring continuum convergence.

Numerical requirements:

1. **Input exchange**: explicitly compare directly evaluated `(x,y)` and `(y,x)` at several frozen k points for `sigma^{a;xy}`. Ensure the contact `H_xy=H_yx` and the original source exchange are both present.
2. **Eigenbasis diagnostic**: cross-check the new raw `sigma^{x;xy}` against a separately computed scalar-index eigenbasis sum on U1/U2/UI frozen k points; use no metric, curvature, or expected Hall formula.
3. **Projection identities**: check the full tensor algebra pointwise, including `E dot j_H=0` on the fixed E bank and the `2/3` component relation. Report raw, Ohmic and Hall pointwise ranges/means/RMS.
4. **Basis covariance**: apply a fixed momentum-independent orbital unitary transformation **consistently to H, Ha, Hbc**, then check the projected tensor. Do not claim momentum-dependent Bloch-basis covariance without proper transformed vertices.
5. **Energy-zero invariance**: shift H by `cI` and mu by c, keep derivative vertices unchanged, check the projected tensor.
6. **Inversion null**: for UI, BZ average of every cubic-in-E tensor component (raw, Ohmic and Hall) should cancel on the inversion-symmetric meshes, although pointwise values may be nonzero. Document actual absolute and normalized residuals.
7. **Signal gate**: at least one U1 or U2 fixed-k sample must exhibit a **nonzero projected Hall component** well above numerical noise; set threshold relative to that sample's raw tensor scale and record it. If none does, stop `INCONCLUSIVE_SIGNAL`; do not change parameters to engineer a positive signal.
8. **No incorrect convergence claim**: N12 vs N20 can be recorded only as a sensitivity diagnostic. T001 showed large BZ variations; do not treat these grids as converged integrated response.

Freeze test parameters, seeds, E vectors, and expected *algebraic* gates in a `T002_DESIGN_FREEZE.json` before producing scientific response samples. Do not alter them after seeing results.

## 6. Explicit numerical acceptance gates

Use the attached config for all thresholds:

- Tensor projector algebra residual (scale-normalized): <= `1e-12`.
- Raw component exchange `b/c`: <= `1e-11` relative or `1e-11` absolute.
- Full tensor decomposition `raw = ohmic + hall`: <= `1e-12` normalized.
- Energy-contraction Hall null normalized: <= `1e-11`.
- Direct raw `x;xy` vs independent eigenbasis: <= `1e-10` relative or `1e-11` absolute.
- Orbital unitary and energy-shift projected tensor controls: <= `1e-10` relative or `1e-11` absolute.
- UI inversion integrated residual: <= `max(1e-11,1e-10 * reference_raw_pointwise_scale)` absolute.
- Minimum sampled direct two-band gap positive; retain T001 diagnostic floor > 1 at pilot points.
- Nonzero signal: `|hall[y,x,x]| > 1e-8 * max_rms(raw_tensor, 1e-10)` on at least one frozen U1/U2 sample; record scale and guard against a numerical-zero false positive.

Do not waive gates; preserve negative findings. A failed gate means `FAILED`, `BLOCKED`, or `INCONCLUSIVE`, not promotion to learning.

## 7. Source and information boundary

Allowed: Ulrich main Eq. (2), supplemental S1/S8 normalization, T001 raw source code, and the purely algebraic symmetric/Hall tensor definition above (motivated by the paper's S4.1 distinction).

Forbidden during this task: paper's final geometric Eq. (4), Table I, supplemental S109/source-decomposition sections, or any Berry-curvature/metric-dipole expression used as a label or expected coefficient. Do not compare with an already-derived Hall geometric formula.

The source Hall/Ohmic classification is **not** an instruction to manually remove a physical contribution from labels. Project the **entire raw tensor first**.

## 8. Resource limits and authorization

Read the live cumulative ledger before running any scientific command; preserve the entire old prefix and count interrupted/failed commands conservatively. The last online-reviewed value is:

```text
710.435166800204 / 900 seconds.
```

This task authorizes **at most 100 additional scientific/test subprocess seconds**, with no change to the existing cumulative **900-second** ceiling, and at most **30 seconds per command**. This is larger than the T001 task's 60-second allowance, and well below the ~189.565 seconds remaining. Use CPU only, two numerical threads, one worker, at most two diagnosed repair-and-test cycles. No GPU, extra agents, external paid API, dependency installations, or automatic GitHub push.

**Wen's willingness to provide more time is not a license to silently reset or increase the 900-second cumulative ceiling.** If the live ledger is significantly higher or 100 seconds no longer fit, stop at the remaining budget and report a budget blocker. A later increased ceiling must be recorded explicitly and prospectively.

Avoid running the old full T001 pilot again. Reuse preserved code, cached labels where identical, and the current regression tests. This is a small local tensor-projection test, not a new numerical sweep.

## 9. Required return

Return exactly `ULRICH_NLHE_T002_return.zip` containing:

- `report.md` with factual scope, status (`READY_FOR_REVIEW`, `FAILED`, `BLOCKED`, `BUDGET_STOP`, `INCONCLUSIVE_SIGNAL`) and any failed checks.
- Actual new source modules/tests, or a reviewable git diff; imports/API summary.
- `T002_DESIGN_FREEZE.json` and hashes of live config, source, controls, RNG seed.
- `full_tensor_components.csv` (model, grid, mu, Gamma, component, pointwise RMS, extrema, BZ mean).
- `hall_projection_checks.csv` (idempotence, symmetry, decomposition, contraction, component identities; actual residuals).
- `raw_backend_xxy_checks.csv` with independent eigenbasis residuals.
- `basis_covariance_and_energy_shift.csv`, `inversion_null.csv`, `signal_gate.csv`, `grid_sensitivity.csv`.
- Compact `.npz` of raw, Ohmic and Hall component arrays, with shape/index ordering metadata, if comfortably within packet size.
- Exact executed commands/test stdout/stderr and Python/dependency versions.
- Git status before/after, file/source hashes and manifest, updated cumulative budget ledger and exposure register.
- A concise proposed next experiment (not executed).

Keep the return <=10 MiB if practical; no raw huge 2D sweeps. Preserve all previous results and tests.

## 10. Strict checkpoint decision

This task may demonstrate only that a **complete, microscopic Hall-projected label** is numerically consistent at T=0 for the chosen source convention.

It does **not**:
- recover Ulrich's geometric expression;
- validate finite-temperature quadrature (T001 failed that gate);
- establish BZ convergence or a clean-limit asymptotic expansion;
- provide full disorder/vertex-corrected nonlinear transport;
- authorize tomography or symbolic search.

Stop after returning the packet. The online advisor/Wen will decide whether the next geometric-discovery task may begin.
