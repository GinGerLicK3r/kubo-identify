# kubo-identify

A reusable Python package for identifying a **user-specified candidate integrand** from an independently evaluated Kubo or reference response. Supply a finite Hermitian Hamiltonian `H(k)`, a reference callback, an explicit target rule, and a manual library of energy/spectral and geometric functions. The package computes both sides, fits coefficients, and tests the frozen expression on separate Hamiltonians.

For day-to-day development, see the [Git guide](GIT_GUIDE.md). The [initial verification evidence](evidence/README.md) is preserved separately from generated local runs. Automated tests run for pushes and pull requests.

This is numerical identification within a supplied library. It does not invent the library, certify analytic identities, or establish novelty. It supports any finite matrix size and momentum dimension that fit in memory, real or complex responses, pointwise or quadrature-integrated observations, and real or complex coefficients.

## Install and run

Python 3.10+ and NumPy 1.24+ are required. No network access, external service, GPU, or machine-learning framework is needed at runtime.

```console
python -m pip install .
kubo-identify demo --output artifacts/my_demo
kubo-identify run examples/custom_problem.py --output artifacts/my_problem
kubo-identify run examples/zero_frequency_limit.py --output artifacts/my_limit
```

Use `python -m kubo_identify` instead of the console command if preferred. For an offline install when dependencies are already present:

```console
python -m pip install --no-build-isolation --no-deps .
```

Or run directly from this checkout without installing, in PowerShell:

```powershell
$env:PYTHONPATH = "$PWD/src"
python -m kubo_identify demo --output artifacts/my_demo
python -m unittest discover -s tests -v
```

Each output directory must be fresh. The CLI exits with 0 for validated results (including explicitly nonunique fits), 1 for a response mismatch or unresolved target, and 2 for invalid input. Problem scripts are ordinary trusted Python and execute locally.

The bundled demo recovers

```text
I(k) = 2 sum_(m != 0) Re(T[0,m;0,0])/(E[m]-E[0])
     + 0.7 sum_(m != 0) Re(T[0,m;1,1])/(E[m]-E[0])
```

from a matrix-resolvent susceptibility, without constructing labels from these features. Three two-band Hamiltonians train the model; a distinct two-band Hamiltonian with a stronger second harmonic and a coupled three-band Hamiltonian validate it on a different mesh. The three-band validation checks that the recovered formula is not specific to a single interband gap. The known demo coefficients are checked in the tests, never supplied to the fitting routine.

## Your Hamiltonian, observable, target and library

Start by editing [examples/custom_problem.py](examples/custom_problem.py). A problem file exports a zero-argument `build_problem()` returning a `Problem`:

```python
import numpy as np
from kubo_identify import (
    Hamiltonian, Grid, Case, Reference, Derivative, Candidate, Library,
    spectral_geometry, metric, constant, FitOptions, Problem, recover,
)

def make_model(name, mass):
    def h(k):
        x = k[0]
        return np.array([[mass, np.exp(-1j*x)],
                         [np.exp(1j*x), -mass]])
    return Hamiltonian(name, h, dimension=1, metadata={"mass": mass})

def response(ctx, omega):
    # A standalone matrix calculation, not a combination of candidate features.
    e, u = np.linalg.eigh(ctx.h)
    v = u[:, 0]
    p = np.outer(v, v.conj())
    q = np.eye(len(v)) - p
    delta = ctx.h - e[0]*np.eye(len(v))
    rhs = q @ ctx.dh[0] @ v
    return sum(np.vdot(rhs, np.linalg.solve(delta + s*omega*q + p, rhs))
               for s in (-1, 1))

def build_problem():
    grid = Grid.periodic((16,))
    return Problem(
        reference=Reference("Symmetric susceptibility", response,
                            units="inverse energy", convention="hbar=1"),
        target=Derivative(order=2, taylor_coefficient=True),
        library=Library((spectral_geometry(0, 0, 0, -1),
                         metric(0, 0, 0), constant())),
        training=tuple(Case(make_model(f"train_{j}", m), grid)
                       for j, m in enumerate((0.7, 1.1, 1.8, 2.2))),
        validation=(Case(make_model("held", 1.5), Grid.periodic((23,))),),
        fit_options=FitOptions(method="stlsq", threshold=1e-3),
        validation_atol=1e-7, validation_rtol=1e-4,
    )

# Optional direct API usage:
# result = recover(build_problem())
# print(result.fit.expression)
# result.save("artifacts/new_result")
```

`Hamiltonian.derivative(k)`, if supplied, returns `(momentum_dimension, bands, bands)` matrices. Otherwise `H(k)` is differentiated with a five-point central stencil using `difference_step` (default `1e-4`). The model must be defined at stencil points, including near grid boundaries. No periodic wrapping is inferred. Reference callbacks receive read-only `ctx.h`, `ctx.dh`, `ctx.k` and `ctx.parameters`. External conditions such as chemical potential and temperature can be carried in `Case.parameters`; all needed Fermi factors, contact terms and normalizations belong to the reference or explicitly supplied candidates.

Callbacks must be deterministic and side-effect free. The reference and feature passes reevaluate the Hamiltonian independently. They share the same supplied physical model and derivative implementation, but never labels or candidate values. A Python callback can deliberately access outside state; this API separation is not a security sandbox or a proof of algebraic independence.

## Target rules and order of operations

- `Direct(at=0)`: evaluate the reference at one supplied control value.
- `Derivative(order=2, at=0, steps=(.04,.02,.01), radius=3)`: symmetric finite differences with successive-step Richardson extrapolation. The result is the derivative. Set `taylor_coefficient=True` to divide by `order!`.
- `Limit(offsets=(.16,.08,.04,.02,.01), powers=(1,2), at=0)`: one-sided extrapolation under the **user's assumption** `f(at+h)=L+a1*h+a2*h**2+...`. Signed offsets must approach zero from one side. Powers can be changed, for example to `(2,4)` for an even expansion, or positive fractional powers on the positive side.
- `Component(rule, part="real")` or `"imag"`: extract one component after evaluating the rule.
- Custom rule: implement `evaluate(reference_of_one_scalar) -> TargetResult(value, error_estimate, diagnostics)` and `describe() -> dict`. Diagnostics must include boolean `converged`. A callback can parameterize a prescribed path through multiple controls. For ordered nested limits or derivatives, implement that order explicitly in a custom rule/reference and describe it; the package never infers commutation.

`strict=True` is the default for numerical derivatives/limits: an error estimate exceeding `atol + rtol*abs(value)` raises `ConvergenceError`. With `strict=False`, the experiment can produce diagnostics, but any failed target gives status `TARGET_UNRESOLVED`. Refinement sensitivity is **not** a rigorous error bound and can miss a wrong asymptotic ansatz. Direct evaluation estimates no solver error.

At `mode="pointwise"`, the target is evaluated independently at each momentum. At `mode="integrated"`, the reference is first quadrature-summed at each control, then the rule acts on that scalar function; features are independently quadrature-summed. Thus integrated mode explicitly implements `target(sum_k w_k response(k,control))`. It does not assert that a singular limit commutes with a continuum integral. Integrated observations constrain integrals, so a recovered local expression can remain ambiguous up to total derivatives or other null contributions.

`Grid(points, weights)` accepts arbitrary finite real weights. `Grid.periodic(shape)` uses an endpoint-free rectangular mesh with weights summing to one; `normalized=False` integrates the coordinate volume. Physical measures such as `(2*pi)^-d`, cell volumes and charge/hbar factors are explicit user choices. A pointwise fit ignores quadrature weights; rows are equally weighted within each model.

Integrated features with `abs(sum(w*f)) <= 64*machine_epsilon*sum(abs(w*f))` are treated as unresolved cancellation and set to zero before column scaling. The raw values, thresholds and affected candidate indices are retained. This prevents roundoff in a null integral from becoming a spurious independent feature. It is not an estimate of quadrature error; refine the momentum mesh separately.

## Manual candidate functions and conventions

`Candidate("readable mathematical expression", callable, units="...")` wraps a scalar function of `SpectralContext`. The context exposes energies, eigenvectors, velocity matrices, momentum, external parameters and matrix data, but no labels. Built-ins can be composed using `*`, `+`, and `**`. Units are descriptive metadata, not a dimensional-analysis engine. Constants are included only if explicitly requested; there is no hidden intercept.

Built-ins: `energy(n)`, `gap(n,m)`, `metric(n,i,j)`, `berry_curvature(n,i,j)`, `pair_geometry(n,m,i,j,part=...)`, `spectral_geometry(n,i,j,power,part=...)`, `subspace_geometry(bands,i,j,part=...)`, `parameter(name)`, and `constant(value)`.

With energies sorted in ascending order,

```text
Delta_nm = E_m - E_n
T_nm,ij = <n|d_i H|m><m|d_j H|n> / Delta_nm^2
Q_n,ij = sum_(m != n) T_nm,ij
g_n,ij = Re Q_n,ij
Omega_n,ij = -2 Im Q_n,ij, using A_i = i <n|d_i n>
spectral_geometry(n,i,j,p) = sum_(m != n) Delta_nm^p * component(T_nm,ij)
```

For two bands, `gap(0,1)**-1 * metric(0,0,0)` is convenient. For general multiband systems, put the gap weight **inside** the interband sum with `spectral_geometry`; a single gap times the total metric is a different candidate.

An isolated-band geometry request raises `GapError` if any needed gap is at or below `gap_tolerance` (default `1e-8` in the supplied energy units). There is no silent regulator. `subspace_geometry` sums transitions from the specified subspace to its complement, allowing internal degeneracies while requiring a gap to the complement. This is its trace QGT, not the full non-Abelian connection. Band indices are energy ordered, not diabatically tracked. Arbitrary higher geometric tensors and spectral functions can be supplied as custom candidates.

For background on the geometry/response connection see [Kolodrubetz et al., Physics Reports 697 (2017)](https://arxiv.org/abs/1602.01062); for a multiband projector formulation see [Graf and Piéchon, Phys. Rev. B 104, 085114 (2021)](https://arxiv.org/abs/2102.09899). The convention and executable definitions above are the package's contract. The tests also compare with independently differentiated projectors and an analytic two-band metric/curvature.

## Identification, validation and interpretation

`FitOptions(method="linear")` performs least squares. `method="stlsq"` iterates least squares, removes coefficients below a stated threshold, and refits the retained support. Columns and response are scaled by weighted RMS before thresholding, so changing candidate units does not change support. The threshold is the absolute coefficient in this scaled basis, **not** a raw-unit coefficient cutoff. STLSQ is a heuristic and is not guaranteed to find the sparsest possible representation.

Real coefficients are the default; complex data are handled by stacking real and imaginary equations. Set `real_coefficients=False` for complex coefficients. Hamiltonians receive equal total training weight by default (`balance_models=True`). More samples from one model therefore do not dominate by accident. The low-level `fit()` also accepts explicit positive observation weights.

Validation Hamiltonian IDs must be disjoint, with distinct objects and matrix callbacks. Identical matrices on an identical sampled grid are also rejected even after relabeling. These checks catch common leakage but cannot prove physical distinctness; choose meaningful held-out models, preferably different functional forms or band counts. Multiple cases of one model (for external conditions) need distinct case names and the same model object. Validation never chooses thresholds, candidates, or coefficients. Training-only leave-one-Hamiltonian-out refits report support stability and coefficient spread. Do not repeatedly tune against a test set and then call it held out.

Reports include all coefficients, candidate expressions and units; scaled singular values, rank, condition number and null directions; selected-support diagnostics; per-model residuals; target refinement records; frozen split metadata; leave-one-model-out sensitivity; and evaluation timing. Rank deficiency is reported even if a sparse fit happens to select an apparently unique subset. A small residual is not sufficient evidence that coefficients are identifiable.

Statuses:

| Status | Meaning |
|---|---|
| `VALIDATED_ON_HELD_OUT_MODELS` | Training and validation pass explicit residual tolerances; targets converge; full sampled library is numerically full rank. |
| `VALIDATED_NONUNIQUE` | Responses pass, but the training library is rank deficient; the coefficient representation is not unique. |
| `MISMATCH` | Training or validation fails the stated tolerances. The supplied library/target may be inadequate. |
| `TARGET_UNRESOLVED` | At least one target failed its refinement check under a non-strict rule. |

No status is an analytic proof. Ill-conditioned full-rank designs can still have unstable coefficients; see the warnings and model-omission diagnostics. Discretization in `k`, matrix-derivative steps, truncation, external solver errors and unknown physics require separate convergence studies. A finite sample cannot establish a continuum identity.

## Saved artifacts and reuse

`Recovery.save(directory)` writes:

- `REPORT.md`: recovered candidate integrand, coefficients, per-model validation and interpretation.
- `report.json`: complete machine-readable specification, model metadata, source excerpts/hashes, grids, rules, coefficients, singular values and diagnostics. Complex values use `{ "real": ..., "imag": ... }`.
- `data.npz`: independently computed feature matrices and labels, label error estimates, predictions and residuals for both splits. Load with `np.load(..., allow_pickle=False)`.
- `MANIFEST.sha256`: artifact checksums. The CLI also copies the main problem script; keep imported helpers and closure parameters with it for reproduction.

`load_fit("artifacts/my_problem/report.json")` loads a predictor without executing source or unpickling objects. Use `fit.predict(X)` only with columns in exactly `fit.expressions` order. `compute_dataset(...)` is public for separately exporting labels/features or applying the fitted expression to new cases. The library never uses `eval` to interpret an expression string.

## Verification

```console
python tools/verify.py
```

This runs the unit/integration suite, both CLI demo modes, the editable user problem, and the one-sided imaginary-frequency limit example through the CLI. It saves logs and timing in a fresh directory under `artifacts/verification_*`. Tests cover analytic/projector geometry, basis invariance, multiband response recovery, finite differences, derivative factorials, one-sided limits, complex fits, unit scaling, rank deficiency, zero responses, split leakage, deliberately wrong candidates, unresolved targets, integration weights, roundoff cancellation and report/checksum round trips. They do not claim to validate arbitrary user callbacks.
