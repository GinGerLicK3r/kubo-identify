# Finite-broadening longitudinal DC benchmark — MITS_DC_T001

The user supplied and authorized this handoff on 2026-10-17. The benchmark is
implemented in this repository, preserves the existing q1 branches, and is
READY_FOR_REVIEW. No final source-answer comparison has been performed locally.

## Target and independent paths

The label is the pointwise, energy-integrated matrix expression
`y_xx(k) = pi integral d epsilon (-f') tr[A vx A vx]`, using the supplied
Eq. (82), full 2x2 retarded/advanced matrix inverses, and `vx=partial_x H`.
The label backend has no band diagonalization, geometry, or library dependency.
Units are e=hbar=k_B=a=1; internal pseudospin has zero intracell displacement.

The independent feature path computes eigensystems, Hellmann-Feynman band
velocities, and centered periodic projector metrics. It integrates the three
permitted scalar spectral primitives Ipp, Imm and Ipm. These multiply the exact
18 manually prescribed velocity/metric candidates. The conventional metric is
`g_ij=Re Tr[(partial_i P)(partial_j P)]/2`.

M1-M3 train, M4 validates, and M5/M6 are final tests. Each has T=.15,
Gamma=.18/.4 and mu=-1.5/0/1.7. Primary grids are N64. Quadrature orders
64,96,160,256 were checked before fitting on fixed small M1/M4 subsets.
Order 160 was the smallest passing the maximum pointwise .1% change rule;
its worst change to 256 was .0026463%. Lower-order failures remain recorded.

## Frozen empirical result

The full OLS baseline, 11 Ridge penalties, and 31 LASSO penalties used training
RMS column scaling, no centering and no intercept. Seven distinct nonempty
supports were refitted by OLS and evaluated on all six M4 blocks. The selected
support has four terms:

```text
y_hat = 3.141439100800583 * Ipp_vpx2
      + 3.141475193633402 * Imm_vmx2
      + 0.22942610710924832 * Ipm_D1_gxx
      + 6.271761857906144 * Ipm_D2_gxx
```

This is **empirically recovered from the supplied candidate library**, not an
exact or proved equation. The Ipm_D1_gxx term is retained as selected; none of
the coefficients was rounded to a hypothesized source value or repaired.
The full-library scaled condition number is 32765.0; the selected support's
condition number is 11.7147.

Every validation and final-test block passes the 1% response criterion.
Validation aggregate error is .06455%, worst .12383%. Final-test aggregate
error is **.108825%**, worst **.234091%**. Aggregation is the RMS of per-block
relative L2 errors, and the report also lists every block's absolute RMS error.

## Numerical limitation

The frozen N64 formula was evaluated at N96 only for four prescribed M1/M4
blocks. Geometry becomes more accurate, but some frozen prediction errors
increase. For M4, Gamma=.4, mu=0, error grows from .123826% to .256737%.
Thus mesh sensitivity and possible absorption of finite-difference bias into
the fitted coefficients remain material. No refit, source-answer comparison,
N96 final test, or new condition was used to alter the result.

The pre-fit minimum-gap checks covered all six models at k=0, where the exact
global lower bound is attained. This was a spectrum-only safety inspection;
reserved final response and feature evaluation waited for the freeze hash.

## Implementation and evidence

- `qgeom.kubo`: raw matrix resolvents, spectral matrix and trace labels.
- `qgeom.observables.DCSymmetricConductivity`: observable specification.
- `qgeom.spectral`: independent primitive scalar energy integrals.
- `qgeom.basis.CandidateLibrary`: manual product library.
- `qgeom.discovery.discover_formula`: reusable fitting/validation API, using
  the existing numerical LASSO and least-squares machinery.
- [Example and exact manifests](../examples/mitscherling_dc_metric/README.md).
- [Return report](../workflow/outbox/MITS_DC_T001/report.md).
- [Review packet](../workflow/outbox/MITS_DC_T001_return.zip).

Four accounted stages each passed six tests; 558 numerical/dependency checks
passed. No numerical repair was needed. The original pre-execution syntax
check failure and discarded quadrature-order results are preserved. Measured
calculation time was 53.641168 seconds; cumulative use is 393.253581/600 seconds.
M5/M6 are now exposed. No further task is authorized; the advisor's source
comparison is the next proposed review action.
