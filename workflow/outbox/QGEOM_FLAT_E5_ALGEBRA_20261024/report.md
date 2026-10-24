# QGEOM_FLAT_E5_ALGEBRA_20261024: geometric and algebraic decomposition

Status: **EXACT_DECOMPOSITION_PROVED_READY_FOR_REVIEW**. Exact symbolic proof checks: 20.
No Hamiltonian sampling, regression or neural training was performed.

The source response recurrence, rational-function coefficients and formal
differential jets produced the decomposition. Integration-by-parts RREF
gives an explicit total-derivative certificate for each order. The saved
zero remainder is an exact identity, not a small sampled error. The previous
fit was read only after the derived result and certificate were saved.

Read [the derivation](source/docs/FLAT_BAND_GEOMETRIC_DERIVATION.md) and
[the geometric interpretation](source/docs/BLOCH_CURVE_GEOMETRY.md).
Full symbolic expressions, certificate signs, quotient ranks and checks are
in metrics.json and evidence/. The prior numerical pilot is preserved.
This algebraic result is limited to the stated flat, filled, clean 1D model
and is not a claim of bibliographic priority.

Actually executed from the repository root:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_framework_checks.py --task QGEOM_FLAT_E5_ALGEBRA_20261024 --timeout 20 proof-01 scripts/prove_flat_optical.py
```

All attempts are in executed_commands.json and evidence logs. The task guard
now prevents unrequested reruns. Calculation/test time:
2.919945000 seconds; project cumulative
1150.634779100/1200 seconds; remaining
49.365220900 seconds. Stop for review.
