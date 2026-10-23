# QGEOM_EFIELD35_PILOT_20261022: third- and fifth-harmonic optical current

Status: **E3_E5_CALIBRATION_PASS_READY_FOR_REVIEW**. The user selected electric-field order E3/E5 optical
current. This is a new response-engine calibration, not a learned geometric
formula, full fifth-order susceptibility, nonlinear DC result, or material prediction.

## Implementation and physical definition

Complete 1D two-component lattice models with co-located internal components,
H(k+A), current -dH/dk, one filled lower band, T=0, clean adiabatic preparation.
A(t)=a exp(-i omega t)+a* exp(i omega t), E+=i omega a. The leading nth harmonic
is j_n=sigma_n E+^n. Units |e|=hbar=lattice spacing=1; spin multiplicity one;
BZ measure dk/(2 pi). All harmonics through five lie below the direct gap.

The orbital-matrix density hierarchy includes every Hamiltonian contact through
order five and every current contact through order five (H derivatives through
six). Independent entrywise spectral evaluation and a directly sampled
finite-field Sambe/Floquet calculation check the labels. Floquet sampling does
not read response coefficients or Hamiltonian jets. Full conventions and
derivation are in source/docs/HIGH_ORDER_OPTICAL_CURRENT.md.

## Executed evidence

Focused tests: 10, passed: True.
Pilot checks: 357. Summary:

```json
{
  "pointwise_cases": 12,
  "floquet_eigensolves": 48,
  "bz_blocks": 12,
  "worst_extrapolated_relative_with_absolute_floor": {
    "1": 3.779647706321628e-07,
    "3": 1.325622145786693e-06,
    "5": 3.7206935882166344e-06
  },
  "worst_floquet_refinement_relative_with_absolute_floor": {
    "1": 8.866286412615799e-13,
    "3": 3.113712798545338e-09,
    "5": 4.670512064345987e-06
  },
  "max_BZ_conductivity": {
    "3": 0.005593068939075681,
    "5": 0.01081697821408414
  },
  "geometry_formula_learned": false
}
```

Three fixed Hamiltonians, two input frequencies, two pointwise anchors,
32/64-point periodic BZ grids; finite-field positive amplitudes .06/.04/.02;
Floquet cutoff/time grid 7/128 and 9/192. The small-amplitude intercept uses a
fixed quadratic in a^2. Raw currents, contact sectors, diagnostics, inputs and
checks are in evidence/. Failed checks and every attempted run are preserved.
Pass means the stated finite tests passed, not an identity theorem.

Worst BZ 32-to-64 relative changes: {"3": 1.0822144408879619e-06, "5": 0.0012775441214908144}. Integrated
accuracy is therefore not the pointwise extrapolation accuracy. The plotted
finite-amplitude curves retain substantial fifth-harmonic contamination before
extrapolation. Raw finite-amplitude response is not equated with the leading
coefficient. No failed tests or numerical repairs occurred in this execution.

## Reproduction and accounting

Actually executed commands (including failures, if any) are in executed_commands.json
and each evidence run's command.json/test_output.txt/result.json. The runner
prevents rerunning a closed task; reuse this packet unless a new run is authorized.

The following parent commands were actually executed from the repository root:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_framework_checks.py --task QGEOM_EFIELD35_PILOT_20261022 --timeout 20 tests-01 scripts/check_harmonic_current.py
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_framework_checks.py --task QGEOM_EFIELD35_PILOT_20261022 --timeout 25 pilot-01 scripts/run_harmonic_pilot.py
```

Task scientific/test time: 6.312881000 s. Project cumulative:
1143.052620200/1200 s; remaining
56.947379800 s. No budget reset. All prior source,
task states, failures and cumulative ledger prefix were preserved.

## Interpretation

This supplies validated E3/E5 response targets for a subsequent geometric
discovery task. No LASSO, neural training, symbolic fit, or coefficient-function
learning ran. The quadratic amplitude extrapolation is a numerical convergence
check, not the sought geometric regression. No disorder, absorption across
resonances, mixed-frequency Kerr response, arbitrary orbital embedding, or
strong-field pulse dynamics is established. BZ accuracy is limited to the
fixed two-grid check. Stop for review; no automatic next task or GitHub push.
