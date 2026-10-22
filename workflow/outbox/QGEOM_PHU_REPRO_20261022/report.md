# Reproduction of Phu's momentum-expansion branch

**Outcome: frozen pointwise formulas reproduced; original test suite has six preserved subtest failures.**

Fetched `feature/phu-phase0`, `feature/phu-phase1`, `feature/phu-phase1b` and `feature/phu-phase2` from the configured GitHub remote. The latest phase2 commit is `82601666d111b70e87805df7a5553cbe5b177708`. It is checked out on local branch `review/phu-q-expansion-2026-10-22` at `tmp/colleague-phu-phase2-8260166/`. The user's main working checkout remains on `feature/framework-examples-2026-10-21`. No merge, commit or push occurred.

## What the calculation actually establishes

The interband result is the real antisymmetric coefficient multiplying q_x^2 in a **reduced static interband kernel**, evaluated pointwise in momentum. Phase 2 reconstructs the intraband current correlator F^VV through q_x^4. Its reduced kernel divides F by [epsilon_V(k)-epsilon_V(k+q)]^2, which starts at q^2 where v_x is nonzero. Thus the F expansion through q^4 supplies the reduced intraband kernel through q^2. It is **not a completed conductivity calculation through q^4**.

Neither replay establishes Brillouin-zone-integrated physical conductivity, Fermi-surface contributions, or arbitrary q directions. The original intraband Laurent checks exclude points near v_x=0; total-derivative expressions have singular primitives there. These limitations are also acknowledged in the colleague's report.

## Executed reproduction

No coefficients, libraries, fractions, Hamiltonians, splits or acceptance thresholds were refitted or changed. We reevaluated the primary Hall formula and all 19 nonzero intraband targets, both primary and pruned variants, on every point of the original six-model 256x256 grids. Summation in 4096-point chunks bounds memory and does not omit points. These models were already exposed by the colleague: this is reproduction, not fresh generalization evidence.

| Quantity | Local maximum relative L2 error | Result |
|---|---:|---|
| Interband Hall q2, six PHU_Y models, primary 20-term formula | 3.45907784e-14 | Reproduced |
| Intraband F q2, six PHU_Z models, both variants | 1.30526483e-14 | Reproduced |
| Intraband F q3, same grids/variants | 3.55909028e-14 | Reproduced |
| Intraband F q4, same grids/variants | 5.74987132e-11 | Reproduced |
| Original test suite | 62/63 top-level methods pass; one method has 6 failed subtests | **Not fully passing** |

All replayed predictions meet the original 1e-8 selection limit. q4's worst case is PHU_Z1, real xx. Tiny fitted coefficients were retained; the 11-term Hall pruning diagnostic was not substituted for the primary 20-term result. All numeric entries, including F orders 0 and 1, are in `metrics.json` and per-command files.

## Diagnosed numerical failure

The unchanged `test_routes_agree` fails at n=2 for H1–H6: 3.46e-10 to 5.71360673e-10, above its 1e-10 limit. The test count 63 includes this single top-level method; the six failures are its model subtests. The submitted code inverts a Vandermonde matrix of small powers of the physical step. Its condition number here is 7.455089e+11.

A separately saved diagnostic kept the **same 13 sample nodes, h=0.04, N=20, models and polynomial degree 12**. It replaced only the construction of interpolation weights by exact integer/rational Lagrange-polynomial arithmetic, converted to floating point at evaluation. The largest n=2 error fell to 2.08043915e-11, below the unchanged 1e-10 limit. This supports an interpolation-conditioning diagnosis. The original code and failed suite were not patched or relabeled as passing. The diagnostic implementation is in the external reproduction driver.

## Independent numerical checks and accuracy limits

An independently written closed two-band spectral projector, P_V=(I-(H-tr(H)I/2)/r)/2, reproduced the finite-q intraband trace to below 4.8e-16 on PHU_Z1/Z3. It does not use the eigenvector-series or projector-jet recursion. Finite-q interpolation of that trace gives q4 relative errors of about 1.70e-8 and 7.53e-8 at the best of three declared steps; all steps, including worse ones, are saved. The smallest step worsens roundoff. Hence the q4 formula-vs-series agreement near 1e-11 is **not** an independent physical-accuracy certification at that precision.

Independent finite-q Richardson extraction of interband q2 gave 2.70e-11 and 1.03e-10 on these two models. A separately written scalar series division agreed with the existing intraband Hall q2 Laurent routine to 2.73e-13 and 1.36e-13, masking 3.32%/3.03% of points by the original velocity rule. That last check shares the F-series inputs: it is an assembly check, not independent physical validation or a full replay of the original assembled frozen-fit pipeline.

## Code findings and recommendation

See `CODE_REVIEW.md` for source line references. Three guards should be fixed before a new fitting campaign: the OLS fallback selects its pruned candidate even if validation fails; fallback currently applies beyond the documented n >= 3 amendment; and the assembly treats any missing coefficient file as a zero channel. Only the known n=0 imaginary-xy channel should be zero by definition. Full study scripts overwrite their saved results, so they were not executed here. These issues do not negate the reproduced frozen predictors.

Use the pointwise results as supported numerical reconstructions within the supplied libraries. Do not yet call them a proof, a unique minimal formula, full q4 conductivity, or integrated transport. The next implementation repair should address interpolation weights and validation/missing-file guards, preserving all submitted evidence. No such repair or next experiment was started.

## Provenance, accounting and replay

Local environment: Python 3.13.1, NumPy 2.2.2, Windows-11-10.0.26100-SP0; two CPU threads, one worker. The colleague reports macOS/Python 3.12.7/NumPy 2.5.4. All 2956 submitted tracked files were hashed before/after and are unchanged. Source commit, frozen configurations/coefficient files, executed commands, metrics, original failures and reproduction source are packaged. The canonical previous scientific task and pending review are preserved; the remote branch's older ledger was not imported.

New calculation time: 155.949661100 seconds of the 180-second task allocation. Cumulative project use: 1129.557649800/1200 seconds; remaining: 70.442350200 seconds. The 0.145-second initial worker failure is included: the one-process job prohibited its attempted git child, so the driver was repaired to read existing Git metadata directly. An earlier administrative preflight before authorization registration completed started no worker and is preserved separately.

Actual commands are listed in `executed_commands.json`; for example, from the canonical repository:

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_framework_checks.py --task QGEOM_PHU_REPRO_20261022 --timeout 44 hall-n256 scripts/check_phu_branch.py hall
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_framework_checks.py --task QGEOM_PHU_REPRO_20261022 --timeout 30 intraband-z6-n256 scripts/check_phu_branch.py intraband --case 5
```

These are execution records, not permission to reset/replay a closed task. Further runs need a separately authorized task within remaining resources. The new driver and the small accounted-runner extension are included as actual source; no submitted scientific source was changed. For source retrieval use the pinned commit above, not an unpinned moving branch. The packet's state/ledger copies are historical evidence, never replacements for a live ledger.
