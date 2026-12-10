# Multiband Hall q² deliverable

This folder supports the report's higher-order rational reconstruction, full
geometry-aware network comparison, and complete 47-term appendix. The target is
the **local ordered-pair conserved-current minus midpoint-current Hall q²
correction**. It is not the full conductivity or a converged Brillouin-zone
transport result.

| Report result | Active source, relative to repository root | Frozen evidence |
|---|---|---|
| Supplied 12-block energy/geometry catalog, 655 retained columns, 47 surviving terms | `scripts/run_q2_named_full.py` plus the attributed Phu phase-5 library | [Named full fit](evidence/Q2_NAMED_FULL/) |
| Raw-energy affine denominator and rationalized 47-term expression | `scripts/run_q2_rational_train.py`, `run_q2_named_energy_search.py` | [Rational training](evidence/Q2_RATIONAL_TRAIN/), [discrete spectral search](evidence/Q2_NAMED_SEARCH/) |
| Independent literal finite-q checks, named reference comparison | `scripts/run_q2_full_discovery.py`, `q2_reference_compare.py`, `check_q2_named_heldout.py` | [Full discovery](evidence/Q2_FULL_DISCOVERY/), [reference comparison](evidence/Q2_REFERENCE_COMPARE/), [named heldout](evidence/Q2_NAMED_HELDOUT/) |
| Full 930-output geometry basis, 25 latent functions, neural/rational comparison | `scripts/run_q2_geometry_network_full.py` | [Full experiment](evidence/Q2_GEOMETRY_NN_FULL/) |
| Fresh finite-q rediagonalization audit | `scripts/verify_q2_geometry_network.py` | [Independent audit](evidence/Q2_GEOMETRY_NN_VERIFY/) |

The active scripts use the attributed
[phase-5 snapshot](../../third_party/phu_phase5/), pinned to
`3efde62a59568d58a85e7b9e951794baebe551d2`. It includes
`f_library_frozen.json`, `f_fit.json` for post-freeze comparison, and
`translate_3D_n5.json`, with an isolated runtime import path. Frozen source hashes
describe the historical implementation, even when active import paths are made
portable for this package.

## Results and complete formula

Start with the [complete 47-term expression](evidence/Q2_RATIONAL_TRAIN/train-01/all-47.md),
[frozen rational coefficients](evidence/Q2_RATIONAL_TRAIN/train-01/frozen.json),
and [learned denominator](evidence/Q2_RATIONAL_TRAIN/train-01/rational_parameters.json).
All 47 rationalized nonzero coefficients match the named reference after freezing.
The denominator coefficient discrepancy from the pair gap is about 1.73e-15.
Fresh geometry block reconstruction error is 1.26e-14. The distinct, independent
finite-q test has 1,080 values and relative error **2.15166e-8**; see
[comparison](evidence/Q2_RATIONAL_TRAIN/train-01/comparison.json) and
[heldout test](evidence/Q2_RATIONAL_TRAIN/train-01/heldout.json).

The appendix's permutation operator, block divisors, spectator-band sums, and
the catalog's coefficient normalization must be used together. A 47-entry weight
table alone is not a complete evaluator. Numerical catalog recovery does not
establish algebraic minimality, universal validity, or publication priority.

## Neural comparison, including its failures

The full study uses five bands, a fixed external pair, 20 slopes and 30 mixed
Hessians. Numerical geometry rank reduction gives 930 energy-free columns;
training-only coefficient compression gives 25 latent outputs. These counts are
different from 655 energy/geometry products and 47 constant weights. They do not
form one reduction chain.

The selected `improved_silu_1202522` model has 0.682238% in-domain response error
and 0.647300% decoded-coefficient error. At high pair gaps the errors are
61.324993% and 90.786609%. The other improved seed's high-gap response error is
260.655%. All four checkpoints, both seeds' histories, all regime scores, data
arrays, normalizations, geometry names, and symbolic coefficients are retained:

- [Metrics](evidence/Q2_GEOMETRY_NN_FULL/experiment-01/metrics.csv)
- [All scores](evidence/Q2_GEOMETRY_NN_FULL/experiment-01/scores.json)
- [Network freeze](evidence/Q2_GEOMETRY_NN_FULL/experiment-01/network_freeze.json)
- [Geometry audit](evidence/Q2_GEOMETRY_NN_FULL/experiment-01/geometry_audit.json)
- [Rational distillation freeze](evidence/Q2_GEOMETRY_NN_FULL/experiment-01/symbolic_freeze.json)
- [Training arrays](evidence/Q2_GEOMETRY_NN_FULL/experiment-01/training.npz)
- [Test arrays](evidence/Q2_GEOMETRY_NN_FULL/experiment-01/tests.npz)

Rational distillation improves the network's transfer but does not recover the
exact formula. The matched-data direct rational fit remains substantially more
accurate. The 20-model [finite-q audit](evidence/Q2_GEOMETRY_NN_VERIFY/verify-01/)
is an independent implementation check, not a statistical extrapolation guarantee.
All final test sets are now exposed.

## Verify and restore saved inputs

From the repository root:

```bash
python scripts/materialize_deliverable_evidence.py --verify-only
python scripts/materialize_deliverable_evidence.py
```

These commands use only Python's standard library, perform no scientific calculations, and do
not modify accounting. The [manifest](MANIFEST_SHA256.json) records exact bytes,
hashes and original paths. Materialization restores missing historical paths and
refuses to overwrite a different existing file. Full neural arrays are included
because they enable evaluation of the frozen models without generating new labels.

## Historical experiment entry points

Use the repository's pinned environment and attributed phase-5 dependency.
The historical accounted entry points were:

```bash
python scripts/run_framework_checks.py --task Q2_NAMED_FULL named-01 scripts/run_q2_named_full.py
python scripts/run_framework_checks.py --task Q2_NAMED_SEARCH search-01 scripts/run_q2_named_energy_search.py
python scripts/run_framework_checks.py --task Q2_RATIONAL_TRAIN --timeout 10 train-01 scripts/run_q2_rational_train.py
python scripts/run_framework_checks.py --task Q2_GEOMETRY_NN_FULL --timeout 192 experiment-01 scripts/run_q2_geometry_network_full.py
python scripts/run_framework_checks.py --task Q2_GEOMETRY_NN_VERIFY verify-01 scripts/verify_q2_geometry_network.py
```

`command.json` and `result.json` in each evidence folder retain the exact recorded
timeout, interpreter, thread limits and outcome. These commands document the
experiment entry points; completed historical tasks cannot be rerun by the
guarded runner. A new calculation requires separate authorization, task/run
registration, and an unused output label. The runner creates and exports
`QGEOM_OUTPUT_DIR=<repo>/workflow/work/<task>/<label>` and the accounted-run
environment. Do not manually set that environment to bypass a closed task.
No retraining or fresh Kubo calculation was performed to package this deliverable.

The named-fit `block_cache` files are small fitted-block records needed to retain
the original staged result, not omitted binary caches. Failure/status records and
small execution logs are preserved.

The earlier three-sector neural pilot and periodic diagnostic are documented separately in
[supplementary](supplementary/README.md); neither substitutes for the main result.
