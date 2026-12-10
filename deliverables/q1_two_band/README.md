# Two-band benchmark deliverable

This folder supports the report's two-band benchmark, neural coefficient learning,
frozen-network distillation, and explicit energy-library sections. It packages
saved results from the reduced static interband, symmetric first-order momentum
response. The original LASSO/OLS baseline remains preserved in
[Q1_2B_T005](../../workflow/outbox/Q1_2B_T005/) and
[Q1_2B_T006](../../workflow/outbox/Q1_2B_T006/).

| Report result | Active source, relative to repository root | Frozen evidence in this folder |
|---|---|---|
| Independent matrix/Kubo labels, numerical geometry | `src/qgeom/benchmarks/q1_two_band/`; `configs/Q1_2B_SELECTION001.json` | [Selection/data study](evidence/Q1_2B_SELECTION001/) |
| Seven architectures, two paired seeds, continued optimization | `scripts/geometry_nn_tuning_data.py`, `geometry_nn_tuning_models.py`, `tune_geometry_network.py`, `refine_geometry_network.py` | [First pass](evidence/Q1_GEOMETRY_NN_TUNE/), [refinement](evidence/Q1_GEOMETRY_NN_REFINE/) |
| Frozen neural outputs distilled into a rational expression | `scripts/distill_slide5_network.py` | [Distillation](evidence/Q1_SLIDE5_DISTILL/) |
| Raw energies, staged library growth, derivative/gap terms | `scripts/run_raw_energy.py`, `run_staged_energy.py`, `check_staged_energy.py`, `run_gap_prune.py` | [Raw](evidence/Q1_RAW_ENERGY/), [staged](evidence/Q1_STAGED_ENERGY/), [audit](evidence/Q1_STAGED_AUDIT/), [pruned](evidence/Q1_GAP_PRUNE/) |
| Additional frozen rational/symbolic comparisons | `scripts/run_q1_rational.py`, `run_q1_symbolic_compare.py` | [Rational, including failed first attempt](evidence/Q1_RATIONAL/), [symbolic comparison](evidence/Q1_SYMBOLIC_COMPARE/) |

The common [data configuration](../../configs/Q1_2B_SELECTION001.json) supplies
the geometry/spectrum construction. The selection study is retained for this
provenance and its saved predictors; its acquisition comparison is not a new
main-report claim. Separate adaptive-sampling studies belong among the side tracks.

## Results to inspect

The validation-selected refined SiLU network is `mlp_2x32_silu_1202102`, with
1,316 parameters. Its original fresh in-domain response error is 0.1428%, and
the error in the two energy-dependent coefficient channels is 0.3181%.
All 28 first-pass/refined checkpoints, both seeds, validation histories, and
extrapolation outcomes are retained. See
[refinement results](evidence/Q1_GEOMETRY_NN_REFINE/refine-01/results.json) and
[model freeze](evidence/Q1_GEOMETRY_NN_REFINE/refine-01/model_freeze.json).

On the later matched distillation tests, the frozen network's in-domain response
error is 0.09048%, compared with 0.03932% for the distilled expression. The fitted
coefficient functions are approximately

```text
C1 =  0.9999430516131735 Sx/Delta
C2 = -1.0003544623564626 Sy/Delta
C3 = -1.0005672583090317
C4 =  0
```

These represent numerical recovery within a supplied arithmetic grammar. The known
coefficients were used for post-freeze evaluation, not neural training.
Rounding gives the known three-term form; its numerical-geometry response error
is higher than the unrounded fit. See
[matched tests](evidence/Q1_SLIDE5_DISTILL/distill-01/results.json) and
[all symbolic candidates](evidence/Q1_SLIDE5_DISTILL/distill-01/candidates.json).
Tests are exposed and cannot be described as fresh after later tuning.

The [staged-library scores](evidence/Q1_STAGED_ENERGY/train-01/scores.json) are
validation scores from a different experiment. They are not directly comparable
to the fresh distillation test table. The final direct fit and grouping of
energy derivatives are retained in
[gap-pruning scores](evidence/Q1_GAP_PRUNE/train-01/scores.json).

## Verify and restore saved inputs

Run from the repository root; neither command trains a model or changes the
scientific ledger:

```bash
python scripts/materialize_deliverable_evidence.py --verify-only
python scripts/materialize_deliverable_evidence.py
```

The first checks SHA-256 hashes. The second restores absent original paths under
`workflow/work/` and the five historical reference-loader inputs under
`workflow/outbox/`. It checks all archive files before copying, skips identical
existing files, and refuses to overwrite a different existing file. The
[manifest](MANIFEST_SHA256.json) maps every package file to its original path.

[Historical dependencies](historical_dependencies/) contains the NN001 weights
and normalization plus NN002 MultKAN/spline weights and normalization used by
the warm-start and reference loaders. These references used different historical
distributions; their scores are not controlled arms of the new tuning study.
Complete historical results and negative findings remain in the original outbox.

## Historical experiment entry points

The experiment scripts require NumPy/SciPy/PyTorch; plotting also uses Matplotlib.
Use the submission's environment instructions. `command.json`, `result.json`,
plans, hashes, and failure logs record the actual historical execution. Local
absolute paths in those immutable records describe the original computer.

The original accounted invocations had the following form, from the repository root:

```bash
python scripts/run_framework_checks.py --task Q1_GEOMETRY_NN_TUNE --timeout 235 tune-01 scripts/tune_geometry_network.py
python scripts/run_framework_checks.py --task Q1_GEOMETRY_NN_REFINE --timeout 145 refine-01 scripts/refine_geometry_network.py
python scripts/run_framework_checks.py --task Q1_SLIDE5_DISTILL --timeout 55 distill-01 scripts/distill_slide5_network.py
python scripts/run_framework_checks.py --task Q1_RAW_ENERGY train-01 scripts/run_raw_energy.py
python scripts/run_framework_checks.py --task Q1_STAGED_ENERGY train-01 scripts/run_staged_energy.py
python scripts/run_framework_checks.py --task Q1_STAGED_AUDIT test-01 scripts/check_staged_energy.py
python scripts/run_framework_checks.py --task Q1_GAP_PRUNE train-01 scripts/run_gap_prune.py
```

These are provenance examples, not a command sequence to rerun in the preserved
working checkout: tasks are closed and original output folders already exist.
The runner deliberately rejects completed runs. A new authorized calculation
needs its own bounded task/run registration and unused output label; do not
erase a completion record to bypass that guard. The runner creates and sets
`QGEOM_OUTPUT_DIR=<repo>/workflow/work/<task>/<label>`, sets `QGEOM_TASK_ID` and
`QGEOM_ACCOUNTED_RUN`, and limits CPU threads. Setting those variables by hand
does not authorize scientific execution. Saved-data verification is the default
submission check; hardware/time-limited optimization need not reproduce every
historical weight bit-for-bit.

Only redundant pre-run state/ledger copies were omitted from this export; their
originals remain unchanged and are listed in the manifest's exclusions. Small
execution logs are included because they preserve failure and stopping evidence.
