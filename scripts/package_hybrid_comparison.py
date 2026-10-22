"""Package existing hybrid evidence and close accounting; stdlib only."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='QGEOM_HYBRID_Q1_PILOT_20261022'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK

def read(path): return json.loads(path.read_text(encoding='utf-8'))
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def save(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(source,target):
    target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copy2(source,target)

def main():
    state=read(ROOT/'workflow/state.json');task=state['per_task_consumption'][TASK]
    if task['status']!='IMPLEMENTING' or state['unreconciled_runs']:
        raise SystemExit('Closed task or unreconciled run: inspect instead of repackaging')
    metrics=read(WORK/'comparison-01/metrics.json')
    checks=read(WORK/'unit-checks-01/metrics.json')
    assert metrics['status']=='COMPARISON_COMPLETE' and all(metrics['outcomes'].values())
    assert checks['passed'] and checks['tests']==14
    old=read(WORK/'before/workflow/state.json')
    protected=read(WORK/'before/protected_sha256.json')
    assert all(sha(ROOT/name)==value for name,value in protected.items())
    assert state['active_task_id']==old['active_task_id'] and state['scientific_status']==old['scientific_status']
    assert all(state['per_task_consumption'][key]==value for key,value in old['per_task_consumption'].items())
    ledger=ROOT/'workflow/budget_ledger.csv'
    assert ledger.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger.open(encoding='utf-8',newline='') as stream:
        rows=[row for row in csv.DictReader(stream) if row['task_id']==TASK and row['status']!='STARTED']
    used=sum(float(row['elapsed_seconds']) for row in rows)
    assert abs(used-task['numerical_subprocess_seconds'])<1e-9
    assert used<60 and state['cumulative_numerical_subprocess_seconds']<1200
    OUT.mkdir(exist_ok=False)
    for path in (WORK/'comparison-01').iterdir():
        if path.is_file(): copy(path,OUT/path.name)
    for path in (WORK/'unit-checks-01').iterdir():
        if path.is_file(): copy(path,OUT/'tests'/path.name)
    copy(WORK/'PLAN_FREEZE.json',OUT/'PLAN_FREEZE.json')
    copy(ROOT/'configs'/f'{TASK}.json',OUT/'config.json')
    copy(ROOT/'workflow/inbox'/f'{TASK}.md',OUT/'task_plan.md')
    save(OUT/'executed_commands.json',rows)
    save(OUT/'preservation_checks.json',dict(protected_file_count=len(protected),changed=[],
        prior_task_records_preserved=True,prior_active_task_preserved=True,ledger_prefix_preserved=True,
        no_historical_result_recomputed=True,source_manifest=protected))
    state['state_version']+=1
    task.update(status='COMPARISON_COMPLETE_READY_FOR_REVIEW',no_further_execution_authorized=True,
        passed_unit_tests=14,passed_pilot_checks=len(metrics['checks']),passed_outcome_gates=4)
    state['current_hybrid_comparison_task'].update(status=task['status'],closed_for_review=True,
        accepted_by_advisor=False,scientific_seconds=used,report_path=f'workflow/outbox/{TASK}/report.md',
        return_path=f'workflow/outbox/{TASK}_return.zip',
        selected_sparse_support=metrics['fixed_library_support'],
        worst_response_relative=metrics['worst_response_relative'],
        extrapolation_validated=False,fresh_geometry_claim=False)
    save(ROOT/'workflow/state.json',state)
    copy(ROOT/'workflow/state.json',OUT/'state_after.json')
    copy(ledger,OUT/'budget_ledger_after.csv')
    copy(WORK/'before/workflow/state.json',OUT/'state_before.json')
    copy(WORK/'before/workflow/budget_ledger.csv',OUT/'budget_ledger_before.csv')
    source=list(read(OUT/'source_manifest.json'))+[
        'scripts/check_hybrid_methods.py','scripts/prepare_hybrid_comparison.py',
        'scripts/package_hybrid_comparison.py','scripts/run_framework_checks.py',
        'tests/test_hybrid_geometry.py','tests/test_hybrid_library.py','tests/test_hybrid_bridge.py',
        'docs/HYBRID_METHODS.md',
    ]
    for name in source: copy(ROOT/name,OUT/'source'/name)
    save(OUT/'packaged_source_sha256.json',{name:sha(ROOT/name) for name in sorted(set(source))})
    provenance=dict(source_colleague_commit='82601666d111b70e87805df7a5553cbe5b177708',
        base_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT).decode().strip(),
        branch=subprocess.check_output(['git','branch','--show-current'],cwd=ROOT).decode().strip(),
        versions=metrics['versions'],environment=read(OUT/'command.json')['environment'],
        config_sha256=sha(ROOT/'configs'/f'{TASK}.json'),
        attribution='Four generic modules from Phu, unchanged apart from provenance headers; own bridge and Q1 integration.',
        fitted_models_frozen_before_test=True,numerical_threads=2,workers=1)
    save(OUT/'provenance.json',provenance)
    report=f'''# QGEOM_HYBRID_Q1_PILOT_20261022: combined-method comparison

Status: **COMPARISON_COMPLETE_READY_FOR_REVIEW**. Implementation and the fixed
pilot passed. This is a controlled Q1 comparison, not universal scientific
acceptance, an analytical proof, or authorization for another experiment.

## Implemented

Four attributed generic modules were ported from Phu's commit
82601666d111b70e87805df7a5553cbe5b177708: projector/energy jets, projector-trace
forms, and the interband/intraband candidate grammars. Their mathematical source
is unchanged. The new factorization bridge separates supplied energy products
from pure geometry without dividing by geometric values. It supports zero and
constant geometry, maps fitted constants into coefficient tables, and connects
to the existing tomography and smooth-learner representations.

The Q1 adapter uses our independent microscopic Kubo label implementation. All
previous scientific source files, archived outcomes, failures and task records
are preserved. No colleague study runner/fitting fallback or whole branch was
merged. The generic jet engine is multiband; the supplied grammars remain scoped
to the colleague's two-band, two-dimensional studies.

## Frozen comparison

H=(Sx sin kx+Sy sin ky)/2 I + Delta/2 n(k).sigma, evaluated at k=(0,0).
Raw domain: Delta in [1.5,4.5], Sx,Sy in [-0.6,0.6]. These are periodic,
noncrossing constant-gap models. TRAIN/validation/test contain 144/72/72 distinct
spectra. I01-I08 provide eight geometric probes; I09-I12 are additional exposed
geometry controls. All textures were already exposed by ID001. This does not
constitute fresh Hamiltonian-family validation or arbitrary-momentum validation.

Both arms receive identical microscopic labels and analytic geometry. Arm A fits
the known 12-term dictionary with LASSO plus OLS refitting. Arm B first measures
four coefficients by overdetermined tomography, then fits cubic tensor splines
in all three raw coordinates for every output. It receives no inverse-gap
feature, oracle dependency assignment, fixed constant/zero channel or analytic
coefficient teacher. Three fixed regularization values are compared on validation.
The coefficient identity is used only for diagnostics after both models freeze.

| Measured result | Supplied dictionary | Raw-coordinate spline hybrid |
|---|---:|---:|
| Worst relative response error, all 864 test labels | 1.1345135214394224e-15 | 4.650976246957529e-4 (0.04651%) |
| Worst relative response error, I09-I12 controls | 1.0005016006058543e-15 | 3.672396881763185e-4 (0.03672%) |
| Nonconstant coefficient relative error | approximately 1e-15 | 4.71354449936e-4 each |
| Constant coefficient absolute RMS error | 2.22e-16 | 9.42e-16 |
| Zero coefficient absolute RMS error | 0 | 2.80e-16 |
| Learned parameters | 3 selected constants from 12 candidates | 448 spline parameters |

The sparse support is [0,3,7], with unrounded coefficients approximately
(1,-1,-1). Tomography has maximum condition number 9.029686005760253 and maximum
relative reconstruction residual 2.092970702738534e-15. Both four-probe subsets
passed their rank, conditioning and consistency gates. Test labels were generated
only after PREDICTOR_FREEZE.json and a durable exposure record. Frozen model hashes
remain unchanged; serialization agrees and out-of-domain prediction is rejected.

All 14 focused tests passed, including exact complex three-band projector
derivatives through order five, gauge invariance, existing low-order agreement,
library rules and factorization. All 128 pilot correctness checks and four
declared outcome gates passed. There was no failed run, repair or changed gate.
The independent finite-q errors were 9.31756e-8 and 2.32930e-8 under step halving;
the 1e-15 regression residual is not independent physical accuracy at that precision.

## Interpretation

The prescribed dictionary is more compact and precise when it contains the
correct functional family. The hybrid is more flexible with respect to unknown
energy dependence; this experiment establishes accurate in-domain interpolation,
not extrapolation or automatic discovery of all geometric structures. High-order
grammar growth, linear dependencies and the need to match all relevant energy
derivatives remain. The same spline need not generalize beyond its declared box.
No new neural network, high-order response fit, symbolic distillation or
Brillouin-zone integral was computed. Historical finite-difference/NN results are
context, not a matched causal comparison. See docs/HYBRID_METHODS.md for the full
implementation map, comparison and future architecture assessment.

## Reproduction and accounting

Actually executed from the canonical repository:

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_framework_checks.py --task {TASK} --timeout 20 unit-checks-01 scripts/check_hybrid_methods.py
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_framework_checks.py --task {TASK} --timeout 25 comparison-01 scripts/run_hybrid_comparison.py
```

Python 3.13.1, NumPy 2.2.2, SciPy 1.15.3; two CPU threads, one worker. Matplotlib
was already available; comparison.png/pdf were produced and the PNG inspected.
No dependency was installed. Numerical/test subprocess use: **{used:.12f} s** of
the chosen 60-second task cap. Cumulative use: **{state['cumulative_numerical_subprocess_seconds']:.12f}/1200 s**;
remaining **{state['remaining_project_seconds']:.12f} s**. The ledger is appended,
never reset. The prior active scientific task and review status are preserved.

The task is now closed. Commands above are execution records; further execution
needs separate authorization within the live budget. Do not replace live state
with the packet snapshots. The return contains configurations, commands/logs,
models, development/test arrays, diagnostics, figure, executed source, source diff,
hash manifests and state/ledger snapshots. The local branch is
feature/hybrid-geometry-learning-2026-10-22; no GitHub push is part of this task.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    print('Evidence collected and task closed; add source diff before finalize_archive().')

def finalize_archive():
    assert read(ROOT/'workflow/state.json')['per_task_consumption'][TASK]['no_further_execution_authorized']
    assert (OUT/'code_changes.diff').exists()
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in OUT.rglob('*') if p.is_file() and p.name!='MANIFEST_SHA256.json'}
    save(OUT/'MANIFEST_SHA256.json',manifest)
    archive=ROOT/'workflow/outbox'/f'{TASK}_return.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for path in sorted(OUT.rglob('*')):
            if path.is_file():z.write(path,path.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert all(hashlib.sha256(z.read(name)).hexdigest()==value for name,value in manifest.items())
        assert TASK in z.read('report.md').decode('utf-8')
    save(archive.with_suffix('.validation.json'),dict(valid=True,sha256=sha(archive),entries=len(manifest)+1,bytes=archive.stat().st_size))
    print(archive,sha(archive))

if __name__=='__main__': main()
