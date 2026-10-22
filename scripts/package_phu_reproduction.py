"""Collect saved reproduction evidence; no scientific modules are imported."""
from pathlib import Path
import csv
import hashlib
import json
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='QGEOM_PHU_REPRO_20261022'
OUT=ROOT/'workflow/outbox'/TASK
WORK=ROOT/'workflow/work'/TASK
CHECKOUT=ROOT/'tmp/colleague-phu-phase2-8260166'


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def save(path,value):
    path.write_text(json.dumps(value,indent=2)+'\n',encoding='utf-8')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    state=read(ROOT/'workflow/state.json')
    assert not state['unreconciled_runs']
    task=state['per_task_consumption'][TASK]
    assert task['status']=='IMPLEMENTING', 'Reuse the completed return rather than finalizing twice'
    results={p.parent.name:read(p) for p in WORK.glob('*/metrics.json')}
    hall=results['hall-n256']
    intra=[results[f'intraband-z{i}-n256'] for i in range(1,7)]
    assert len(hall['rows'])==6 and all(r['passed'] for r in [hall]+intra)
    tests=results['unit-tests-repair01']; diag=results['finiteq-diagnosis']
    assert tests['tests']==63 and tests['failures']==6 and tests['errors']==0
    old=read(OUT/'submitted_files_sha256.json')
    changed=[name for name,value in old.items() if not (CHECKOUT/name).exists() or sha(CHECKOUT/name)!=value]
    assert not changed, changed
    save(OUT/'preservation_audit.json',dict(submitted_tracked_files=len(old),changed=changed,
         original_scientific_source_and_results_unchanged=True,canonical_prior_task_preserved=state['active_task_id']))
    with (ROOT/'workflow/budget_ledger.csv').open(encoding='utf-8',newline='') as stream:
        ledger=list(csv.DictReader(stream))
    commands=[r for r in ledger if r['task_id']==TASK and r['status']!='STARTED']
    assert abs(sum(float(r['elapsed_seconds']) for r in commands)-task['numerical_subprocess_seconds'])<1e-7
    assert task['numerical_subprocess_seconds']<=180 and state['cumulative_numerical_subprocess_seconds']<=1200
    order_max={str(n):max(v for r in intra for name,v in r['relative_l2'].items() if name.startswith(f'n{n}_')) for n in range(5)}
    stencil_max=max(r['exact_stencil']['2'] for r in diag['rows'].values())
    inverse_max=max(r['submitted_inverse']['2'] for r in diag['rows'].values())
    summary=dict(status='REPRODUCED_WITH_TEST_FAILURES',source_commit=hall['commit'],source_branch='feature/phu-phase2',
                 hall_q2=dict(models=6,grid=256,maximum_relative_l2=hall['maximum_relative_l2'],errors=hall['rows']),
                 intraband=dict(models=6,grid=256,nonzero_targets=19,coefficient_variants=2,maximum_by_order=order_max,
                                maximum_by_model={r['model']:r['maximum_relative_l2'] for r in intra}),
                 unit_tests=dict(top_level_tests=63,passing_top_level_tests=62,failing_top_level_tests=1,failed_subtests=6,
                                 errors=0,original_suite_passed=False,threshold_changed=False),
                 finite_q_diagnosis=dict(original_q2_error_max=inverse_max,exact_stencil_q2_error_max=stencil_max,
                                         original_threshold=1e-10,original_vandermonde_condition=diag['original_vandermonde_condition'],
                                         original_source_repaired=False),
                 independent_diagnostics=results['independent']['rows'],versions={k:hall[k] for k in ['python','numpy','platform']},
                 calculation_seconds=task['numerical_subprocess_seconds'],project_used_seconds=state['cumulative_numerical_subprocess_seconds'],
                 project_remaining_seconds=state['remaining_project_seconds'],refit=False,full_conductivity_q4_validated=False)
    save(OUT/'metrics.json',summary)
    save(OUT/'executed_commands.json',commands)
    for directory in WORK.iterdir():
        if directory.is_dir():
            shutil.copytree(directory,OUT/'runs'/directory.name,dirs_exist_ok=True)
    for name in ['scripts/check_phu_branch.py','scripts/run_framework_checks.py','scripts/run_support.py','scripts/package_phu_reproduction.py']:
        target=OUT/'reproduction_source'/name
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(ROOT/name,target)
    diff=subprocess.check_output(['git','diff','--','scripts/run_framework_checks.py'],cwd=ROOT,text=True)
    (OUT/'runner_changes.patch').write_text(diff,encoding='utf-8')
    copied=[]
    for base in ['studies/phu/q2_hall','studies/phu/intraband']:
        folder=CHECKOUT/base
        candidates=[folder/'config.json',folder/'heldout.json',folder/'library_frozen.json']
        candidates+=list((folder/'results').glob('selection_freeze*main.json'))
        for source in candidates:
            target=OUT/'submitted_evidence'/source.relative_to(CHECKOUT)
            target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(source,target)
            copied.append(source.relative_to(CHECKOUT).as_posix())
    report=f'''# Reproduction of Phu's momentum-expansion branch

**Outcome: frozen pointwise formulas reproduced; original test suite has six preserved subtest failures.**

Fetched `feature/phu-phase0`, `feature/phu-phase1`, `feature/phu-phase1b` and `feature/phu-phase2` from the configured GitHub remote. The latest phase2 commit is `{hall['commit']}`. It is checked out on local branch `review/phu-q-expansion-2026-10-22` at `tmp/colleague-phu-phase2-8260166/`. The user's main working checkout remains on `feature/framework-examples-2026-10-21`. No merge, commit or push occurred.

## What the calculation actually establishes

The interband result is the real antisymmetric coefficient multiplying q_x^2 in a **reduced static interband kernel**, evaluated pointwise in momentum. Phase 2 reconstructs the intraband current correlator F^VV through q_x^4. Its reduced kernel divides F by [epsilon_V(k)-epsilon_V(k+q)]^2, which starts at q^2 where v_x is nonzero. Thus the F expansion through q^4 supplies the reduced intraband kernel through q^2. It is **not a completed conductivity calculation through q^4**.

Neither replay establishes Brillouin-zone-integrated physical conductivity, Fermi-surface contributions, or arbitrary q directions. The original intraband Laurent checks exclude points near v_x=0; total-derivative expressions have singular primitives there. These limitations are also acknowledged in the colleague's report.

## Executed reproduction

No coefficients, libraries, fractions, Hamiltonians, splits or acceptance thresholds were refitted or changed. We reevaluated the primary Hall formula and all 19 nonzero intraband targets, both primary and pruned variants, on every point of the original six-model 256x256 grids. Summation in 4096-point chunks bounds memory and does not omit points. These models were already exposed by the colleague: this is reproduction, not fresh generalization evidence.

| Quantity | Local maximum relative L2 error | Result |
|---|---:|---|
| Interband Hall q2, six PHU_Y models, primary 20-term formula | {hall['maximum_relative_l2']:.8e} | Reproduced |
| Intraband F q2, six PHU_Z models, both variants | {order_max['2']:.8e} | Reproduced |
| Intraband F q3, same grids/variants | {order_max['3']:.8e} | Reproduced |
| Intraband F q4, same grids/variants | {order_max['4']:.8e} | Reproduced |
| Original test suite | 62/63 top-level methods pass; one method has 6 failed subtests | **Not fully passing** |

All replayed predictions meet the original 1e-8 selection limit. q4's worst case is PHU_Z1, real xx. Tiny fitted coefficients were retained; the 11-term Hall pruning diagnostic was not substituted for the primary 20-term result. All numeric entries, including F orders 0 and 1, are in `metrics.json` and per-command files.

## Diagnosed numerical failure

The unchanged `test_routes_agree` fails at n=2 for H1–H6: 3.46e-10 to {inverse_max:.8e}, above its 1e-10 limit. The test count 63 includes this single top-level method; the six failures are its model subtests. The submitted code inverts a Vandermonde matrix of small powers of the physical step. Its condition number here is {diag['original_vandermonde_condition']:.6e}.

A separately saved diagnostic kept the **same 13 sample nodes, h=0.04, N=20, models and polynomial degree 12**. It replaced only the construction of interpolation weights by exact integer/rational Lagrange-polynomial arithmetic, converted to floating point at evaluation. The largest n=2 error fell to {stencil_max:.8e}, below the unchanged 1e-10 limit. This supports an interpolation-conditioning diagnosis. The original code and failed suite were not patched or relabeled as passing. The diagnostic implementation is in the external reproduction driver.

## Independent numerical checks and accuracy limits

An independently written closed two-band spectral projector, P_V=(I-(H-tr(H)I/2)/r)/2, reproduced the finite-q intraband trace to below 4.8e-16 on PHU_Z1/Z3. It does not use the eigenvector-series or projector-jet recursion. Finite-q interpolation of that trace gives q4 relative errors of about 1.70e-8 and 7.53e-8 at the best of three declared steps; all steps, including worse ones, are saved. The smallest step worsens roundoff. Hence the q4 formula-vs-series agreement near 1e-11 is **not** an independent physical-accuracy certification at that precision.

Independent finite-q Richardson extraction of interband q2 gave 2.70e-11 and 1.03e-10 on these two models. A separately written scalar series division agreed with the existing intraband Hall q2 Laurent routine to 2.73e-13 and 1.36e-13, masking 3.32%/3.03% of points by the original velocity rule. That last check shares the F-series inputs: it is an assembly check, not independent physical validation or a full replay of the original assembled frozen-fit pipeline.

## Code findings and recommendation

See `CODE_REVIEW.md` for source line references. Three guards should be fixed before a new fitting campaign: the OLS fallback selects its pruned candidate even if validation fails; fallback currently applies beyond the documented n >= 3 amendment; and the assembly treats any missing coefficient file as a zero channel. Only the known n=0 imaginary-xy channel should be zero by definition. Full study scripts overwrite their saved results, so they were not executed here. These issues do not negate the reproduced frozen predictors.

Use the pointwise results as supported numerical reconstructions within the supplied libraries. Do not yet call them a proof, a unique minimal formula, full q4 conductivity, or integrated transport. The next implementation repair should address interpolation weights and validation/missing-file guards, preserving all submitted evidence. No such repair or next experiment was started.

## Provenance, accounting and replay

Local environment: Python {hall['python']}, NumPy {hall['numpy']}, {hall['platform']}; two CPU threads, one worker. The colleague reports macOS/Python 3.12.7/NumPy 2.5.4. All {len(old)} submitted tracked files were hashed before/after and are unchanged. Source commit, frozen configurations/coefficient files, executed commands, metrics, original failures and reproduction source are packaged. The canonical previous scientific task and pending review are preserved; the remote branch's older ledger was not imported.

New calculation time: {task['numerical_subprocess_seconds']:.9f} seconds of the 180-second task allocation. Cumulative project use: {state['cumulative_numerical_subprocess_seconds']:.9f}/1200 seconds; remaining: {state['remaining_project_seconds']:.9f} seconds. The 0.145-second initial worker failure is included: the one-process job prohibited its attempted git child, so the driver was repaired to read existing Git metadata directly. An earlier administrative preflight before authorization registration completed started no worker and is preserved separately.

Actual commands are listed in `executed_commands.json`; for example, from the canonical repository:

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_framework_checks.py --task {TASK} --timeout 44 hall-n256 scripts/check_phu_branch.py hall
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_framework_checks.py --task {TASK} --timeout 30 intraband-z6-n256 scripts/check_phu_branch.py intraband --case 5
```

These are execution records, not permission to reset/replay a closed task. Further runs need a separately authorized task within remaining resources. The new driver and the small accounted-runner extension are included as actual source; no submitted scientific source was changed. For source retrieval use the pinned commit above, not an unpinned moving branch. The packet's state/ledger copies are historical evidence, never replacements for a live ledger.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    task.update(status='REPRODUCED_WITH_TEST_FAILURES',no_further_execution_authorized=True,
                passed_formula_replay=True,original_unit_suite_passed=False)
    state['current_phu_reproduction_task'].update(status=task['status'],report_path=f'workflow/outbox/{TASK}/report.md',
                                                 consumed_seconds=task['numerical_subprocess_seconds'])
    state['latest_phu_reproduction_return_path']=f'workflow/outbox/{TASK}_return.zip'
    state['state_version']+=1
    save(ROOT/'workflow/state.json',state)
    agents=ROOT/'AGENTS.md'
    text=agents.read_text(encoding='utf-8')
    heading='## Authorized colleague branch reproduction — 2026-10-22\n\n'
    text=text.replace(heading,heading+f'Completed REPRODUCED_WITH_TEST_FAILURES. Full original-grid Hall q2 and intraband F0..F4 frozen predictions reproduce; the original 63-test suite retains six finite-q subtest failures. Exact interpolation-weight diagnosis passes the original q2 gate without changing submitted code. Read workflow/outbox/{TASK}/report.md. Task use {task["numerical_subprocess_seconds"]:.9f} s; cumulative {state["cumulative_numerical_subprocess_seconds"]:.9f}/1200. All 2956 submitted tracked files are unchanged. Reuse results; no more execution, merge or push is authorized by this task.\n\n',1)
    agents.write_text(text,encoding='utf-8')
    for name in ['workflow/state.json','workflow/budget_ledger.csv','AGENTS.md']:
        target=OUT/'after'/name;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,target)
    save(OUT/'provenance.json',dict(commit=hall['commit'],new_scientific_source_changes=0,
         submitted_files_unchanged=True,copied_submitted_evidence=copied,driver_sha256=sha(ROOT/'scripts/check_phu_branch.py'),
         runner_sha256=sha(ROOT/'scripts/run_framework_checks.py'),versions=summary['versions'],calculation_seconds=summary['calculation_seconds']))
    files=[p for p in OUT.rglob('*') if p.is_file() and p.name!='MANIFEST_SHA256.json']
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in files}
    save(OUT/'MANIFEST_SHA256.json',manifest)
    zip_path=OUT.with_name(TASK+'_return.zip')
    with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for p in files+[OUT/'MANIFEST_SHA256.json']:
            z.write(p,p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(zip_path) as z:
        assert z.testzip() is None
        for name,digest in manifest.items():
            assert hashlib.sha256(z.read(name)).hexdigest()==digest,name
    save(zip_path.with_suffix('.validation.json'),dict(valid=True,entries=len(files)+1,sha256=sha(zip_path),bytes=zip_path.stat().st_size))
    print(json.dumps(summary,indent=2))
    print(zip_path)


if __name__=='__main__':
    main()
