"""Return the saved source-restricted DC experiment. Stdlib only; no refitting."""
import ast
import csv
import difflib
import hashlib
import json
from pathlib import Path
import re
import shutil
import struct
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1];TASK='MITS_DC_T001'
WORK=ROOT/'workflow/work'/TASK;OUT=ROOT/'workflow/outbox'/TASK
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):b.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(a,b)
def csv_table(p,rows):
    if not rows:return
    with p.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
def array_headers(p):
    result={}
    with zipfile.ZipFile(p) as z:
        for name in z.namelist():
            with z.open(name) as f:
                assert f.read(6)==b'\x93NUMPY'
                major,minor=f.read(2);size=struct.unpack('<H' if major==1 else '<I',f.read(2 if major==1 else 4))[0]
                header=ast.literal_eval(f.read(size).decode('utf-8' if major==3 else 'latin1'))
                result[name[:-4]]=dict(shape=list(header['shape']),dtype=header['descr'])
    return result

def main():
    assert not OUT.exists(),'Preserve an existing packet; inspect instead of replacing it'
    plan=read(WORK/'prepared_plan.json');m=read(WORK/'scientific_state.json');state=read(ROOT/'workflow/state.json')
    before=read(WORK/'before/workflow/state.json')
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    starts=[r['command_id'] for r in ledger if r['status']=='STARTED'];ends=[r for r in ledger if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    rows=[r for r in ends if r['task_id']==TASK];runs=[r for r in rows if not r['attempt_id'].startswith('controls-')]
    assert (ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    for rel,h in plan['protected_sha256'].items():assert sha(ROOT/rel)==h,rel
    for rel,h in read(WORK/'source_manifest.json').items():
        assert sha(ROOT/rel)==h,rel
        assert sha(WORK/'executed_source'/rel)==h,rel
    spent=state['per_task_consumption'][TASK]['numerical_subprocess_seconds'];total=state['cumulative_numerical_subprocess_seconds']
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-spent)<1e-8
    assert abs(total-sum(float(r['elapsed_seconds']) for r in ends))<1e-8
    success=m.get('complete',False) and all(r['status']=='PASSED' for r in runs) and not m['required_failures']
    status='READY_FOR_REVIEW' if success else 'BUDGET_STOP' if any(r['status']=='TIMED_OUT' for r in runs) else 'FAILED'
    OUT.mkdir()
    shutil.copytree(WORK/'executed_source',OUT/'executed_source')
    for name in ('prepared_plan.json','scientific_state.json','source_manifest.json','events.jsonl','QUADRATURE_FREEZE.json',
        'SELECTION_FREEZE.json','selection_table.json','baseline_hashes.json','git_status_before.txt','static_checks.log',
        'configuration_before_metadata_correction.json'):
        if (WORK/name).exists():copy(WORK/name,OUT/name)
    copy(WORK/'scientific_state.json',OUT/'metrics.json')
    copy(ROOT/f'configs/{TASK}.json',OUT/'configuration.json')
    copy(ROOT/f'workflow/inbox/{TASK}.md',OUT/'task.md')
    shutil.copytree(ROOT/'workflow/inbox/mitscherling_dc_next',OUT/'incoming_handoff')
    tests=[]
    for row in rows:
        folder=ROOT/json.loads(row['notes'])['output']
        for p in folder.iterdir():
            if p.is_file():copy(p,OUT/'logs'/folder.name/p.name)
        text=(folder/'test_output.txt').read_text(encoding='utf-8');match=re.search(r'Ran (\d+) tests',text)
        tests.append(dict(attempt=row['attempt_id'],status=row['status'],tests_run=int(match.group(1)) if match else 0))
    cache_manifest=[]
    for p in sorted((WORK/'cache').glob('*.npz')):
        included=(p.name.endswith('_N64.npz') and '_bands' not in p.name) or p.name.endswith('_prediction.npz')
        cache_manifest.append(dict(path=p.relative_to(ROOT).as_posix(),sha256=sha(p),bytes=p.stat().st_size,
            arrays=array_headers(p),included_in_packet=included))
        if included:copy(p,OUT/'datasets'/p.name)
    write(OUT/'cache_manifest.json',cache_manifest)
    cfg=plan['config'];reg=m.get('regression',{});selected=reg.get('selected')
    csv_table(OUT/'quadrature_convergence.csv',m['quadrature_rows'])
    geometry_rows=[]
    for name,g in m['geometry'].items():
        for component,err in g['errors'].items():geometry_rows.append(dict(model_grid=name,component=component,**err))
    csv_table(OUT/'geometry_convergence.csv',geometry_rows)
    csv_table(OUT/'numerical_checks.csv',[dict(stage=c['stage'],context=json.dumps({k:v for k,v in c.items() if k not in ('stage','name','value','limit','status')}),
        name=c['name'],value=c['value'],limit=c['limit'],status=c['status']) for c in m['checks']])
    results=[]
    if selected:
        for cid,er in selected['validation_errors'].items():results.append(dict(role='validation',block=cid,N=64,**er,goal_met=er['relative_l2']<.01))
    for cid,er in m.get('final_test_errors',{}).items():results.append(dict(role='final_test',block=cid,N=64,**er))
    for cid,er in m.get('refinement',{}).items():results.append(dict(role='refinement',block=cid,N=96,**er,goal_met=er['relative_l2']<.01))
    csv_table(OUT/'response_errors.csv',results)
    selection_rows=[]
    if reg:
        for method,records in [('OLS',[reg['full_ols']]),('Ridge',reg['ridge']),('LASSO_support_OLS',reg['refits'])]:
            for i,r in enumerate(records):selection_rows.append(dict(method=method,index=i,support=json.dumps(r.get('support')),
                lambda_value=r.get('first_lambda',r.get('lambda_value')),validation_aggregate=r['validation_aggregate'],
                acceptable=r['acceptable'],physical_coefficients=json.dumps(r['beta'])))
        csv_table(OUT/'selection_table.csv',selection_rows)
        csv_table(OUT/'lasso_path.csv',[dict(index=r['path_index'],lambda_value=r['lambda_value'],support=json.dumps(r['support']),
            sweeps=r['sweeps'],kkt_normalized=r['kkt_normalized'],converged=r['converged']) for r in reg['lasso']])
    learned_rows=[dict(index=i,name=cfg['candidates'][i]['name'],coefficient=selected['beta'][i]) for i in selected['support']] if selected else []
    csv_table(OUT/'learned_coefficients.csv',learned_rows)
    max_quad=max(r['maximum_pointwise_relative'] or 0 for r in m['quadrature_rows'] if r['low_order']==m.get('quadrature_order'))
    peak=max(int(r['peak_memory_bytes']) for r in rows if r['peak_memory_bytes'])
    accounting=dict(task_seconds=spent,task_cap=150,project_seconds=total,project_cap=600,
        prior_project_seconds=before['cumulative_numerical_subprocess_seconds'],project_remaining_seconds=600-total,
        task_remaining_seconds=150-spent,command_cap_seconds=45,threads=2,workers=1,peak_working_set_bytes=peak,
        memory_target_bytes=2*1024**3,memory_target_is_hard_limit=False,repair_cycles=state['per_task_consumption'][TASK]['repair_cycles_consumed'],
        calculation_definition='Accounted numerical/test subprocess wall time including controls; stdlib editing/packaging excluded',
        ai_usage='unavailable',commands=rows)
    write(OUT/'resource_accounting.json',accounting)
    exposed=[e['model'] for e in m['events'] if e['event']=='FINAL_TEST_EXPOSURE_START']
    state['state_version']+=1;state['scientific_status']=status;state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['current_summary']='MITS_DC_T001 source-restricted DC benchmark completed; four-term empirical library formula frozen; all final blocks pass. Refinement shows discretization sensitivity. Source-answer comparison deferred; stop for review.'
    state['repository_version_or_hash']='sha256:'+sha(WORK/'source_manifest.json')
    state['per_task_consumption'][TASK].update(status=status,tests_passed=sum(r['tests_run'] for r in tests if r['status']=='PASSED'),
        numerical_checks_passed=sum(c['status']=='PASS' for c in m['checks']),quadrature_order=m.get('quadrature_order'),
        source_answer_comparison=False,final_test_goals_met=m.get('final_summary',{}).get('all_goals_met',False))
    state['branches']['MITS_DC']=dict(task_id=TASK,status=status,scientifically_accepted=False,
        formula=reg.get('formula'),selected_support=selected['support'] if selected else None,
        final_summary=m.get('final_summary'),final_test_exposed=exposed,source_answer_comparison=False,
        raw_matrix_labels=True,report=f'workflow/outbox/{TASK}/report.md',
        limitation='Fixed manual library and finite projector mesh; grid refinement changes frozen prediction errors')
    state['measured_evidence_by_task'][TASK]=dict(report=f'workflow/outbox/{TASK}/report.md',status=status,scientifically_accepted=False)
    state['decision_history'].append(dict(date='2026-10-17',actor='local_executor',task_id=TASK,
        decision='RETURN_SOURCE_RESTRICTED_DC_BENCHMARK_WITHOUT_SOURCE_COMPARISON',status=status,
        numerical_seconds=spent,cumulative_seconds=total,final_test_exposed=exposed))
    write(ROOT/'workflow/state.json',state)
    for rel in ('workflow/state.json','workflow/budget_ledger.csv'):
        copy(ROOT/rel,OUT/Path(rel).name);copy(WORK/'before'/rel,OUT/'before'/rel)
    source_map='''# Permitted source-equation mapping

Source identified by supplied handoff: Johannes Mitscherling, Physical Review B
102, 165151 (2020), DOI 10.1103/PhysRevB.102.165151. The external paper was not
opened. Only supplied SOURCE_BOUNDARY.md and TASK_MITS_DC_T001.md were used.

- Eq. (82), xx matrix trace: `qgeom.kubo.symmetric_dc_integrand` accumulates
  pi times the energy quadrature of -f-prime times tr[A vx A vx]. No H
  diagonalization or geometric/band decomposition occurs in this backend.
- Permitted resolvents: `qgeom.kubo.green_functions` directly inverts each
  full complex 2-by-2 matrix. Tests compare the inverse with NumPy inversion
  and check its residual. Both retarded and advanced signs are evaluated.
- A=-(GR-GA)/(2 pi i): `qgeom.kubo.spectral_matrix`.
- vx=partial_x H: `qgeom.mits_dc_model.matrices`; zero intracell displacement.
- Supplied Fermi derivative: evaluated separately in label and primitive paths.
- Eq. (58), permitted scalar Lorentzians: `qgeom.spectral.lorentzian` and
  `primitive_integrals`, with no matrix-label dependency.
- Projector metric: centered periodic differences in `qgeom.dc_features`,
  reusing the existing projector/difference infrastructure. Conventional
  g_ij=Re Tr[(partial_i P)(partial_j P)]/2. Analytical metric is diagnostic only.

No final band/geometric conductivity formula around Eqs. (63)-(71), known
coefficient, source-based subtraction, or post-freeze answer-key comparison
was inspected or implemented. The online advisor's review remains separate.
'''
    (OUT/'raw_kubo_source_mapping.md').write_text(source_map,encoding='utf-8')
    coeff_table='\n'.join(f"| {r['name']} | {r['coefficient']:.12g} |" for r in learned_rows)
    error_table='\n'.join(f"| {r['role']} | {r['block']} | {r['N']} | {100*r['relative_l2']:.6f}% | {r['absolute_rms']:.8g} |" for r in results)
    refinement_note='''The N96 diagnostic improves the projector metric but does not uniformly
improve prediction with the N64-fitted coefficients. For M4 at Gamma=.18,
mu=-1.5, the frozen error changes from 0.022534% to 0.051551%; at Gamma=.4,
mu=0 it changes from 0.123826% to 0.256737%. M1's two N96 errors are 0.005143%
and 0.504450%. This is evidence of mesh sensitivity/possible absorbed numerical
bias, not evidence that any selected term is an exact continuum coefficient.
No coefficient was changed and no N96 M5/M6 calculation was performed.'''
    report=f'''# MITS_DC_T001 return — version 1.0

Status: **{status}**. This is an empirical library recovery, not an exact formula
or proof. No local source-answer comparison was performed. Stop for review.

## Scientific summary

The supplied finite-Gamma, q=0 longitudinal DC benchmark was implemented in the
existing canonical repository. Raw labels use the unreorganized full 2x2 matrix
trace, while numerical eigensystems/projectors and scalar Lorentzian integrals
build the independent candidate library. No neural network, Hall response,
external-q expansion, q1 formula reuse, or automatic basis generation was run.

Frozen learned result:

```text
{reg.get('formula','NO ACCEPTABLE MODEL')}
```

| Retained candidate | Coefficient in physical internal units |
|---|---:|
{coeff_table}

The complete 18-column vector and scales are in SELECTION_FREEZE.json. In
particular, the Ipm_D1_gxx term is retained exactly as selected; it has not been
removed or repaired using knowledge of a source formula. All unselected
coefficients remain zero. This result is **empirically recovered from the
supplied candidate library**, with E0=1 and e=hbar=k_B=a=1.

Final summary: `{json.dumps(m.get('final_summary'))}`. All twelve N64 M5/M6
condition blocks pass the fixed 1% relative-L2 goal. M5 and M6 are now exposed
tests. Every six-block M4 validation error also passed before test exposure.

## Frozen design and source boundary

The attached handoff, preserved byte-for-byte, specified this task. Its claim
that an earlier return was accepted was not used to promote a prior checkpoint.
The user's instruction to implement the handoff authorizes only MITS_DC_T001.
No outside paper text was fetched. SOURCE_BOUNDARY.md contains all used source
equations. Final formulas around Eqs. 63-71 remain outside this local task.
See raw_kubo_source_mapping.md for equation-to-code provenance.

The six exact model parameters, roles and six conditions per model are returned
in configuration.json and the executed example manifests. T=.15, Gamma=.18/.4,
mu=-1.5/0/1.7. The target remains momentum resolved on [-pi,pi)^2; there is no
Brillouin-zone integration before fitting. Internal pseudospin components have
zero intracell displacement, making the prescribed partial-H current consistent.

Minimum direct gaps are M1=2.2, M2=2.7, M3=2.9, M4=2.5, M5=3.3 and M6=2.8.
To satisfy the pre-fit gap requirement without exposing reserved response
data, preflight checked only each H(0,0) spectrum. The rigorous lower bound
2(m-bx-by) is attained there because dx=dy=0 and dz is minimal. Thus all six
global minimum gaps were certified before fitting. This spectrum-only safety
inspection is explicitly separate from final response/feature evaluation.
M5/M6 full grids, features and Kubo labels were evaluated only after freeze.

## Quadrature and geometry diagnostics

Gauss-Legendre energy integration used [-4,4]. Before labels were generated
for fitting, the fixed 8-by-8 momentum subsets of M1 and M4 were evaluated at
orders 64,96,160,256 across all six conditions. Both code paths use the same
nodes but independently compute matrix labels and scalar Ipp/Imm/Ipm primitives.
For every non-negligible sampled value, the chosen order must change by less
than .1% to the next prescribed order. Orders 64 and 96 failed this rule;
their failed convergence rows are retained. **Order {m.get('quadrature_order')}
was selected**, with maximum pointwise relative change to 256 of
{max_quad:.9g} ({100*max_quad:.6f}%). All 144 quadrature comparison rows are saved.
The omitted Fermi-derivative mass outside the interval is
{m.get('fermi_derivative_omitted_mass')}; this is a tail-mass diagnostic, not
a claimed rigorous relative conductivity error bound.

N32/N64 geometry diagnostics cover M1 and M2. The predeclared interpretability
limit was 2% relative metric error at N64, scaled quadratically for other grids;
the refinement-ratio limit was .35. For M1, gxx relative error falls from
4.4368% (N32) to 1.1465% (N64); for M2 from 3.4052% to .8704%. All component
checks pass. Gauge tests apply independently random band phases. N96 covers
only M1/M4 and two conditions each after the formula is frozen. Complete
metric and response diagnostic tables are returned.

{refinement_note}

## Regression and every validation/test error

All 73,728 training rows are concatenated from M1-M3 only. Columns are RMS
scaled without centering; no intercept is fitted. The existing source-agnostic
least-squares and coordinate-descent LASSO routines were reused. Full-library
OLS, 11 fixed Ridge penalties and a 31-point descending LASSO path were run.
Every distinct nonempty LASSO support was OLS-refitted: {len(reg.get('refits',[]))}
supports. Selection required all six M4 errors below 1%, then minimum support
size, minimum RMS validation error, then larger first lambda. The four retained
terms were frozen and hashed before any final test conductivity/feature access.
Full OLS scaled rank is {reg.get('full_ols',{}).get('rank')}, condition number
{reg.get('full_ols',{}).get('condition_number')}; the selected support condition
number is {selected.get('condition_number') if selected else None}. Collinearity
in the full library and mesh sensitivity limit coefficient interpretation.

| Role | Condition block | N | Relative L2 error | Absolute RMS error |
|---|---|---:|---:|---:|
{error_table}

All OLS/Ridge/support-refit diagnostics and physical coefficient vectors are in
selection_table.json and selection_table.csv. LASSO supports, iteration counts
and KKT residuals are preserved. No final source coefficients enter any fit,
test, normalization, selection, subtraction, or repair.

## Verification and actual execution

Four stages each passed six unittest methods: 24 successful test executions
and {len(m['checks'])} recorded numerical/dependency checks, with
{len(m['required_failures'])} required numerical failures. A pre-execution ast
syntax inspection caught a malformed multi-line with statement and it was
fixed before any numerical command. Its log is retained. The inherited Ridge
description was also corrected from the old 12-column text to 18 columns
before outcomes; the original config and updated hash are both preserved.
No numerical repair or scientific rerun occurred. Lower quadrature-order
convergence failures are evidence of quadrature selection, not erased failures.

Maximum label imaginary residual: {m['label_maximum_imaginary']:.12g}.
Minimum label: {m['label_minimum']:.12g}. Green inverses, A Hermiticity and
positivity, H/current Hermiticity, the current derivative, minimum gaps, phase
invariance, quadrature, finite-difference geometry, dependency direction,
training-only scaling, freeze chronology, saved prediction reproduction and
historical artifact/ledger preservation all passed. The raw backend also ran
with NumPy H-diagonalization routines patched to fail, confirming no such
routine is needed in production labels.

Actually executed from the repository in PowerShell:

```powershell
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/prepare_mits_dc.py
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task MITS_DC_T001 --phase controls
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task MITS_DC_T001 --phase preflight
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task MITS_DC_T001 --phase data
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task MITS_DC_T001 --phase fit
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task MITS_DC_T001 --phase final
```

These are recorded successful reproduction commands, not permission to replay
exposed experiments. The runner rejects duplicate successful stages and the
example wrapper reuses them. The exact execution sources and per-command
environments/logs are returned. No push, merge, dependency installation, or
other project task was performed.

## Provenance, resources and return contents

Inspected base Git commit: `{plan['base_commit']}`; the checkout was already
dirty. Before-state hashes and status are preserved, with a task-specific
diff for existing files and complete new sources. Archive SHA-256 supplied by
the user: `{plan['archive_sha256']}`. Candidate manifest SHA-256:
`{plan['library_sha256']}`. Configuration SHA-256: `{plan['config_sha256']}`.
Selection freeze SHA-256: `{m.get('selection_freeze_sha256')}`.
Versions: `{json.dumps(m['versions'])}`.

Task subprocess time **{spent:.9f}/150 seconds**; cumulative project time
**{total:.9f}/600 seconds**, leaving **{600-total:.9f} seconds**. Every individual
research command remained below 45 seconds. Two numerical threads, one worker,
CPU only; measured peak working set {peak} bytes (2 GiB target, not an enforced
memory ceiling). AI interaction usage is unavailable. The original ledger byte
prefix and every protected prior source/config/outbox hash are unchanged.

All N64 training/validation/final X/y blocks and saved final predictions are
included in datasets/. Full N32/N64 band caches and N96 arrays remain locally,
with exact paths/hashes/array shapes/dtypes in cache_manifest.json. This makes
the return compact without discarding the refinement evidence. No new plot
was required or generated. The source boundary and supplied review note are
included verbatim. Review status is not scientific acceptance.

## One proposed next task

The online advisor should compare the frozen support and coefficients with the
source's final formula, tracking its metric normalization and the observed
N64-to-N96 sensitivity, before proposing another bounded calculation. This
comparison has not been done locally. No Hall benchmark or neural extension
has been started.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    current=['AGENTS.md','README.md','docs/MITSCHERLING_DC.md','examples/mitscherling_dc_metric/README.md',
        'scripts/run_task.py','scripts/prepare_mits_dc.py','scripts/package_mits_dc.py']
    current+=['src/qgeom/'+n+'.py' for n in ('kubo','spectral','basis','observables','quadrature','dc_features','mits_dc_model','mits_dc_run','discovery')]
    current+=['tests/test_mits_dc.py','examples/mitscherling_dc_metric/run.py',f'configs/{TASK}.json']
    current+=['examples/mitscherling_dc_metric/hamiltonian_condition_split.json',
        'examples/mitscherling_dc_metric/candidate_library.json',f'workflow/inbox/{TASK}.md',
        'workflow/state.json','workflow/budget_ledger.csv']
    for rel in current:copy(ROOT/rel,OUT/'current_changes'/rel)
    write(OUT/'changed_file_manifest.json',{p:dict(sha256=sha(ROOT/p),kind='modified' if p in read(WORK/'baseline_hashes.json') else 'added') for p in current})
    diffs=[]
    for rel in ('AGENTS.md','README.md','scripts/run_task.py'):
        diffs+=list(difflib.unified_diff((WORK/'before'/rel).read_text().splitlines(True),
            (ROOT/rel).read_text().splitlines(True),fromfile='before/'+rel,tofile='after/'+rel))
    (OUT/'existing_files.diff').write_text(''.join(diffs),encoding='utf-8')
    (OUT/'git_status_after.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}
    write(OUT/'MANIFEST.sha256.json',manifest)
    archive=OUT.with_name(TASK+'_return.zip');assert not archive.exists()
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert set(z.namelist())==set(manifest)|{'MANIFEST.sha256.json'}
        for name,h in manifest.items():assert hashlib.sha256(z.read(name)).hexdigest()==h,name
    assert archive.stat().st_size<=15*1024**2
    validation=dict(archive=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,
        manifest_files=len(manifest),zip_crc_passed=True,all_hashes_verified=True,
        prior_evidence_preserved=True,ledger_prefix_preserved=True,status=status,
        tests=tests,task_seconds=spent,project_seconds=total)
    write(archive.with_suffix('.validation.json'),validation)
    print(json.dumps(validation,indent=2))

if __name__=='__main__':main()
