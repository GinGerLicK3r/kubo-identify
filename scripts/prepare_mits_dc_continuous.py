"""Prepare T003R3 authorization/provenance; no scientific libraries imported."""
import csv
import importlib.metadata as md
import json
import hashlib
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import zipfile

ROOT=Path(__file__).resolve().parents[1]; TASK='MITS_DC_T003R3'; WORK=ROOT/'workflow/work'/TASK
ARCHIVE=Path('D:/downloads D/mits_dc_t003r3_handoff.zip')
def read(p): return json.loads(p.read_text(encoding='utf-8'))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True); p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def main():
    state=read(ROOT/'workflow/state.json'); assert TASK not in state['authorized_task_ids'] and not WORK.exists(),'Reuse existing attempt'
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f: ledger=list(csv.DictReader(f))
    starts=[r['command_id'] for r in ledger if r['status']=='STARTED']; ends=[r for r in ledger if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    assert not state['unreconciled_runs'] and not any(r['task_id']==TASK for r in ledger)
    prior=state['cumulative_numerical_subprocess_seconds']; assert abs(sum(float(r['elapsed_seconds']) for r in ends)-prior)<1e-8
    assert state['project_numerical_ceiling_seconds']==600 and 600-prior>=75
    assert not (ROOT/'workflow/work/runner.lock').exists()
    parent=ROOT/'workflow/outbox/MITS_DC_T003R2'; manifest=read(parent/'MANIFEST.sha256.json')
    for name,digest in manifest.items(): assert sha(parent/name)==digest,name
    parent_zip=ROOT/'workflow/outbox/MITS_DC_T003R2_return.zip'
    assert sha(parent_zip)=='cc875e91abfe0880840f5428268298c49bbc1f405d048a820ec67482993127f9'
    for name,digest in read(parent/'source_manifest.json').items():
        if name!='scripts/run_task.py': assert sha(ROOT/name)==digest,name
    branch=state['branches']['MITS_DC']; assert branch['final_response_feature_exposure'] and branch['spectral_final_exposure']
    assert all(n not in branch['previously_exposed_models'] for n in ('M9','M10'))
    with zipfile.ZipFile(ARCHIVE) as archive: files={Path(n).name:archive.read(n) for n in archive.namelist() if not n.endswith('/')}
    supplied=json.loads(files['MANIFEST_SHA256.json'])
    for name,digest in supplied.items(): assert hashlib.sha256(files[name]).hexdigest()==digest,name
    cfg=json.loads(files['MITS_DC_T003R3_config.json']); freeze=read(parent/'DEPENDENCY_SELECTION_FREEZE.json')
    dependencies={n:c['dependency'] for n,c in freeze['model']['components'].items()}
    assert cfg['dependencies']==dependencies
    old=read(parent/'configuration.json')
    cfg.update(spectral_names=old['spectral_names'],coefficient_names=old['coefficient_names'],structures=old['structures'],
        jet_templates=old['jet_templates'],jet_subsets=old['jet_subsets'],tomography=old['tomography'],
        tomography_near_zero_norm=old['tomography_near_zero_norm'],solver=old['solver'],grid_N=64,
        sampler_details=dict(line_fixed_coordinates=dict(C_plus=dict(xi_minus=-2.6),C_minus=dict(xi_plus=2.2)),
            quarter_points='interval i uses fraction 1/4 for even i, 3/4 for odd i',
            sobol_draw_power=12,sobol_allocation='Scrambled scipy Sobol(seed=20261017); first 512 gap-valid rows in stream order: 320 train,96 validation,96 spectral_final',
            boundary_margin=1e-6,boundary_rule='6 per edge, uniform in warped coordinate: left includes both valid-segment endpoints; top includes both; right uses first 6 of 7 nodes; bottom uses interior 6 of 8 nodes; corners unique'),
        phases=['preflight','tomography','fit','spectral_test','test_m9','test_m10'],
        nearest_support='Euclidean nearest distance in warped coordinates normalized by fixed-domain widths; diagnostic only, no new threshold',
        quantile_method='numpy quantile method=linear',
        eligibility='finite metrics and predictions; retained augmented-design condition<=1e5; LOG_POSITIVE training values finite/strictly positive and predictions strictly positive',
        selection_order=['passing relative_L2<0.005 and pointwise_q95<0.02','minimum q95','minimum relative_L2','larger lambda','IDENTITY for exact tie'],
        target_scaling='IDENTITY: existing training RMS; LOG_POSITIVE: log(C)-mean(log(C)), existing transformed-target RMS; undo scaling before exp',
        coverage_constraints=[dict(weights=dict(xi_plus=1.,xi_minus=-1.),lower_exclusive=1.)],
        final_check_timing='All ten fixed frozen blocks retained; aggregate final check after M10; no refits or selection after exposure',
        optional_M7_M8_diagnostics=False,
        sample_outputs=dict(univariate_nodes=201,surface_shape=[81,81],spacing='uniform warped',physical_surface_only=True))
    WORK.mkdir(parents=True)
    paths=subprocess.check_output(['git','ls-files','--cached','--others','--exclude-standard','-z'],cwd=ROOT).decode().split('\0')
    baseline={p:sha(ROOT/p) for p in paths if p and (ROOT/p).is_file()}; write(WORK/'baseline_hashes.json',baseline)
    mutable=['AGENTS.md','README.md','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv']
    for name in mutable:
        dst=WORK/'before'/name; dst.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(ROOT/name,dst)
    (WORK/'git_status_before.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    incoming=ROOT/'workflow/inbox/mits_dc_t003r3_handoff'; incoming.mkdir(exist_ok=False)
    for name,data in files.items(): (incoming/name).write_bytes(data)
    ticket=ROOT/f'workflow/inbox/{TASK}.md'; ticket.write_bytes(files['TASK_MITS_DC_T003R3_CONTINUOUS_DOMAIN.md'])
    write(ROOT/f'configs/{TASK}.json',cfg)
    runner=ROOT/'scripts/run_task.py'; code=runner.read_text(encoding='utf-8'); assert f"'{TASK}':" not in code
    entry=f"    '{TASK}': dict(task_seconds=75, command_seconds=30, project_seconds=600,\n                     repair_cycles=2, ticket_hash='{sha(ticket)}',\n                     test_pattern='test_mits_dc_continuous.py', plot_script=None, stages={cfg['phases']!r}),\n"
    runner.write_text(code.replace('TASKS = {\n','TASKS = {\n'+entry,1),encoding='utf-8')
    reused_names=['DEPENDENCY_SELECTION_FREEZE.json','events.jsonl','scientific_state.json','source_manifest.json',
        'reused_evidence/tomography_train_validation.npz','tomography_spectral_final.npz','reused_evidence/tomography_checks.csv','resource_accounting.json']
    plan=dict(task_id=TASK,config=cfg,config_sha256=sha(ROOT/f'configs/{TASK}.json'),ticket_sha256=sha(ticket),
        archive_sha256=sha(ARCHIVE),parent_archive_sha256=sha(parent_zip),prior_budget=prior,
        versions=dict(python=sys.version,platform=platform.platform(),**{n:md.version(n) for n in ('numpy','scipy','matplotlib')}),
        reused_files={n:dict(path=(parent/n).relative_to(ROOT).as_posix(),sha256=sha(parent/n)) for n in reused_names},
        protected_sha256={p:h for p,h in baseline.items() if p not in mutable and p.startswith(('src/qgeom/','tests/','configs/','workflow/outbox/'))},
        base_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),existing_attempt=False,
        authorization='User implement his authorizes the forwarded T003R3 only; no checkpoint promotion.',
        instruction_precedence='This explicit DC/spectral ticket supersedes historical no-next-task and absorption/FD requirements for T003R3 only.',
        source_boundary='External source-aware review preserved as guidance, not training targets; no source-blind claim.')
    write(WORK/'prepared_plan.json',plan)
    state['state_version']+=1; state['active_task_id']=TASK; state['authorized_task_ids'].append(TASK); state['scientific_status']='AUTHORIZED_NOT_EXECUTED'
    state['per_task_consumption'][TASK]=dict(numerical_subprocess_seconds=0,scientific_attempts=0,repair_cycles_consumed=0,
        task_limit_seconds=75,command_limit_seconds=30,repair_cycle_limit=2,remaining_seconds=75,status='AUTHORIZED_NOT_EXECUTED')
    state['decision_history'].append(dict(date='2026-10-17',actor='Wen',task_id=TASK,decision='AUTHORIZE_FORWARDED_T003R3_ONLY',
        ticket_sha256=sha(ticket),archive_sha256=plan['archive_sha256']))
    write(ROOT/'workflow/state.json',state)
    print(json.dumps(dict(task_id=TASK,prior_seconds=prior,task_limit=75,verified_parent_files=len(manifest),dependencies=dependencies),indent=2))

if __name__=='__main__': main()
