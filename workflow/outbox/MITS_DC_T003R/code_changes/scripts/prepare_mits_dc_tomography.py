"""Freeze the forwarded T003R experiment using only standard-library metadata."""
import csv
import hashlib
import importlib.metadata as md
import json
from pathlib import Path
import platform
import shutil
import struct
import subprocess
import sys
import zipfile
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]
TASK = 'MITS_DC_T003R'
WORK = ROOT / 'workflow/work' / TASK
ARCHIVE = Path('D:/downloads D/mits_dc_t003r_handoff.zip')
MUTABLE = ['AGENTS.md', 'README.md', 'scripts/run_task.py',
           'workflow/state.json', 'workflow/budget_ledger.csv']

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n', encoding='utf-8')

def point_hash(plus, minus):
    value = 2166136261
    for byte in struct.pack('<ii', plus, minus):
        value = ((value ^ byte) * 16777619) & 0xffffffff
    return value

def main():
    state = json.loads((ROOT / 'workflow/state.json').read_text())
    assert TASK not in state['authorized_task_ids'] and not WORK.exists(), 'Reuse existing attempt'
    with (ROOT / 'workflow/budget_ledger.csv').open(newline='') as stream:
        ledger = list(csv.DictReader(stream))
    starts = [r['command_id'] for r in ledger if r['status'] == 'STARTED']
    ends = [r for r in ledger if r['status'] != 'STARTED']
    assert sorted(starts) == sorted(r['command_id'] for r in ends)
    assert len(starts) == len(set(starts)) and not state['unreconciled_runs']
    assert not any(r['task_id'] == TASK for r in ledger)
    prior = state['cumulative_numerical_subprocess_seconds']
    assert abs(sum(float(r['elapsed_seconds']) for r in ends) - prior) < 1e-8
    assert state['project_numerical_ceiling_seconds'] == 600 and 600-prior >= 95
    assert not (ROOT / 'workflow/work/runner.lock').exists()
    parent = ROOT / 'workflow/outbox/MITS_DC_T003'
    manifest = json.loads((parent / 'MANIFEST.sha256.json').read_text())
    for name, digest in manifest.items():
        assert sha(parent / name) == digest, name
    assert sha(ROOT / 'workflow/outbox/MITS_DC_T003_return.zip') == 'b9716d961e1bf91d7570c20fcabf5be069009e11b70d92679fb914a2c588f49e'
    oldcfg = json.loads((parent / 'configuration.json').read_text())
    oldsources = json.loads((parent / 'source_manifest.json').read_text())
    for rel in ('src/qgeom/kubo.py', 'src/qgeom/geometry.py', 'src/qgeom/dc_features.py',
                'src/qgeom/mits_dc_model.py', 'src/qgeom/spline_basis.py', 'src/qgeom/quadrature.py'):
        assert sha(ROOT / rel) == oldsources[rel], rel
    oldbranch = state['branches']['MITS_DC']
    assert oldbranch['reserved_final_models'] == ['M7', 'M8']
    assert not oldbranch['final_response_feature_exposure']
    assert not (ROOT / 'workflow/work/MITS_DC_T003/SMOOTH_SELECTION_FREEZE.json').exists()
    provenance = json.loads((parent / 'cache_provenance.json').read_text())
    caches = []
    for key, rec in provenance['blocks'].items():
        if rec['model'] != 'M4':
            continue
        path = parent / 'datasets' / Path(rec['path']).name
        assert sha(path) == rec['sha256']
        caches.append(dict(block=key, mu=rec['mu'], path=path.relative_to(ROOT).as_posix(),
                           sha256=sha(path), qa=rec['qa'], role='exposed_diagnostic'))
    assert len(caches) == 5
    geom = parent / 'datasets/M4_geometry.npz'
    assert sha(geom) == provenance['geometry_files']['M4_geometry.npz']['sha256']
    with zipfile.ZipFile(ARCHIVE) as archive:
        files = {Path(n).name: archive.read(n) for n in archive.namelist() if not n.endswith('/')}
    supplied = json.loads(files['MANIFEST_SHA256.json'])
    for name, digest in supplied.items():
        assert hashlib.sha256(files[name]).hexdigest() == digest, name
    cfg = json.loads(files['MITS_DC_T003R_config.json'])
    cfg.update(status='AUTHORIZED_FIXED_BEFORE_COEFFICIENTS', grid_N=64,
        models=[p for p in oldcfg['models'] if p['id'] in ('M4', 'M7', 'M8')],
        structures=['vpx2', 'vmx2', 'gxx'], metric_backend='spectral_projector',
        phases=['preflight', 'tomography', 'fit', 'spectral_test', 'diagnostics', 'test_m7', 'test_m8'],
        split_hash='FNV-1a 32-bit on struct.pack(<ii, xi_plus*100, xi_minus*100); exact integer hundredths',
        jet_templates=[[1,0,0,0], [0,1,0,0], [0,0,1,0], [1,-1,.6,.8],
                       [1.1,.2,.1,.1], [-.3,.9,.2,-.1], [.2,-.1,.6,.8], [-.8,1.2,.7,-.4]],
        jet_template_columns=['a','b','real_z_over_gap','imag_z_over_gap'],
        jet_design='z scaled by local gap solely to condition measurement jets; metric computed by generic projector backend',
        jet_subsets=[[0,1,2,3], [4,5,6,7]], tomography_near_zero_norm=1e-12,
        solver=dict(method='augmented-design SVD least squares; lambda=0 minimum Euclidean norm',
            svd_cutoff='machine epsilon times max(design shape)',
            objective='||B theta - C/train_RMS||^2/(2 M) + lambda_s ||D theta||^2/2; restore physical scale',
            kkt='||B.T(B theta-y)/M + lambda_s R theta|| / max(||B.T y/M||,1e-30)',
            tolerance=1e-10, extra_ridge=0, centering=False),
        epsilon_C='1e-8 * max(training RMS,1e-30)',
        selection='minimum validation relative L2 independently per coefficient; larger lambda for exact ties only',
        acceptance=dict(validation_relative=.01,validation_near_zero_absolute_rms=1e-6,spectral_final_relative=.02),
        surface_samples=dict(shape=[81,81],domain=[[-1.2,7.2],[-7.7,.8]],
            timing='sample selected candidate before validation gate, including on failure; no additional labels',
            interpretation='unaccepted until coefficient freeze; retain physical mask gap>1'),
        numerical_tolerances=dict(label_imaginary=1e-10,label_negative=1e-11,metric=1e-10),
        stage_policy='Train/validation tomography first; spectral final only after validation selection lock; M7/M8 only after all coefficient gates')
    points = []
    nodes = [round(x*100) for x in cfg['spectral_nodes']]
    for plus in nodes:
        for minus in nodes:
            if not (-120 <= plus <= 720 and -770 <= minus <= 80 and plus-minus > 100):
                continue
            h = point_hash(plus, minus)
            residue = h % 10
            split = 'train' if residue < 7 else 'validation' if residue < 9 else 'spectral_final'
            points.append(dict(point_id=len(points), xi_plus=plus/100, xi_minus=minus/100,
                               integer_hash=h, residue=residue, split=split))
    counts = {s:sum(p['split']==s for p in points) for s in ('train','validation','spectral_final')}
    assert all(counts.values())
    WORK.mkdir(parents=True)
    paths = subprocess.check_output(['git','ls-files','--cached','--others','--exclude-standard','-z'], cwd=ROOT).decode().split('\0')
    baseline = {p:sha(ROOT/p) for p in paths if p and (ROOT/p).is_file()}
    write(WORK/'baseline_hashes.json', baseline)
    for rel in MUTABLE:
        dst=WORK/'before'/rel; dst.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(ROOT/rel,dst)
    (WORK/'git_status_before.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    incoming=ROOT/'workflow/inbox/mits_dc_t003r_handoff'; incoming.mkdir(exist_ok=False)
    for name,data in files.items(): (incoming/name).write_bytes(data)
    ticket=ROOT/f'workflow/inbox/{TASK}.md'; ticket.write_bytes(files['TASK_MITS_DC_T003R_COEFF_TOMOGRAPHY.md'])
    write(ROOT/f'configs/{TASK}.json',cfg)
    split=dict(task_id=TASK,utc=datetime.now(timezone.utc).isoformat(),hash_algorithm=cfg['split_hash'],
               counts=counts,points=points,coefficient_values_computed=False)
    write(WORK/'SPECTRAL_SPLIT_FREEZE.json',split)
    runner=ROOT/'scripts/run_task.py'; code=runner.read_text()
    assert f"'{TASK}':" not in code
    entry=f"    '{TASK}': dict(task_seconds=95, command_seconds=30, project_seconds=600,\n                     repair_cycles=2, ticket_hash='{sha(ticket)}',\n                     test_pattern='test_mits_dc_tomography.py', plot_script=None, stages={cfg['phases']!r}),\n"
    runner.write_text(code.replace('TASKS = {\n','TASKS = {\n'+entry,1),encoding='utf-8')
    protected={p:h for p,h in baseline.items() if p not in MUTABLE and p.startswith(('src/qgeom/','tests/','configs/','workflow/outbox/'))}
    plan=dict(task_id=TASK,config=cfg,config_sha256=sha(ROOT/f'configs/{TASK}.json'),ticket_sha256=sha(ticket),
        archive_sha256=sha(ARCHIVE),prior_budget=prior,protected_sha256=protected,
        split_sha256=sha(WORK/'SPECTRAL_SPLIT_FREEZE.json'),reused_M4_blocks=caches,
        reused_M4_geometry=dict(path=geom.relative_to(ROOT).as_posix(),sha256=sha(geom)),
        parent_return_sha256=sha(ROOT/'workflow/outbox/MITS_DC_T003_return.zip'),
        versions=dict(python=sys.version,platform=platform.platform(),**{n:md.version(n) for n in ('numpy','scipy','matplotlib')}),
        base_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        existing_attempt=False,equivalent_tomography_cache=False,
        authorization='User implement this authorizes forwarded MITS_DC_T003R only; no checkpoint promotion.',
        source_boundary='No published final formula or prior fitted constants used; historical exposure prevents a source-blind claim.')
    write(WORK/'prepared_plan.json',plan)
    state['state_version']+=1; state['active_task_id']=TASK; state['authorized_task_ids'].append(TASK)
    state['scientific_status']='AUTHORIZED_NOT_EXECUTED'
    state['per_task_consumption'][TASK]=dict(numerical_subprocess_seconds=0,scientific_attempts=0,
        repair_cycles_consumed=0,task_limit_seconds=95,command_limit_seconds=30,repair_cycle_limit=2,
        remaining_seconds=95,status='AUTHORIZED_NOT_EXECUTED')
    state['decision_history'].append(dict(date='2026-10-17',actor='Wen',task_id=TASK,
        decision='AUTHORIZE_FORWARDED_T003R_ONLY',archive_sha256=plan['archive_sha256'],ticket_sha256=sha(ticket)))
    write(ROOT/'workflow/state.json',state)
    print(json.dumps(dict(task_id=TASK,prior_seconds=prior,task_limit=95,point_counts=counts,
                         verified_parent_files=len(manifest),verified_M4_blocks=len(caches)),indent=2))

if __name__=='__main__':
    main()
