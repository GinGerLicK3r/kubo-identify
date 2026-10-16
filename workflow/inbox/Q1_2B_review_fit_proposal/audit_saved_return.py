"""Audit saved Q1_2B_T001 evidence. No solver, optimization, or user-code imports.
Usage: python audit_saved_return.py RETURN_DIRECTORY OUTPUT_DIRECTORY
Optional old archives under /mnt/data are used for provenance comparisons only.
"""
import csv, hashlib, json, sys
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from zipfile import ZipFile
import numpy as np

root = Path(sys.argv[1])
out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
def read(p): return json.loads(Path(p).read_text(encoding='utf-8'))
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def arrsha(a): return hashlib.sha256(a.tobytes(order='C')).hexdigest()
def residual(a,b):
    a,b=np.asarray(a),np.asarray(b); d=a-b
    norm=float(np.linalg.norm(b.ravel())); scale=max(1.,float(np.max(np.abs(a))),float(np.max(np.abs(b))))
    return dict(relative_l2=float(np.linalg.norm(d.ravel())/norm) if norm else None,
                reference_l2=norm, absolute_rms=float(np.sqrt(np.mean(np.abs(d)**2))),
                max_absolute=float(np.max(np.abs(d))), scaled_max=float(np.max(np.abs(d)))/scale)
def close(a,b,atol=1e-12):
    if a is None or b is None: assert a is b; return
    assert abs(a-b)<=atol*max(1,abs(a),abs(b)),(a,b)
def savecsv(name,rows):
    with (out/name).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
manifest=read(root/'MANIFEST.json'); metrics=read(root/'metrics.json'); prov=read(root/'provenance.json')
for rel,info in manifest['files'].items():
    p=root/rel; assert p.stat().st_size==info['bytes'];assert sha(p)==info['sha256'],rel
allfiles={p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file()}
assert allfiles==set(manifest['files'])|{'MANIFEST.json'}
for rel,s in prov['code_sha256'].items(): assert sha(root/'executed_source'/rel)==s,rel
assert sha(root/'evaluation_plan.json')==prov['plan_sha256']==metrics['plan_sha256']
assert (root/'evaluation_plan.sha256').read_text().strip()==prov['plan_sha256']
assert sha(root/'incoming_context/Q1_2B_T001.md')==prov['ticket_sha256']
assert sha(root/'incoming_context/source/Non_uniform_Hall_conductivity_and_hydrodynamics.pdf')==prov['manuscript_sha256']
plan=read(root/'evaluation_plan.json')
for rel,s in plan['input_sha256'].items():
    if rel.startswith('workflow/inbox/Q1_2B_restart/'):
        p=root/'incoming_context'/rel.split('workflow/inbox/Q1_2B_restart/',1)[1]
    elif rel=='workflow/inbox/Q1_2B_T001.md':p=root/'incoming_context/Q1_2B_T001.md'
    elif rel=='workflow/work/Q1_2B_T001/old_file_manifest.json':p=root/'old_file_manifest.json'
    else:p=root/'executed_source'/rel
    assert sha(p)==s,rel
original_context_checked=0
restart=Path('/mnt/data/Q1_2B_restart.zip')
if restart.exists():
    with ZipFile(restart) as z:
        for p in (root/'incoming_context').rglob('*'):
            if p.is_file():
                name='Q1_2B_restart/'+p.relative_to(root/'incoming_context').as_posix()
                assert z.read(name)==p.read_bytes(),name; original_context_checked+=1
previous_source_checked=[]
previous=Path('/mnt/data/CP4_T001_return.zip')
immut=read(root/'immutability_checks.json')
if previous.exists():
    with ZipFile(previous) as z:
        for rel,s in immut['accepted_scientific_files'].items():
            name='CP4_T001/executed_source/'+rel
            if name in z.namelist():
                assert hashlib.sha256(z.read(name)).hexdigest()==s,rel
                assert read(root/'old_file_manifest.json')[rel]['sha256']==s
                previous_source_checked.append(rel)
        assert z.read('CP4_T001/budget_ledger.csv')==(root/'before/workflow/budget_ledger.csv').read_bytes()
assert (root/'budget_ledger_after.csv').read_bytes().startswith((root/'before/workflow/budget_ledger.csv').read_bytes())
ledger=list(csv.DictReader((root/'budget_ledger_after.csv').open(newline='',encoding='utf-8')))
bycmd=defaultdict(list)
for r in ledger:bycmd[r['command_id']].append(r)
for key,rr in bycmd.items():
    assert len(rr)==2 and rr[0]['status']=='STARTED' and rr[1]['status']!='STARTED',key
terminal=[rr[1] for rr in bycmd.values()]
project_seconds=sum(Decimal(r['elapsed_seconds']) for r in terminal)
task_seconds=sum(Decimal(r['elapsed_seconds']) for r in terminal if r['task_id']=='Q1_2B_T001')
resources=read(root/'resource_accounting.json')
close(float(project_seconds),resources['project_numerical_seconds']);close(float(task_seconds),resources['task_numerical_seconds'])
state=read(root/'state_after.json');close(float(project_seconds),state['cumulative_numerical_subprocess_seconds'])
checks=metrics['checks'];assert len(checks)==2207
for c in checks:
    assert c['status']=='PASS' and np.isfinite(c['value']) and c['value']<=c['limit'],c['name']
    if c['name'] in ['insulating_filling','finite_q_finest','control_feature_nonzero'] or c['name'].endswith('_grid_finest'):
        assert c['value']<c['limit'],c['name']
csvchecks=list(csv.DictReader((root/'checks.csv').open(newline='',encoding='utf-8')))
assert len(csvchecks)==len(checks)
for c,d in zip(checks,csvchecks):
    assert c['name']==d['name'] and c['category']==d['category'] and c['status']==d['status']
    close(c['value'],float(d['value']));close(c['limit'],float(d['limit']))
assert metrics['complete'] and metrics['source_match'] and not metrics['required_failures'] and not metrics['incomplete_coverage']
blocks=metrics['blocks'];assert [(r['N'],r['case_id']) for r in blocks]==[(n,c) for n in [32,64,128] for c in ['C0','CX','CY']]
qr=metrics['q_records'];assert [(r['N'],r['case_id'],r['q']) for r in qr]==[(n,c,q) for n in [32,64,128] for c in ['C0','CX','CY'] for q in [0,.02,-.02,.01,-.01,.005,-.005]]
assert metrics['solver_calls']==63 and metrics['fits']==0 and metrics['neural_runs']==0 and metrics['reused_blocks']==0
solver=read(root/'solver_audit.json');assert solver['eigh_calls']==63 and solver['test_assertions_new_solves']==0
assert solver['shapes']==[[n,n,2,2] for n in [32,64,128] for c in ['C0','CX','CY'] for q in range(7)]
rows=[];qrows=[];reconstruction=[];data={};field_count=0
for block in blocks:
    case,n=block['case_id'],block['N'];p=root/block['arrays']['packet_path'];assert sha(p)==block['arrays']['sha256']
    with np.load(p,allow_pickle=False) as z: a={k:z[k] for k in z.files}
    data[n,case]=a
    assert int(a['N'])==n and str(a['case_id'])==case
    for k,info in block['arrays']['fields'].items():
        assert list(a[k].shape)==info['shape'] and str(a[k].dtype)==info['dtype'] and arrsha(a[k])==info['sha256'];field_count+=1
        if a[k].dtype.kind in 'fic':assert np.isfinite(a[k]).all(),k
    grid=-np.pi+2*np.pi*np.arange(n)/n
    np.testing.assert_allclose(a['kx'],np.broadcast_to(grid[:,None],(n,n)),atol=1e-14,rtol=0)
    np.testing.assert_allclose(a['ky'],np.broadcast_to(grid[None,:],(n,n)),atol=1e-14,rtol=0)
    assert a['Phi_FD'].shape==(n,n,3) and a['Y_K'].shape==(n,n) and a['Y_delta'].shape==(n,n,3)
    dp=(np.roll(a['gxy_FD'],-1,axis=0)-np.roll(a['gxy_FD'],1,axis=0))/(4*np.pi/n)
    reconstructed=np.stack([a['Sx']/a['gap']*a['gxy_FD'],a['Sy']/a['gap']*a['gxx_FD'],dp],axis=-1)
    r=reconstruction.append(dict(case=case,N=n,kind='feature_construction',**residual(reconstructed,a['Phi_FD'])))
    src=a['Phi_FD'][...,0]-a['Phi_FD'][...,1]-a['Phi_FD'][...,2]
    diag=a['Phi_diag'][...,0]-a['Phi_diag'][...,1]-a['Phi_diag'][...,2]
    np.testing.assert_array_equal(src,a['Y_src_FD']);np.testing.assert_array_equal(diag,a['Y_src_diag'])
    rsource=residual(a['Y_K'],diag)
    close(rsource['relative_l2'],block['source_error']['relative_l2'])
    for name,aa,bb in [('gxx',a['gxx_FD'],a['gxx_diag']),('gxy',a['gxy_FD'],a['gxy_diag']),
       ('dgxy',a['Phi_FD'][...,2],a['Phi_diag'][...,2]),('Omega',a['Omega_FD'],a['Omega_diag']),('Y_src_FD',src,a['Y_K'])]:
        rr=residual(aa,bb); recorded=block['geometry_errors'][name]
        for ours,theirs in [('relative_l2','relative_l2'),('reference_l2','reference_l2'),('absolute_rms','rms'),('max_absolute','max_abs')]:close(rr[ours],recorded[theirs])
        rows.append(dict(case=case,N=n,quantity=name,**rr))
    for j,delta in enumerate(a['positive_q_steps']):
        rr=residual(a['Y_delta'][...,j],a['Y_K']);close(rr['relative_l2'],block['q_errors'][j]['relative_l2'])
        qrows.append(dict(case=case,N=n,delta_q=float(delta),**rr))
    for kind,left,right in [('source_diagnostic',a['Y_K'],diag),('curvature_sign',a['KA0'],-a['Omega_diag']),('Y_K_imaginary',a['Y_K'].imag,0)]:
        reconstruction.append(dict(case=case,N=n,kind=kind,**residual(left,right)))
    expected_sx=(.5*np.cos(a['kx']) if case=='CX' else np.zeros((n,n)))
    expected_sy=(.5*np.cos(a['ky']) if case=='CY' else np.zeros((n,n)))
    np.testing.assert_allclose(a['Sx'],expected_sx,atol=1e-12,rtol=0);np.testing.assert_allclose(a['Sy'],expected_sy,atol=1e-12,rtol=0)
for n in [32,64,128]:
    c0=data[n,'C0']
    for case in ['CX','CY']:
        a=data[n,case]
        target=a['Phi_diag'][...,0] if case=='CX' else -a['Phi_diag'][...,1]
        reconstruction.append(dict(case=case,N=n,kind='isolated_scalar_control',**residual(a['Y_K']-c0['Y_K'],target)))
        for k in ['gap','gxx_FD','gxy_FD','Omega_FD']:
            reconstruction.append(dict(case=case,N=n,kind='scalar_invariance_'+k,**residual(a[k],c0[k])))
convergence=[]
for g in metrics['grid_convergence']:
    e=[next(r['relative_l2'] for r in rows if r['case']==g['case_id'] and r['N']==n and r['quantity']==g['quantity']) for n in [32,64,128]]
    assert e[0]>e[1]>e[2] and e[2]<.02
    pp=[float(np.log2(e[j]/e[j+1])) for j in [0,1]]
    for actual,rec in zip(pp,g['orders']):close(actual,rec)
    convergence.append(dict(case=g['case_id'],quantity=g['quantity'],N32_error=e[0],N64_error=e[1],N128_error=e[2],order_32_64=pp[0],order_64_128=pp[1]))
for n,c in data:
    er=[r['relative_l2'] for r in qrows if r['case']==c and r['N']==n]
    assert er[0]>er[1]>er[2] and er[2]<5e-4
witness_rows=[]
for w in read(root/'witnesses.json'):
    v={k:np.array(d['real'])+1j*np.array(d['imag']) for k,d in w['values'].items()}
    P,Q,Jx,Jy,Hxx,Hxy=[v[k] for k in ['P','Q','Jx','Jy','Hxx','Hxy']];gap=v['gap'];U=v['vectors']
    qx=(P@Jx@Q+Q@Jx@P)/gap
    fc=np.vdot(U[:,1],Jx@U[:,1]);fxy=np.trace(P@Jx@Q@Jy);fyx=np.trace(P@Jy@Q@Jx)
    fpx=np.trace(P@(.5*Hxx@Q@Jy+Jx@qx@Jy+.5*Jx@Q@Hxy))
    fpy=np.trace(P@(.5*Hxy@Q@Jx+Jy@qx@Jx+.5*Jy@Q@Hxx))
    yy=-(fpx/gap**2-2*fc*fxy/gap**3+fpy/gap**2-2*fc*fyx/gap**3)
    aa=data[w['N'],w['case_id']]; idx=tuple(w['index'])
    close(float(abs(yy-v['Y_K'])),0);close(float(abs(v['Y_K']-aa['Y_K'][idx])),0)
    if w['label']=='derivative_only': close(float(yy.real),-5/1156)
    if w['label']=='origin' and w['case_id']=='CY':close(float(yy.real),-1/2000)
    witness_rows.append(dict(case=w['case_id'],N=w['N'],label=w['label'],Y_reconstructed_real=float(yy.real),Y_reconstructed_imag=float(yy.imag),absolute_error=float(abs(yy-v['Y_K']))))
assert len(witness_rows)==12
for rr in reconstruction:
    assert rr['scaled_max']<1e-10
    if rr['kind'] in ['source_diagnostic','curvature_sign','isolated_scalar_control']: assert rr['relative_l2']<1e-10
feature_norms={case:float(np.sqrt(np.mean(data[128,case]['Phi_FD'][...,col]**2))) for case,col in [('C0',2),('CX',0),('CY',1)]}
assert all(v>1e-8 for v in feature_norms.values())
raw=read(root/'raw_cache_manifest.json');assert len(raw)==63
assert sum(r['storage']=='retained_npz' for r in raw)==9
assert sum(r['storage']=='streamed_not_retained' and r['path'] is None for r in raw)==54
savecsv('recalculated_quality.csv',rows);savecsv('recalculated_q_convergence.csv',qrows)
savecsv('recalculated_grid_convergence.csv',convergence);savecsv('recalculated_array_checks.csv',reconstruction);savecsv('reconstructed_witnesses.csv',witness_rows)
summary=dict(review_date='2026-10-15',task_id='Q1_2B_T001',review_scope='Saved-array arithmetic, small stored-matrix witnesses, code and provenance review. No Hamiltonian solves, fitting, user-module execution, or local-test reruns.',
 archive_sha256=sha(root.parent.parent/'Q1_2B_T001_return.zip') if (root.parent.parent/'Q1_2B_T001_return.zip').exists() else None,
 manifest_files_verified=len(manifest['files']),executed_source_entries_verified=len(prov['code_sha256']),input_entries_verified=len(plan['input_sha256']),original_restart_files_compared=original_context_checked,
 previous_scientific_hashes_matched=previous_source_checked,old_files_794='Local reported check; not all old files were delivered for independent verification.',
 plan_sha256=prov['plan_sha256'],ticket_sha256=prov['ticket_sha256'],manuscript_sha256=prov['manuscript_sha256'],source_digest=prov['source_digest'],
 local_test_methods=8,recorded_checks=2207,recorded_categories=dict(Counter(c['category'] for c in checks)),independent_array_field_hashes=field_count,
 model_grid_blocks=9,model_grid_q_configurations=63,base_rows=sum(n*n for n,c in data),fits_performed=0,
 q_steps=[.02,.01,.005],source_comparison_max_relative=max(r['relative_l2'] for r in reconstruction if r['kind']=='source_diagnostic'),
 q_finest_max_relative=max(r['relative_l2'] for r in qrows if r['delta_q']==.005),grid_finest_max_relative=max(r['relative_l2'] for r in rows if r['N']==128),
 isolated_feature_rms_N128=feature_norms,
 min_reported_gap=min(r['min_gap'] for r in qr),min_reported_mu_distance=min(r['min_distance_mu'] for r in qr),min_reported_cross_band_denominator=min(r['minimum_denominator_abs'] for r in qr),
 witnesses_reconstructed=12,witness_max_absolute=max(r['absolute_error'] for r in witness_rows),retained_base_caches_not_in_packet=9,streamed_shifted_caches_unavailable=54,
 ledger_matched_command_pairs=len(bycmd),unmatched_ledger_records=0,old_ledger_byte_prefix_preserved=True,task_seconds=str(task_seconds),project_seconds=str(project_seconds),
 return_archive_bytes=(root.parent.parent/'Q1_2B_T001_return.zip').stat().st_size,peak_memory_bytes=resources['peak_memory_bytes'],memory_limit_enforced=False,ai_usage='unavailable',
 external_validation_sidecar_in_packet=False,scope_limitations=['No full-grid raw Kubo eigenpair reconstruction: base caches retained locally; shifted caches streamed.','No independent Windows runner execution.','No coefficient recovery, held-out generalization, or complete symmetric conductivity claim.'])
(out/'Q1_2B_T001_REVIEW_AUDIT.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
print(json.dumps(summary,indent=2))
print('\nFEATURE ERRORS:')
for n in [32,64,128]:
 for c in ['C0','CX','CY']:
  r=next(r for r in rows if r['N']==n and r['case']==c and r['quantity']=='Y_src_FD')
  print(c,n,100*r['relative_l2'])
