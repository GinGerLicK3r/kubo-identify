"""T009 inference-only orchestration: new features, then frozen predictions, then raw labels."""
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import sys
import traceback
from contextlib import redirect_stdout
import numpy as np
import scipy
from qgeom.core.model import PointState
from qgeom.core.bands import diagonalize_state
from qgeom.core.affine import rescale_homogeneous
from qgeom.geometry.band_jets import band_jet_geometry
from qgeom.discovery.factored_reconstruction import predict_factored
from qgeom.validation.symbolic_validation import require_domain
from qgeom.validation.freeze import freeze_record, require_frozen_record
from qgeom.validation.provenance import jsonable
from qgeom.results.tensor_cache import verify_hashes
from qgeom.observables.nonlinear_dc import NonlinearDCGreenFunction
from qgeom.observables.tensor_projection import project_quadratic_tensor
from .identifiability_grammar import candidates, NAMES, ALGEBRAIC_RELATIONS
from .geometry_transfer_models import generate_local_bank, LocalQuadraticModel, PeriodicTextureModel, shifted_grid

ROOT=Path(__file__).resolve().parents[4]
TASK='ULRICH_NLHE_T009';WORK=ROOT/'workflow/work'/TASK
SOURCES=['src/qgeom/benchmarks/ulrich_nlhe/geometry_transfer_run.py',
    'src/qgeom/benchmarks/ulrich_nlhe/geometry_transfer_models.py',
    'tests/test_ulrich_geometry_transfer.py','scripts/run_framework_checks.py',f'configs/{TASK}.json']


def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(p,v):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(jsonable(v),indent=2,allow_nan=False)+'\n',encoding='utf-8')
def arrays(p):
    with np.load(p,allow_pickle=False) as z:return {k:z[k] for k in z.files}
def table(p,rows):
    if not rows:return
    with Path(p).open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
def event(kind,**kw):
    with (WORK/'exposure_events.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps(jsonable(dict(event=kind,utc=datetime.now(timezone.utc).isoformat(),**kw)))+'\n')
        f.flush();os.fsync(f.fileno())


class Stop(RuntimeError):
    def __init__(self,status,reason):super().__init__(reason);self.status=status


def repair_authorization(work):
    work=Path(work)
    if (work/'STOP_AFTER_REPAIR.json').exists():raise PermissionError('Repair exhausted; preserve second stop')
    repair=require_frozen_record(work/'REPAIR_01_FREEZE.json')
    if sha(work/'STOP.json')!=repair['original_stop_sha256'] or sha(work/'T009_GEOMETRY_PLAN_FREEZE.json')!=repair['original_plan_sha256']:
        raise PermissionError('Repair cannot replace original failure or plan')
    return repair


def no_learning(frame,event_name,arg):
    """Runtime fence: an accidental discovery/fit call fails before its body."""
    if event_name=='call' and frame.f_globals.get('__name__','').startswith('qgeom.'):
        name=frame.f_code.co_name.lower()
        if any(word in name for word in ('fit_','_fit','search','tomography','lstsq','optimize')):
            raise PermissionError('Inference-only task cannot call '+name)


def authorize(root,work,batch,task_id):
    if task_id!=TASK:raise PermissionError('T009 authorization required')
    root,work=Path(root),Path(work)
    repair=repair_authorization(work) if (work/'STOP.json').exists() else None
    plan=require_frozen_record(work/'T009_GEOMETRY_PLAN_FREEZE.json')
    if plan['task_id']!=TASK or batch not in plan['config']['batch_order']:raise PermissionError('Unplanned batch')
    verify_hashes(root,plan['input_hashes'])
    verify_hashes(root,repair['repaired_source_hashes'] if repair else plan['source_hashes'])
    if repair and not read(work/'repair_01/control.json')['passed']:raise PermissionError('Repair shape control required')
    candidate=require_frozen_record(root/plan['candidate']['path'],plan['candidate']['payload_sha256'])
    if candidate['status']!='construction_informed_candidate_on_exposed_data':raise PermissionError('Candidate status changed')
    control=read(work/'controls.json')
    if not control['passed'] or control['plan_payload_sha256']!=read(work/'T009_GEOMETRY_PLAN_FREEZE.json')['sha256']:
        raise PermissionError('Required controls/plan absent')
    metrics=read(work/'metrics.json')
    if metrics['status']!='IMPLEMENTING':raise PermissionError('Task closed or scientific gate failed')
    for previous in plan['config']['batch_order'][:plan['config']['batch_order'].index(batch)]:
        complete=read(work/'batches'/previous/'COMPLETE.json')
        if not complete['passed']:raise PermissionError('Earlier scientific failure blocks later batches')
        verify_hashes(work/'batches'/previous,complete['hashes'])
    return plan


def coefficients(energies,cfg):
    batch_shape=energies.shape[:-1]
    coords={'xi_minus':energies[...,0].reshape(-1),'xi_plus':energies[...,1].reshape(-1)}
    center=np.mean(energies,axis=-1);gap=energies[...,1]-energies[...,0]
    if not (np.isfinite(energies).all() and np.all((center>=-2.5)&(center<=2.5)) and np.all((gap>=1.5)&(gap<=4.5))):
        raise Stop('MODEL_OR_GEOMETRY_BLOCKER','New point outside original spectral domain')
    values=[]
    for i,name in enumerate(cfg['canonical_order']):
        path=ROOT/'workflow/outbox/ULRICH_NLHE_T007S/channels'/f'{i:02d}';result=read(path/'result.json')
        if not result['eligible']:raise Stop('INPUT_OR_FREEZE_BLOCKER','Changed frozen eligibility')
        if result['zero']:
            if result['status']!='NUMERICALLY_ZERO_CANDIDATE':raise Stop('INPUT_OR_FREEZE_BLOCKER','Changed numerical zero')
            values.append(np.zeros(energies.shape[:-1]))
        else:
            model=read(path/'model.json');require_domain(coords,model['domain'])
            values.append(predict_factored(model,coords).reshape(batch_shape))
    values=np.stack(values,axis=-1)
    if not np.isfinite(values).all():raise Stop('INPUT_OR_FREEZE_BLOCKER','Nonfinite frozen coefficient inference')
    return values


def response_row(batch,offset,target,region,truth,pred,cfg):
    delta=pred-truth;rms=float(np.sqrt(np.mean(truth*truth)));absolute=float(np.sqrt(np.mean(delta*delta)))
    relative=float(np.linalg.norm(delta)/max(np.linalg.norm(truth),np.finfo(float).tiny))
    branch='relative' if rms>cfg['gates']['raw_rms_near_zero'] else 'absolute_near_zero'
    limit=cfg['gates']['response_relative_l2_max'] if branch=='relative' else cfg['gates']['absolute_rms_near_zero_max']
    return dict(batch=batch,offset=offset,target=target,region=region,count=truth.size,raw_rms=rms,
        absolute_rms=absolute,relative_l2=relative,maximum_absolute_residual=float(np.max(np.abs(delta))),
        signed_mean_residual=float(np.mean(delta)),residual_sum_squares=float(np.sum(delta*delta)),
        reference_sum_squares=float(np.sum(truth*truth)),branch=branch,threshold=limit,
        passed=bool(np.isfinite(pred).all() and (relative if branch=='relative' else absolute)<=limit))


def guard_row(rows,label,name,residual,reference,tolerance,absolute=False):
    value=float(np.max(np.abs(residual)))
    normalized=value if absolute else value/max(1.,float(np.max(np.abs(reference))))
    rows.append(dict(location=label,check=name,absolute=value,normalized=normalized,threshold=tolerance,
        passed=bool(np.isfinite(normalized) and normalized<=tolerance)))


def primitive(model,k,params,label,checks,cfg):
    h=model.hamiltonian(k,params)
    bands=diagonalize_state(model,PointState(k,params,label,'prospective_geometry'),{})
    second=np.stack([np.stack([model.second_derivative(k,a,b,params) for b in range(2)],axis=-3) for a in range(2)],axis=-4)
    geom=band_jet_geometry(bands,second)
    tol=cfg['gates']['geometry_algebra_normalized_max']
    guard_row(checks,label,'Hermiticity',h-h.swapaxes(-1,-2).conj(),h,cfg['gates']['Hermiticity_absolute_max'],True)
    first=np.stack(bands.derivatives,axis=-3)
    guard_row(checks,label,'first_Hermiticity',first-first.swapaxes(-1,-2).conj(),first,cfg['gates']['Hermiticity_absolute_max'],True)
    guard_row(checks,label,'Hessian_Hermiticity',second-second.swapaxes(-1,-2).conj(),second,cfg['gates']['Hermiticity_absolute_max'],True)
    guard_row(checks,label,'mixed_derivatives',second-second.swapaxes(-4,-3),second,tol)
    p=geom['projectors'];energy=geom['energies']
    guard_row(checks,label,'eigenpair',h@bands.vectors-bands.vectors*energy[...,None,:],h,tol)
    guard_row(checks,label,'projector_reconstruction',np.einsum('...n,...nij->...ij',energy,p)-h,h,tol)
    guard_row(checks,label,'projector_completeness',p.sum(axis=-3)-np.eye(2),p,tol)
    guard_row(checks,label,'projector_idempotence',p@p-p,p,tol)
    guard_row(checks,label,'metric_symmetry',geom['metric']-geom['metric'].swapaxes(-1,-2),geom['metric'],tol)
    guard_row(checks,label,'curvature_antisymmetry',geom['curvature']+geom['curvature'].swapaxes(-1,-2),geom['curvature'],tol)
    gap=energy[...,1]-energy[...,0];minimum=float(np.min(gap))
    checks.append(dict(location=label,check='minimum_stencil_gap',absolute=minimum,normalized=minimum,
        threshold=cfg['gates']['local_stencil_minimum_gap'],passed=minimum>=cfg['gates']['local_stencil_minimum_gap']))
    if isinstance(model,PeriodicTextureModel):
        jet=model.jets(k)
        guard_row(checks,label,'analytical_spectrum',energy-np.stack([jet['center']-jet['radius'],jet['center']+jet['radius']],axis=-1),
            energy,tol)
        guard_row(checks,label,'unit_vector',np.sum(jet['n']**2,axis=-1)-1,np.ones_like(gap),tol)
    return geom,h,first,second


def new_features(model,k,cfg,directory):
    checks=[];geom,h,j,second=primitive(model,k,{},'center',checks,cfg)
    versions={}
    for name,step in (('coarse',cfg['geometry']['base_step']),('fine',cfg['geometry']['fine_step'])):
        dg=[];do=[]
        for axis in range(2):
            shift=np.eye(2)[axis]*step
            plus=primitive(model,k+shift,{},f'{name}_plus{axis}',checks,cfg)[0]
            minus=primitive(model,k-shift,{},f'{name}_minus{axis}',checks,cfg)[0]
            dg.append((plus['metric'][...,0,:,:]-minus['metric'][...,0,:,:])/(2*step))
            do.append((plus['curvature'][...,0,:,:]-minus['curvature'][...,0,:,:])/(2*step))
        dg=np.stack(dg,axis=-3);do=np.stack(do,axis=-3)
        _,hall,_=candidates(geom,dg,do)
        for left,right,factor in ALGEBRAIC_RELATIONS:
            guard_row(checks,name,left+'='+str(factor)+right,hall[...,NAMES.index(left),:,:,:]-factor*hall[...,NAMES.index(right),:,:,:],
                hall,cfg['gates']['geometry_algebra_normalized_max'])
        versions[name]=hall[..., [NAMES.index(n) for n in cfg['canonical_order']],:,:,:]
    versions['primary']=(4*versions['fine']-versions['coarse'])/3
    np.savez_compressed(directory/'features.npz',**versions,energies=geom['energies'],H=h,J=j,K=second,k=k,local_indices=np.arange(len(k)))
    table(directory/'geometry_checks.csv',checks)
    if not all(c['passed'] for c in checks):raise Stop('MODEL_OR_GEOMETRY_BLOCKER','Primitive/stencil/canonical-identity guard failed')
    return versions,geom['energies'],h,j,second


def prepare():
    cfg=read(ROOT/'configs'/f'{TASK}.json');inputs=read(WORK/'input_hashes.json');verify_hashes(ROOT,inputs)
    identity=read(WORK/'preflight.json')['candidate']
    plan=dict(task_id=TASK,config=cfg,input_hashes=inputs,source_hashes={p:sha(ROOT/p) for p in SOURCES},
        candidate=identity,no_refit=True,information_regime='construction_informed_no_final_answer',
        sensitivity_classification='If any failing response block has fine-primary RMS >= primary residual RMS, classify numerical geometry inconclusive; never pass it.',
        geometry_previous_exposure=read(WORK/'exposure_preflight.json'))
    frozen=freeze_record(WORK/'T009_GEOMETRY_PLAN_FREEZE.json',plan)
    event('plan_frozen',sha256=sha(WORK/'T009_GEOMETRY_PLAN_FREEZE.json'))
    sys.path.insert(0,str(ROOT/'tests'))
    from test_ulrich_geometry_transfer import guard_tests, derivative_tests
    tests=guard_tests(WORK/'mock_guards',authorize,save,sha,no_learning,SOURCES,ROOT,TASK)
    save(WORK/'mock_controls.json',tests)
    # Exposed T008 ID128: use old features and saved labels only for this control.
    old=ROOT/'workflow/outbox/ULRICH_NLHE_T008/batches/00'
    pred=arrays(old/'predictions.npz');raw=arrays(old/'raw_reference.npz')
    table_root=ROOT/'workflow/outbox/ULRICH_NLHE_T006'
    with (table_root/'spectral_parameters.csv').open(newline='',encoding='utf-8') as f:row=list(csv.DictReader(f))[128]
    energies=np.asarray([[float(row['xi_minus']),float(row['xi_plus'])]])
    coeff=coefficients(energies,cfg)[0]
    metadata=read(table_root/'feature_reconstruction.json');base=arrays(table_root/'base_features.npz')
    phi=rescale_homogeneous(base['richardson_from_T004'],float(row['lambda']),metadata['degrees'])
    rebuilt=np.stack([phi[:,:,a,b,c]@coeff for a,b,c in cfg['targets'].values()],axis=-1)
    np.savez_compressed(WORK/'id128_control.npz',rebuilt=rebuilt,saved=pred['prediction'][0],coefficients=coeff)
    assert np.allclose(coeff,pred['coefficients'][0],rtol=1e-12,atol=1e-14)
    assert np.allclose(rebuilt,pred['prediction'][0],rtol=1e-12,atol=1e-14)
    rows=[]
    for ci,(name,(a,b,c)) in enumerate(cfg['targets'].items()):
        for half in range(2):
            ix=np.arange(half*32,(half+1)*32)
            rows.append(response_row('EXPOSED_ID128',0,name,str(half),raw['hall'][0,ix,a,b,c],rebuilt[ix,ci],cfg))
    table(WORK/'id128_control.csv',rows)
    if not all(r['passed'] for r in rows):raise Stop('INPUT_OR_FREEZE_BLOCKER','Exposed ID128 API replay failed')
    derivative_rows=derivative_tests(cfg,WORK)
    table(WORK/'model_derivative_checks.csv',derivative_rows)
    if not all(r['passed'] for r in derivative_rows):raise Stop('MODEL_OR_GEOMETRY_BLOCKER','Analytic model derivative control failed')
    if (WORK/'local_jets.npz').exists():raise PermissionError('Existing local jets must be reused, never regenerated')
    event('local_generation_started',seed=cfg['new_local_probes']['seed'])
    jets=generate_local_bank(cfg);np.savez_compressed(WORK/'local_jets.npz',**jets)
    freeze_record(WORK/'LOCAL_JETS_FREEZE.json',dict(task_id=TASK,sha256=sha(WORK/'local_jets.npz'),
        plan_sha256=sha(WORK/'T009_GEOMETRY_PLAN_FREEZE.json'),seed=cfg['new_local_probes']['seed'],count=96))
    event('local_jets_frozen',sha256=sha(WORK/'local_jets.npz'))
    save(WORK/'controls.json',dict(passed=True,plan_payload_sha256=frozen['sha256'],mock_tests=tests,
        derivative_check_rows=len(derivative_rows),exposed_wiring_blocks=4,new_raw_control_calls=0))
    save(WORK/'metrics.json',dict(task_id=TASK,status='IMPLEMENTING',completed_batches=[],refits=0,searches=0,tomography=0,
        raw_vector_calls=0,raw_scalar_components=0,target_predictions=0,result_freeze=False))
    save(WORK/'exposure_register.json',dict(task_id=TASK,generated_local_jets=96,geometry_exposed_batches=[],
        prediction_exposed_batches=[],raw_exposed_batches=[],completed_batches=[],closed_batches=cfg['batch_order']))
    print('PASS mock guards, inference fence, ID128 cache replay, analytic model derivatives; local bank frozen',flush=True)


def expose(kind,batch,rows):
    register=read(WORK/'exposure_register.json');key=kind+'_exposed_batches'
    if batch not in register[key]:register[key].append(batch)
    register['closed_batches']=[b for b in register['closed_batches'] if b!=batch]
    save(WORK/'exposure_register.json',register);event(kind+'_exposure',batch=batch,rows=rows)


def tensor_rows(raw,hall,ohmic,batch,cfg):
    scale=np.max(np.abs(raw),axis=(-3,-2,-1));rows=[]
    def check(name,value):
        absolute=np.max(np.abs(value),axis=tuple(range(scale.ndim,value.ndim))) if value.ndim>scale.ndim else np.abs(value)
        normalized=np.where(scale>cfg['gates']['raw_rms_near_zero'],absolute/np.maximum(scale,np.finfo(float).tiny),absolute)
        rows.append(dict(batch=batch,check=name,maximum_absolute=float(np.max(absolute)),
            maximum_normalized=float(np.max(normalized)),threshold=cfg['gates']['tensor_normalized_max'],
            passed=bool(np.isfinite(normalized).all() and np.max(normalized)<=cfg['gates']['tensor_normalized_max'])))
    prefix=tuple(range(raw.ndim-3));a,b,c=range(raw.ndim-3,raw.ndim)
    check('input_exchange',raw-raw.swapaxes(-1,-2));check('raw_equals_hall_plus_ohmic',raw-hall-ohmic)
    check('hall_cyclic_sum',hall+hall.transpose(prefix+(b,c,a))+hall.transpose(prefix+(c,a,b)))
    check('ohmic_first_exchange',ohmic-ohmic.swapaxes(-3,-2));check('ohmic_last_exchange',ohmic-ohmic.swapaxes(-1,-2))
    check('yxx_projection',hall[...,1,0,0]-(2/3)*(raw[...,1,0,0]-raw[...,0,0,1]))
    check('xyy_projection',hall[...,0,1,1]-(2/3)*(raw[...,0,1,1]-raw[...,1,0,1]))
    rows.append(dict(batch=batch,check='finite_outputs',maximum_absolute=0.,maximum_normalized=0.,
        threshold=0.,passed=bool(all(np.isfinite(x).all() for x in (raw,hall,ohmic)))))
    return rows


def execute_batch(batch_name):
    plan=authorize(ROOT,WORK,batch_name,os.environ.get('QGEOM_TASK_ID'));cfg=plan['config']
    directory=WORK/'batches'/batch_name
    if (directory/'COMPLETE.json').exists():raise PermissionError('Reuse completed batch, do not recalculate')
    resuming=directory.exists()
    if resuming:
        repair=repair_authorization(WORK)
        if batch_name!=repair['resume_batch'] or (directory/'PREDICTION_FREEZE.json').exists() or list(directory.glob('raw_*')):
            raise Stop('IMPLEMENTATION_BLOCKED','Ambiguous partial raw/prediction work: preserve rather than rerun')
        verify_hashes(directory,repair['saved_batch_hashes'])
        event('resume_after_diagnosed_shape_error',batch=batch_name,reusing_saved_geometry=True,prior_raw_calls=0)
    else:
        directory.mkdir(parents=True)
        save(directory/'STARTED.json',dict(batch=batch_name,plan_sha256=sha(WORK/'T009_GEOMETRY_PLAN_FREEZE.json')))
    if batch_name.startswith('LOCAL'):
        frozen=require_frozen_record(WORK/'LOCAL_JETS_FREEZE.json')
        if sha(WORK/'local_jets.npz')!=frozen['sha256']:raise Stop('INPUT_OR_FREEZE_BLOCKER','Local bank changed')
        bank=arrays(WORK/'local_jets.npz');anchor=int(batch_name[-1])
        model=LocalQuadraticModel(bank['H0'][anchor],bank['J'][anchor],bank['K'][anchor])
        k=np.zeros((32,2));indices=np.arange(32)[:,None];offsets=[0.];n=0;family='LOCAL'
    else:
        family,ntext=batch_name.split('_N');n=int(ntext)
        spec=next(m for m in cfg['periodic_models'] if m['id']==family)
        model=PeriodicTextureModel(spec,cfg['common_periodic_spectrum']);k,indices=shifted_grid(n,cfg)
        offsets=cfg['common_periodic_spectrum']['center_offsets']
    if resuming:
        saved=arrays(directory/'features.npz')
        features={key:saved[key] for key in ('primary','fine','coarse')}
        e,h,j,second=saved['energies'],saved['H'],saved['J'],saved['K']
    else:
        np.savez_compressed(directory/'coordinates.npz',k=k,grid_indices=indices,row_ids=np.arange(len(k)),offsets=np.asarray(offsets))
        expose('geometry',batch_name,len(k))
        features,e,h,j,second=new_features(model,k,cfg,directory)
    shifted=np.stack([e+offset for offset in offsets]);ranges=[]
    for offset,energy in zip(offsets,shifted):
        ranges.append(dict(offset=offset,xi_minus_min=float(energy[:,0].min()),xi_minus_max=float(energy[:,0].max()),
            xi_plus_min=float(energy[:,1].min()),xi_plus_max=float(energy[:,1].max()),
            center_min=float(energy.mean(axis=-1).min()),center_max=float(energy.mean(axis=-1).max()),
            gap_min=float((energy[:,1]-energy[:,0]).min()),gap_max=float((energy[:,1]-energy[:,0]).max())))
    if not resuming:save(directory/'domain_ranges.json',ranges)
    expose('prediction',batch_name,len(k)*len(offsets))
    coeff=coefficients(shifted,cfg)
    def contract(phi):
        return np.stack([np.einsum('pa,opa->op',phi[:,:,a,b,c],coeff) for a,b,c in cfg['targets'].values()],axis=-1)
    primary=contract(features['primary']);fine=contract(features['fine'])
    np.savez_compressed(directory/'predictions.npz',energies=shifted,coefficients=coeff,prediction=primary,
        fine_prediction=fine,offsets=np.asarray(offsets),row_ids=np.arange(len(k)),components=np.asarray(list(cfg['targets'])))
    freeze_record(directory/'PREDICTION_FREEZE.json',dict(task_id=TASK,batch=batch_name,
        candidate=plan['candidate'],plan_sha256=sha(WORK/'T009_GEOMETRY_PLAN_FREEZE.json'),
        row_ids=list(range(len(k))),offsets=offsets,coefficient_shape=list(coeff.shape),
        hashes={p:sha(directory/p) for p in ('predictions.npz','features.npz','coordinates.npz')},
        raw_evaluation_started=False))
    event('prediction_frozen',batch=batch_name,sha256=sha(directory/'PREDICTION_FREEZE.json'))
    hh=np.stack([h+offset*np.eye(2) for offset in offsets])
    jj=np.broadcast_to(j,(len(offsets),)+j.shape);kk=np.broadcast_to(second,(len(offsets),)+second.shape)
    reference=NonlinearDCGreenFunction(temperature=0.,gamma=.18,chemical_potential=0.,spectral_normalization='unit_integral')
    raw=np.empty((len(offsets),len(k),2,2,2));metrics=read(WORK/'metrics.json')
    expose('raw',batch_name,len(k)*len(offsets))
    for a,b,c in cfg['raw_components']:
        label=f'{a}{b}{c}';points=len(k)*len(offsets)
        save(directory/f'raw_{label}_START.json',dict(batch=batch_name,component=[a,b,c],scalar_count=points,
            prediction_freeze_sha256=sha(directory/'PREDICTION_FREEZE.json')))
        metrics['raw_vector_calls']+=1;metrics['raw_scalar_components']+=points;save(WORK/'metrics.json',metrics)
        event('raw_call_start',batch=batch_name,component=[a,b,c],scalar_count=points)
        value=reference.evaluate(hh,jj[:,:,a],jj[:,:,b],jj[:,:,c],kk[:,:,b,c])
        np.savez_compressed(directory/f'raw_{label}.npz',value=value,row_ids=np.arange(len(k)),offsets=np.asarray(offsets))
        save(directory/f'raw_{label}_DONE.json',dict(sha256=sha(directory/f'raw_{label}.npz'),scalar_count=points))
        raw[...,a,b,c]=raw[...,a,c,b]=value
    np.savez_compressed(directory/'raw_before_projection.npz',raw=raw)
    if not np.isfinite(raw).all():raise Stop('PROSPECTIVE_RESPONSE_MISMATCH','Nonfinite raw tensor preserved')
    projection=project_quadratic_tensor(raw);hall=projection.hall;ohmic=projection.ohmic
    np.savez_compressed(directory/'raw_reference.npz',raw=raw,hall=hall,ohmic=ohmic,
        row_ids=np.arange(len(k)),offsets=np.asarray(offsets))
    tensors=tensor_rows(raw,hall,ohmic,batch_name,cfg);table(directory/'tensor_checks.csv',tensors)
    errors=[];sensitivity=[];integrated=[]
    regions=([(f'half{ix}',np.asarray(ids)) for ix,ids in enumerate(cfg['new_local_probes']['halves'])] if n==0
        else [('full',np.arange(len(k)))]+[(f'q{a}{b}',np.flatnonzero((indices[:,0]>=n//2)==bool(a))[
            (indices[np.flatnonzero((indices[:,0]>=n//2)==bool(a)),1]>=n//2)==bool(b)]) for a in range(2) for b in range(2)])
    for oi,offset in enumerate(offsets):
        for ci,(target,(a,b,c)) in enumerate(cfg['targets'].items()):
            truth=hall[oi,:,a,b,c];prediction=primary[oi,:,ci]
            for region,ix in regions:
                errors.append(response_row(batch_name,offset,target,region,truth[ix],prediction[ix],cfg))
                delta=fine[oi,ix,ci]-prediction[ix]
                sensitivity.append(dict(batch=batch_name,offset=offset,target=target,region=region,
                    rms=float(np.sqrt(np.mean(delta*delta))),maximum_absolute=float(np.max(np.abs(delta))),
                    signed_mean=float(np.mean(delta))))
            if n:
                integrated.append(dict(batch=batch_name,family=family,grid=n,offset=offset,target=target,
                    reference_mean=float(np.mean(truth)),prediction_mean=float(np.mean(prediction)),
                    mean_residual=float(np.mean(prediction-truth)),reference_rms=float(np.sqrt(np.mean(truth*truth))),
                    prediction_rms=float(np.sqrt(np.mean(prediction*prediction))),
                    reference_mean_absolute=float(np.mean(np.abs(truth))),prediction_mean_absolute=float(np.mean(np.abs(prediction)))))
    table(directory/'response_errors.csv',errors);table(directory/'geometry_sensitivity.csv',sensitivity)
    table(directory/'integrated_diagnostics.csv',integrated)
    passed=all(r['passed'] for r in errors+tensors)
    result=dict(batch=batch_name,family=family,passed=passed,rows=len(k)*len(offsets),
        response_gate_rows=len(errors),target_predictions=primary.size,
        nonvacuity={target:any(r['target']==target and r['branch']=='relative' for r in errors) for target in cfg['targets']},
        maximum_relative_l2=max(r['relative_l2'] for r in errors),
        sensitivity_comparable=any(not r['passed'] and s['rms']>=r['absolute_rms'] for r,s in zip(errors,sensitivity)),
        hashes={p.name:sha(p) for p in directory.iterdir() if p.is_file()})
    save(directory/'COMPLETE.json',result)
    metrics['completed_batches'].append(batch_name);metrics['target_predictions']+=primary.size;save(WORK/'metrics.json',metrics)
    register=read(WORK/'exposure_register.json');register['completed_batches'].append(batch_name);save(WORK/'exposure_register.json',register)
    event('batch_completed',batch=batch_name,passed=passed,sha256=sha(directory/'COMPLETE.json'))
    print(batch_name,'PASS' if passed else 'FAIL','worst relative L2',result['maximum_relative_l2'],flush=True)
    if not passed:
        status='NUMERICAL_GEOMETRY_INCONCLUSIVE' if result['sensitivity_comparable'] and all(r['passed'] for r in tensors) else 'PROSPECTIVE_RESPONSE_MISMATCH'
        raise Stop(status,'Fixed primary response/tensor gate failed; later batches remain closed')


def summarize(final=False):
    cfg=read(ROOT/'configs'/f'{TASK}.json');metrics=read(WORK/'metrics.json')
    records={name:[] for name in ('response_errors.csv','tensor_checks.csv','geometry_sensitivity.csv','integrated_diagnostics.csv')}
    completed=[]
    for name in metrics['completed_batches']:
        directory=WORK/'batches'/name;complete=read(directory/'COMPLETE.json');verify_hashes(directory,complete['hashes']);completed.append(complete)
        for filename in records:
            if (directory/filename).exists():
                with (directory/filename).open(newline='',encoding='utf-8') as f:records[filename].extend(csv.DictReader(f))
    for name,rows in records.items():table(WORK/name,rows)
    errors=records['response_errors.csv']
    if errors:
        primary=[r for r in errors if not r['region'].startswith('q')]
        squares=sum(float(r['residual_sum_squares']) for r in primary);count=sum(int(r['count']) for r in primary)
        reference=sum(float(r['reference_sum_squares']) for r in primary)
        metrics.update(response_gate_rows=len(errors),passed_response_rows=sum(r['passed']=='True' for r in errors),
            distinct_target_values=count,aggregate_absolute_rms=float(np.sqrt(squares/count)),
            aggregate_relative_l2=float(np.sqrt(squares/max(reference,np.finfo(float).tiny))),
            maximum_relative_l2=max(float(r['relative_l2']) for r in errors),
            maximum_absolute_rms=max(float(r['absolute_rms']) for r in errors),
            maximum_absolute_residual=max(float(r['maximum_absolute_residual']) for r in errors),
            maximum_tensor_normalized=max(float(r['maximum_normalized']) for r in records['tensor_checks.csv']),
            maximum_geometry_sensitivity_rms=max(float(r['rms']) for r in records['geometry_sensitivity.csv']))
    means=records['integrated_diagnostics.csv'];changes=[]
    for row in means:
        if row['grid']=='64':
            older=next((v for v in means if v['grid']=='32' and all(v[k]==row[k] for k in ('family','offset','target'))),None)
            if older:changes.append(dict(family=row['family'],offset=row['offset'],target=row['target'],
                reference_mean_change=float(row['reference_mean'])-float(older['reference_mean']),
                prediction_mean_change=float(row['prediction_mean'])-float(older['prediction_mean']),
                reference_rms_change=float(row['reference_rms'])-float(older['reference_rms'])))
    table(WORK/'mesh_changes.csv',changes)
    save(WORK/'metrics.json',metrics)
    if final:
        assert metrics['completed_batches']==cfg['batch_order']
        assert metrics['response_gate_rows']==metrics['passed_response_rows']==132
        assert metrics['distinct_target_values']==metrics['target_predictions']==61632 and metrics['raw_scalar_components']==184896
        signal={family:{t:any(r['family']==family and r['nonvacuity'][t] for r in completed) for t in cfg['targets']}
            for family in ('LOCAL','UG9_A','UG9_B')}
        save(WORK/'nonvacuity.json',signal)
        if not all(all(v.values()) for v in signal.values()):raise Stop('SIGNAL_INSUFFICIENT_FOR_GENERALIZATION','Required family/target has only negligible blocks')
        plan=authorize(ROOT,WORK,cfg['batch_order'][-1],os.environ.get('QGEOM_TASK_ID'))
        freeze_record(WORK/'T009_NEW_GEOMETRY_RESULT_FREEZE.json',dict(task_id=TASK,status='NEW_GEOMETRY_TRANSFER_PASS',
            unchanged_candidate=plan['candidate'],plan_sha256=sha(WORK/'T009_GEOMETRY_PLAN_FREEZE.json'),
            local_bank_sha256=sha(WORK/'local_jets.npz'),completed_batches=cfg['batch_order'],
            completion_hashes={n:sha(WORK/'batches'/n/'COMPLETE.json') for n in cfg['batch_order']},
            summaries={n:sha(WORK/n) for n in records if (WORK/n).exists()},nonvacuity=signal,claims=cfg['claims'],
            repair_sha256=sha(WORK/'REPAIR_01_FREEZE.json') if (WORK/'REPAIR_01_FREEZE.json').exists() else None,
            next_task_authorized=False))
        metrics.update(status='NEW_GEOMETRY_TRANSFER_PASS',result_freeze=True);save(WORK/'metrics.json',metrics)
        save(WORK/'input_hashes_after.json',verify_hashes(ROOT,plan['input_hashes']))
        event('result_frozen',sha256=sha(WORK/'T009_NEW_GEOMETRY_RESULT_FREEZE.json'))
    return metrics


def main():
    if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
        raise PermissionError('Use the accounted T009 runner')
    if (WORK/'STOP.json').exists():repair_authorization(WORK)
    stream=io.StringIO()
    with redirect_stdout(stream):np.show_config()
    save(Path(os.environ['QGEOM_OUTPUT_DIR'])/'versions.json',dict(executable=sys.executable,python=sys.version,
        numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),numpy_config=stream.getvalue()))
    sys.setprofile(no_learning)
    try:
        if sys.argv[1:]==['prepare']:prepare()
        elif sys.argv[1:]==['repair-control']:
            repair=repair_authorization(WORK);verify_hashes(ROOT,repair['repaired_source_hashes'])
            cfg=read(ROOT/'configs'/f'{TASK}.json')
            old=arrays(WORK/'id128_control.npz')
            with (ROOT/'workflow/outbox/ULRICH_NLHE_T006/spectral_parameters.csv').open(newline='',encoding='utf-8') as f:
                row=list(csv.DictReader(f))[128]
            energies=np.broadcast_to([float(row['xi_minus']),float(row['xi_plus'])],(2,3,2))
            actual=coefficients(energies,cfg);expected=np.broadcast_to(old['coefficients'],(2,3,11))
            assert actual.shape==expected.shape and np.allclose(actual,expected,rtol=1e-12,atol=1e-14)
            np.savez_compressed(WORK/'repair_01/shape_control.npz',actual=actual,expected=expected)
            save(WORK/'repair_01/control.json',dict(passed=True,shape=list(actual.shape),
                maximum_absolute=float(np.max(np.abs(actual-expected))),exposed_id=128,new_raw_calls=0))
            print('PASS flatten/restore (2,3,2) -> (2,3,11) against exposed ID128 saved coefficients',flush=True)
        elif len(sys.argv)==3 and sys.argv[1]=='batch':
            execute_batch(sys.argv[2]);summarize()
        elif sys.argv[1:]==['finalize']:print(json.dumps(summarize(True),indent=2),flush=True)
        else:raise ValueError('Expected prepare, batch NAME, or finalize')
        return 0
    except Exception as exc:
        status=exc.status if isinstance(exc,Stop) else 'IMPLEMENTATION_BLOCKED'
        record=dict(status=status,error=repr(exc),traceback=traceback.format_exc())
        save(WORK/('STOP_AFTER_REPAIR.json' if (WORK/'STOP.json').exists() else 'STOP.json'),record)
        if (WORK/'metrics.json').exists():
            metrics=summarize();metrics.update(status=status,failure=record);save(WORK/'metrics.json',metrics)
        print(record['traceback'],flush=True);return 1
    finally:sys.setprofile(None)


if __name__=='__main__':raise SystemExit(main())
