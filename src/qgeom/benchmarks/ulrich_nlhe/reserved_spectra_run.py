"""T008: frozen prediction first, independent raw response second; never fit."""
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import sys
import time
import traceback
from contextlib import redirect_stdout
import numpy as np
import scipy
from qgeom.core.affine import affine_jets, rescale_homogeneous
from qgeom.discovery.factored_reconstruction import predict_factored
from qgeom.observables.nonlinear_dc import NonlinearDCGreenFunction
from qgeom.observables.tensor_projection import project_quadratic_tensor
from qgeom.results.tensor_cache import verify_hashes, load_tensor_block
from qgeom.validation.freeze import freeze_record, require_frozen_record
from qgeom.validation.provenance import jsonable
from qgeom.validation.symbolic_validation import require_domain

ROOT=Path(__file__).resolve().parents[4]
TASK='ULRICH_NLHE_T008'
WORK=ROOT/'workflow/work'/TASK
TABLE=ROOT/'workflow/outbox/ULRICH_NLHE_T006'
MODELS=ROOT/'workflow/outbox/ULRICH_NLHE_T007S/channels'
SOURCE_PATHS=['src/qgeom/benchmarks/ulrich_nlhe/reserved_spectra_run.py',
              'tests/test_ulrich_reserved_guard.py','scripts/run_framework_checks.py',f'configs/{TASK}.json']


def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(p,v):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(jsonable(v),indent=2,allow_nan=False)+'\n',encoding='utf-8')
def table(p,rows):
    with Path(p).open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
def arrays(p):
    with np.load(p,allow_pickle=False) as z:return {k:z[k] for k in z.files}
def event(kind,**values):
    with (WORK/'exposure_events.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps(jsonable(dict(event=kind,utc=datetime.now(timezone.utc).isoformat(),**values)))+'\n')
        f.flush();os.fsync(f.fileno())


class VerificationStop(RuntimeError):
    def __init__(self,status,reason):super().__init__(reason);self.status=status


def authorize_batch(root,work,ids,task_id):
    """The same guard is used by the actual batch entry and mock tests."""
    if task_id!=TASK:raise PermissionError('Only separately authorized T008 may evaluate reserved points')
    if any(type(i) is not int or not 128<=i<160 for i in ids):
        raise PermissionError('Outside the fixed reserved ID set')
    work=Path(work);root=Path(root)
    plan=require_frozen_record(work/'T008_VERIFICATION_PLAN_FREEZE.json')
    if plan['task_id']!=TASK or list(ids) not in plan['batches']:
        raise PermissionError('Unplanned batch')
    controls=read(work/'controls.json')
    if not controls['passed'] or controls['plan_payload_sha256']!=read(work/'T008_VERIFICATION_PLAN_FREEZE.json')['sha256']:
        raise PermissionError('Matching plan and preflight controls required')
    verify_hashes(root,plan['input_hashes']);verify_hashes(root,plan['source_hashes'])
    candidate=require_frozen_record(root/plan['candidate_path'],expected_hash=plan['candidate_payload_sha256'])
    if candidate['status']!='construction_informed_candidate_on_exposed_data':
        raise PermissionError('Accepted completed candidate required')
    return plan


def parameters():
    with (TABLE/'spectral_parameters.csv').open(newline='',encoding='utf-8') as f:rows=list(csv.DictReader(f))
    if [int(r['point_id']) for r in rows]!=list(range(160)):
        raise VerificationStop('INPUT_OR_FREEZE_BLOCKER','Changed original parameter IDs')
    return rows


def coefficient_values(rows,names):
    coords={n:np.asarray([float(r[n]) for r in rows]) for n in ('xi_minus','xi_plus')}
    output=np.zeros((len(rows),len(names)))
    for a,name in enumerate(names):
        group=MODELS/f'{a:02d}';result=read(group/'result.json')
        if not result['eligible']:raise VerificationStop('INPUT_OR_FREEZE_BLOCKER','Changed eligibility')
        if result['zero']:
            if result['status']!='NUMERICALLY_ZERO_CANDIDATE':raise VerificationStop('INPUT_OR_FREEZE_BLOCKER','Changed zero decision')
        else:
            model=read(group/'model.json');require_domain(coords,model['domain'])
            output[:,a]=predict_factored(model,coords)
    if not np.isfinite(output).all():raise VerificationStop('IMPLEMENTATION_BLOCKED','Nonfinite frozen prediction')
    return output


def response_metrics(point_id,component,half,truth,prediction,cfg):
    error=prediction-truth;rms=float(np.sqrt(np.mean(truth*truth)))
    absolute=float(np.sqrt(np.mean(error*error)))
    relative=float(np.linalg.norm(error)/max(np.linalg.norm(truth),np.finfo(float).tiny))
    normal=rms>cfg['gates']['raw_rms_near_zero']
    passed=bool(np.isfinite(prediction).all() and (relative<=cfg['gates']['relative_l2_max'] if normal
        else absolute<=cfg['gates']['absolute_rms_near_zero_max']))
    return dict(point_id=point_id,component=component,half=half,raw_rms=rms,absolute_rms=absolute,
        relative_l2=relative,maximum_absolute_residual=float(np.max(np.abs(error))),
        signed_residual_mean=float(np.mean(error)),gate_branch='relative' if normal else 'absolute_near_zero',
        threshold=cfg['gates']['relative_l2_max'] if normal else cfg['gates']['absolute_rms_near_zero_max'],
        passed=passed,count=len(truth),residual_sum_squares=float(np.sum(error*error)),
        reference_sum_squares=float(np.sum(truth*truth)))


def prepare():
    if (WORK/'controls.json').exists():raise PermissionError('Reuse completed preflight controls')
    cfg=read(ROOT/'configs'/f'{TASK}.json');inputs=read(WORK/'input_hashes.json')
    verify_hashes(ROOT,inputs)
    candidate=require_frozen_record(ROOT/cfg['candidate_freeze']['canonical_local_path'],expected_hash=cfg['candidate_freeze']['payload_sha256'])
    require_frozen_record(TABLE/'T006_SPECTRAL_DESIGN_FREEZE.json')
    feature=read(TABLE/'feature_reconstruction.json');rows=parameters()
    assert all(r['role']=='reserved_spectral_final_UNEVALUATED' for r in rows[128:])
    plan=dict(task_id=TASK,version='1.0',input_hashes=inputs,
        source_hashes=require_frozen_record(WORK/'SOURCE_FREEZE.json')['hashes'],
        candidate_path=cfg['candidate_freeze']['canonical_local_path'],
        candidate_file_sha256=cfg['candidate_freeze']['file_sha256'],candidate_payload_sha256=cfg['candidate_freeze']['payload_sha256'],
        canonical_order=feature['canonical_order'],feature_metadata=feature,settings=cfg['settings'],
        normalization=cfg['normalization'],gates=cfg['gates'],batches=cfg['test']['batches'],
        original_parameter_rows=rows[128:],geometry_rows=cfg['test']['geometry_rows'],
        half_banks=cfg['test']['half_banks'],raw_components=cfg['test']['raw_components'],
        target_components=cfg['test']['target_components'],domain=candidate['domains'],
        no_refit=True,previously_exposed_reserved_ids=[],information_regime='construction_informed_no_final_answer')
    frozen=freeze_record(WORK/'T008_VERIFICATION_PLAN_FREEZE.json',plan)
    event('verification_plan_frozen',sha256=sha(WORK/'T008_VERIFICATION_PLAN_FREEZE.json'),reserved_predictions=0,reserved_responses=0)
    sys.path.insert(0,str(ROOT/'tests'))
    from test_ulrich_reserved_guard import guard_controls
    checks=guard_controls(WORK/'mock_guard_fixtures',authorize_batch,save,sha,TASK)
    save(WORK/'mock_guard_checks.json',checks)
    print('PASS missing/mutated plan, model, candidate and task-authority guards',flush=True)
    # The one explicitly authorized exposed API/cache control uses no new raw calculation.
    beta=coefficient_values(rows[:1],feature['canonical_order'])[0]
    saved=np.array([arrays(MODELS/f'{a:02d}'/'predictions.npz')['prediction'][0] for a in range(11)])
    np.savez_compressed(WORK/'id0_coefficient_control.npz',prediction=beta,original=saved)
    assert np.allclose(beta,saved,rtol=1e-12,atol=1e-14)
    base=arrays(TABLE/'base_features.npz')
    scale=(float(rows[0]['xi_plus'])-float(rows[0]['xi_minus']))/feature['base_gap']
    primary=rescale_homogeneous(base['richardson_from_T004'],scale,feature['degrees'])
    control=[]
    for half,stage in enumerate(('calibration','validation')):
        path=TABLE/'groups/000'/f'{stage}_raw.npz'
        raw=load_tensor_block(path,point_id=0,allowed_ids=[0],tensor_shapes={k:(32,2,2,2) for k in ('raw','hall','ohmic')},
            expected_local_ids=range(half*32,(half+1)*32),expected_sha256=inputs[str(path.relative_to(ROOT)).replace('\\','/')])
        for name,(a,b,c) in cfg['test']['target_components'].items():
            pred=primary[raw['local_indices'],:,a,b,c]@beta
            control.append(response_metrics(0,name,half,raw['hall'][:,a,b,c],pred,cfg))
    table(WORK/'id0_wiring_control.csv',control)
    if not all(r['passed'] for r in control):
        raise VerificationStop('INPUT_OR_FREEZE_BLOCKER','Exposed ID 0 wiring control failed')
    print('PASS exposed ID 0 wiring control (four blocks; no new physics)',flush=True)
    save(WORK/'controls.json',dict(passed=True,plan_payload_sha256=frozen['sha256'],mock_cases=len(checks),
        exposed_control_blocks=4,reused_schema_tests=read(WORK/'preflight.json')['previous_schema_controls_reused']))
    save(WORK/'exposure_register.json',dict(task_id=TASK,previously_exposed_ids=[],prediction_exposed_ids=[],
        raw_exposed_ids=[],completed_ids=[],closed_ids=list(range(128,160)),raw_scalar_component_attempts=0))
    save(WORK/'metrics.json',dict(task_id=TASK,status='IMPLEMENTING',controls_passed=True,completed_batches=[],
        completed_ids=[],refits=0,symbolic_searches=0,tomography_fits=0,new_geometry_generation=0,
        raw_component_attempts=0,raw_scalar_component_attempts=0,prospective_result_freeze=False))
    return 0


def mark_exposure(kind,ids,**kwargs):
    registry=read(WORK/'exposure_register.json')
    key=kind+'_exposed_ids'
    registry[key]=sorted(set(registry[key])|set(ids))
    registry['closed_ids']=[i for i in range(128,160) if i not in set(registry['prediction_exposed_ids']+registry['raw_exposed_ids'])]
    save(WORK/'exposure_register.json',registry)
    event(kind+'_exposure',point_ids=ids,**kwargs)


def tensor_checks(raw,hall,ohmic,ids,cfg):
    checks=[]
    for j,point_id in enumerate(ids):
        r=raw[j];scale=float(np.max(np.abs(r)));normal=scale>cfg['gates']['raw_rms_near_zero']
        residuals={
            'input_exchange':r-r.swapaxes(-1,-2),
            'raw_equals_hall_plus_ohmic':r-hall[j]-ohmic[j],
            'yxx_projection':hall[j,:,1,0,0]-(2/3)*(r[:,1,0,0]-r[:,0,0,1]),
            'xyy_projection':hall[j,:,0,1,1]-(2/3)*(r[:,0,1,1]-r[:,1,0,1])}
        checks.append(dict(point_id=point_id,check='finite_outputs',absolute=0.,normalized=0.,
            raw_scale=scale,branch='finite',passed=bool(all(np.isfinite(a[j]).all() for a in (raw,hall,ohmic)))))
        for name,value in residuals.items():
            absolute=float(np.max(np.abs(value)));relative=absolute/scale if normal else absolute
            checks.append(dict(point_id=point_id,check=name,absolute=absolute,normalized=relative,raw_scale=scale,
                branch='normalized' if normal else 'absolute_negligible',passed=relative<=cfg['gates']['tensor_relative_tolerance']))
    return checks


def batch(index,cfg,metrics):
    ids=cfg['test']['batches'][index]
    plan=authorize_batch(ROOT,WORK,ids,os.environ.get('QGEOM_TASK_ID'))
    directory=WORK/'batches'/f'{index:02d}';directory.mkdir(parents=True,exist_ok=True)
    if (directory/'COMPLETE.json').exists():
        record=read(directory/'COMPLETE.json');verify_hashes(directory,record['hashes'])
        if not record['passed']:
            raise VerificationStop('PROSPECTIVE_RESPONSE_MISMATCH','Saved batch failed; later batches remain closed')
        if index not in metrics['completed_batches']:
            metrics['completed_batches'].append(index)
            metrics['completed_ids']=sorted(set(metrics['completed_ids'])|set(ids))
            registry=read(WORK/'exposure_register.json');registry['completed_ids']=metrics['completed_ids']
            save(WORK/'exposure_register.json',registry);save(WORK/'metrics.json',metrics)
        return record
    original_rows=parameters();rows=[original_rows[i] for i in ids]
    feature=plan['feature_metadata'];names=feature['canonical_order']
    pred_path=directory/'predictions.npz';pred_freeze=directory/'PREDICTION_FREEZE.json'
    if pred_freeze.exists():
        frozen=require_frozen_record(pred_freeze)
        if frozen['point_ids']!=ids or sha(pred_path)!=frozen['prediction_sha256']:
            raise VerificationStop('INPUT_OR_FREEZE_BLOCKER','Partial prediction freeze mismatch')
        predictions=arrays(pred_path)
    else:
        registry=read(WORK/'exposure_register.json')
        if set(ids)&set(registry['prediction_exposed_ids']):
            raise VerificationStop('IMPLEMENTATION_BLOCKED','Prediction started without a complete freeze; no automatic repetition')
        mark_exposure('prediction',ids)
        beta=coefficient_values(rows,names);base=arrays(TABLE/'base_features.npz')
        primary=[];fine=[]
        for row,coefficients in zip(rows,beta):
            scale=(float(row['xi_plus'])-float(row['xi_minus']))/feature['base_gap']
            p=rescale_homogeneous(base['richardson_from_T004'],scale,feature['degrees'])
            f=rescale_homogeneous(base['fine_h0.0005'],scale,feature['degrees'])
            primary.append(np.stack([p[:, :, a,b,c]@coefficients for a,b,c in cfg['test']['target_components'].values()],axis=-1))
            fine.append(np.stack([f[:, :, a,b,c]@coefficients for a,b,c in cfg['test']['target_components'].values()],axis=-1))
        predictions=dict(point_ids=np.asarray(ids),local_indices=np.arange(64),coefficients=beta,
            components=np.asarray(list(cfg['test']['target_components'])),prediction=np.stack(primary),fine_prediction=np.stack(fine))
        np.savez_compressed(pred_path,**predictions)
        freeze_record(pred_freeze,dict(task_id=TASK,point_ids=ids,local_indices=list(range(64)),coefficients=beta,
            prediction_sha256=sha(pred_path),candidate_file_sha256=plan['candidate_file_sha256'],
            model_hashes={k:v for k,v in plan['input_hashes'].items() if '/channels/' in k},
            verification_plan_sha256=sha(WORK/'T008_VERIFICATION_PLAN_FREEZE.json'),raw_evaluation_started=False))
        event('prediction_frozen',point_ids=ids,prediction_freeze_sha256=sha(pred_freeze))
    # No raw call can precede the immutable prediction file and its freeze.
    frozen=require_frozen_record(pred_freeze)
    if sha(pred_path)!=frozen['prediction_sha256']:raise VerificationStop('INPUT_OR_FREEZE_BLOCKER','Predictions changed before raw evaluation')
    jets=arrays(TABLE/'base_jets.npz');changed=[]
    for row in rows:
        scale=(float(row['xi_plus'])-float(row['xi_minus']))/feature['base_gap']
        changed.append(affine_jets(jets['H0'],jets['J'],jets['Hessian'],center=float(row['center']),
            base_center=feature['base_center'],scale=scale))
    h=np.stack([v['H0'] for v in changed]);first=np.stack([v['J'] for v in changed]);second=np.stack([v['Hessian'] for v in changed])
    observable=NonlinearDCGreenFunction(temperature=cfg['settings']['temperature'],gamma=cfg['settings']['gamma'],
        chemical_potential=cfg['settings']['chemical_potential'],spectral_normalization='unit_integral')
    registry=read(WORK/'exposure_register.json')
    if not set(ids).issubset(registry['raw_exposed_ids']):mark_exposure('raw',ids,prediction_freeze_sha256=sha(pred_freeze))
    raw=np.empty((8,64,2,2,2))
    for a,b,c in cfg['test']['raw_components']:
        label=f'{a}{b}{c}';path=directory/f'component_{label}.npz';done=directory/f'component_{label}.json'
        started=directory/f'component_{label}_STARTED.json'
        if done.exists():
            record=read(done)
            if sha(path)!=record['sha256']:raise VerificationStop('INPUT_OR_FREEZE_BLOCKER','Changed saved raw component')
            value=arrays(path)['value']
        else:
            if started.exists():raise VerificationStop('IMPLEMENTATION_BLOCKED','Ambiguous interrupted raw call: preserve, do not repeat')
            save(started,dict(point_ids=ids,component=[a,b,c],scalar_count=512,prediction_freeze_sha256=sha(pred_freeze)))
            metrics['raw_component_attempts']+=1;metrics['raw_scalar_component_attempts']+=512
            if metrics['raw_scalar_component_attempts']>cfg['test']['maximum_scalar_raw_component_evaluations']:
                raise VerificationStop('IMPLEMENTATION_BLOCKED','Raw-evaluation cap')
            save(WORK/'metrics.json',metrics)
            registry=read(WORK/'exposure_register.json');registry['raw_scalar_component_attempts']=metrics['raw_scalar_component_attempts'];save(WORK/'exposure_register.json',registry)
            event('raw_component_started',point_ids=ids,component=[a,b,c],scalar_count=512)
            value=observable.evaluate(h,first[:,:,a],first[:,:,b],first[:,:,c],second[:,:,b,c])
            np.savez_compressed(path,point_ids=np.asarray(ids),local_indices=np.arange(64),value=value)
            save(done,dict(sha256=sha(path),point_ids=ids,component=[a,b,c],scalar_count=512))
        raw[...,a,b,c]=value;raw[...,a,c,b]=value
    np.savez_compressed(directory/'raw_tensor_before_projection.npz',point_ids=np.asarray(ids),local_indices=np.arange(64),raw=raw)
    if not np.isfinite(raw).all():raise VerificationStop('PROSPECTIVE_RESPONSE_MISMATCH','Nonfinite raw tensor; saved without repair')
    projected=project_quadratic_tensor(raw);hall=projected.hall;ohmic=projected.ohmic
    np.savez_compressed(directory/'raw_reference.npz',point_ids=np.asarray(ids),local_indices=np.arange(64),raw=raw,hall=hall,ohmic=ohmic)
    tensor=tensor_checks(raw,hall,ohmic,ids,cfg);table(directory/'tensor_checks.csv',tensor)
    errors=[];sensitivity=[]
    for j,point_id in enumerate(ids):
        for component_index,(name,(a,b,c)) in enumerate(cfg['test']['target_components'].items()):
            for half,indices in enumerate(cfg['test']['half_banks']):
                truth=hall[j,indices,a,b,c];pred=predictions['prediction'][j,indices,component_index]
                errors.append(response_metrics(point_id,name,half,truth,pred,cfg))
                delta=predictions['fine_prediction'][j,indices,component_index]-pred
                sensitivity.append(dict(point_id=point_id,component=name,half=half,
                    rms=float(np.sqrt(np.mean(delta*delta))),maximum_absolute=float(np.max(np.abs(delta))),
                    signed_mean=float(np.mean(delta)),relative_to_raw=float(np.linalg.norm(delta)/max(np.linalg.norm(truth),np.finfo(float).tiny))))
    table(directory/'response_errors.csv',errors);table(directory/'geometry_sensitivity.csv',sensitivity)
    passed=all(r['passed'] for r in errors+tensor)
    files=['predictions.npz','PREDICTION_FREEZE.json','raw_reference.npz','response_errors.csv','tensor_checks.csv','geometry_sensitivity.csv']
    result=dict(point_ids=ids,passed=passed,hashes={n:sha(directory/n) for n in files},
        maximum_response_relative_l2=max(r['relative_l2'] for r in errors))
    save(directory/'COMPLETE.json',result)
    registry=read(WORK/'exposure_register.json');registry['completed_ids']=sorted(set(registry['completed_ids'])|set(ids));save(WORK/'exposure_register.json',registry)
    event('batch_compared',point_ids=ids,passed=passed,block_count=len(errors),completion_sha256=sha(directory/'COMPLETE.json'))
    metrics['completed_batches'].append(index);metrics['completed_ids']=registry['completed_ids'];save(WORK/'metrics.json',metrics)
    print('BATCH',index,ids[0],ids[-1],'PASS' if passed else 'FAILED',result['maximum_response_relative_l2'],flush=True)
    if not passed:raise VerificationStop('PROSPECTIVE_RESPONSE_MISMATCH','Primary/tensor gate failed; later batches remain closed')
    return result


def collect_metrics(metrics,cfg):
    records={name:[] for name in ('response_errors.csv','tensor_checks.csv','geometry_sensitivity.csv')}
    for index in metrics['completed_batches']:
        for name in records:
            with (WORK/'batches'/f'{index:02d}'/name).open(newline='',encoding='utf-8') as f:records[name].extend(csv.DictReader(f))
    for name,rows in records.items():
        if rows:table(WORK/name,rows)
    errors=records['response_errors.csv']
    if errors:
        squares=sum(float(r['residual_sum_squares']) for r in errors)
        references=sum(float(r['reference_sum_squares']) for r in errors)
        count=sum(int(r['count']) for r in errors)
        metrics.update(response_blocks=len(errors),target_values=count,
            blocks_passed=sum(r['passed']=='True' for r in errors),
            aggregate_absolute_rms=float(np.sqrt(squares/count)),
            aggregate_relative_l2=float(np.sqrt(squares/max(references,np.finfo(float).tiny))),
            maximum_relative_l2=max(float(r['relative_l2']) for r in errors),
            maximum_absolute_rms=max(float(r['absolute_rms']) for r in errors),
            maximum_absolute_residual=max(float(r['maximum_absolute_residual']) for r in errors),
            maximum_tensor_normalized=max(float(r['normalized']) for r in records['tensor_checks.csv']),
            maximum_geometry_sensitivity_rms=max(float(r['rms']) for r in records['geometry_sensitivity.csv']))
    save(WORK/'metrics.json',metrics)


def verify(seconds):
    cfg=read(ROOT/'configs'/f'{TASK}.json');metrics=read(WORK/'metrics.json')
    if metrics['status']!='IMPLEMENTING':raise PermissionError('Completed/stopped verification: reuse evidence')
    deadline=time.perf_counter()+seconds
    for index in range(4):
        if index in metrics['completed_batches']:
            batch(index,cfg,metrics)
            continue
        if deadline-time.perf_counter()<1.5:
            collect_metrics(metrics,cfg);event('budget_checkpoint',completed_ids=metrics['completed_ids']);print('CHECKPOINT',flush=True);return 0
        batch(index,cfg,metrics)
    collect_metrics(metrics,cfg)
    assert metrics['response_blocks']==metrics['blocks_passed']==128 and metrics['target_values']==4096
    assert metrics['raw_scalar_component_attempts']==12288
    plan=authorize_batch(ROOT,WORK,cfg['test']['batches'][0],os.environ.get('QGEOM_TASK_ID'))
    freeze_record(WORK/'T008_PROSPECTIVE_RESULT_FREEZE.json',dict(task_id=TASK,status='PROSPECTIVE_SPECTRAL_PASS',
        unchanged_candidate_file_sha256=plan['candidate_file_sha256'],unchanged_candidate_payload_sha256=plan['candidate_payload_sha256'],
        verification_plan_sha256=sha(WORK/'T008_VERIFICATION_PLAN_FREEZE.json'),
        completed_ids=list(range(128,160)),batch_completion_hashes={str(i):sha(WORK/'batches'/f'{i:02d}'/'COMPLETE.json') for i in range(4)},
        prediction_freeze_hashes={str(i):sha(WORK/'batches'/f'{i:02d}'/'PREDICTION_FREEZE.json') for i in range(4)},
        raw_reference_hashes={str(i):sha(WORK/'batches'/f'{i:02d}'/'raw_reference.npz') for i in range(4)},
        response_metrics_sha256=sha(WORK/'response_errors.csv'),tensor_checks_sha256=sha(WORK/'tensor_checks.csv'),
        geometry_sensitivity_sha256=sha(WORK/'geometry_sensitivity.csv'),input_hashes=plan['input_hashes'],
        scope='New spectra, fixed T/Gamma, original domain, existing 64-jet geometry bank',
        refits=0,new_geometry_family=False,analytical_identity=False,normalization_resolved=False,next_task_authorized=False))
    metrics.update(status='PROSPECTIVE_SPECTRAL_PASS',prospective_result_freeze=True)
    save(WORK/'metrics.json',metrics);save(WORK/'input_hashes_after.json',verify_hashes(ROOT,plan['input_hashes']))
    event('prospective_result_frozen',sha256=sha(WORK/'T008_PROSPECTIVE_RESULT_FREEZE.json'))
    print(json.dumps(metrics,indent=2),flush=True);return 0


def main():
    if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
        raise PermissionError('Use the accounted T008 runner')
    if (WORK/'STOP.json').exists():raise PermissionError('Preserve STOP; no automatic retry')
    freeze_record(WORK/'SOURCE_FREEZE.json',dict(task_id=TASK,hashes={n:sha(ROOT/n) for n in SOURCE_PATHS}))
    stream=io.StringIO()
    with redirect_stdout(stream):np.show_config()
    save(Path(os.environ['QGEOM_OUTPUT_DIR'])/'versions.json',dict(executable=sys.executable,python=sys.version,numpy=np.__version__,
        scipy=scipy.__version__,platform=platform.platform(),numpy_config=stream.getvalue()))
    try:
        if sys.argv[1:]==['prepare']:return prepare()
        if len(sys.argv)==3 and sys.argv[1]=='verify':return verify(float(sys.argv[2]))
        raise ValueError('Expected prepare or verify SECONDS')
    except Exception as exc:
        status=exc.status if isinstance(exc,VerificationStop) else 'IMPLEMENTATION_BLOCKED'
        stop=dict(status=status,error=repr(exc),traceback=traceback.format_exc())
        save(WORK/'STOP.json',stop)
        if (WORK/'metrics.json').exists():
            metrics=read(WORK/'metrics.json');metrics.update(status=status,failure=stop)
            collect_metrics(metrics,read(ROOT/'configs'/f'{TASK}.json'))
        print(stop['traceback'],flush=True);return 1


if __name__=='__main__':raise SystemExit(main())
