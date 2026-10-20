"""Replay immutable candidates against per-group tensors, with no fitting path."""
import csv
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
from qgeom.discovery.factored_reconstruction import predict_factored
from qgeom.observables.tensor_projection import project_quadratic_tensor
from qgeom.results.tensor_cache import (
    load_tensor_block, verify_hashes, require_allowed_id, freeze_if_valid)
from qgeom.validation.freeze import freeze_record, require_frozen_record
from qgeom.validation.provenance import jsonable
from qgeom.validation.symbolic_validation import coefficient_metrics, require_domain

ROOT=Path(__file__).resolve().parents[4]
TASK='ULRICH_NLHE_T007S_CACHE_REPAIR'
WORK=ROOT/'workflow/work'/TASK
OLD=ROOT/'workflow/outbox/ULRICH_NLHE_T007S'
TABLE=ROOT/'workflow/outbox/ULRICH_NLHE_T006'
SOURCE_PATHS=[
    'src/qgeom/results/tensor_cache.py',
    'src/qgeom/benchmarks/ulrich_nlhe/cache_repair_run.py',
    'tests/test_ulrich_cache_repair.py','scripts/run_framework_checks.py',
    'src/qgeom/discovery/factored_reconstruction.py',
    'src/qgeom/observables/tensor_projection.py',
    'src/qgeom/validation/freeze.py','src/qgeom/validation/provenance.py',
    'src/qgeom/validation/symbolic_validation.py',f'configs/{TASK}.json']


def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def save(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(jsonable(value),indent=2,allow_nan=False)+'\n',encoding='utf-8')
def table(path,rows):
    with Path(path).open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


class ReplayStop(RuntimeError):
    def __init__(self,status,reason):
        super().__init__(reason);self.status=status


def checked_inputs():
    frozen=require_frozen_record(WORK/'INPUT_MODEL_FREEZE.json')
    verify_hashes(ROOT,frozen['hashes'])
    verify_hashes(ROOT,require_frozen_record(WORK/'REPLAY_SOURCE_FREEZE.json')['hashes'])
    return frozen


def controls():
    if (WORK/'controls.json').exists():raise PermissionError('Controls already attempted; inspect saved evidence')
    identities=read(ROOT/'configs'/f'{TASK}.json')
    assert identities['original_exposed_ids']==list(range(128))
    for point_id in identities['original_exposed_ids']:require_allowed_id(point_id,range(128))
    hashes=read(WORK/'input_hashes.json')
    verify_hashes(ROOT,hashes)
    freeze_record(WORK/'INPUT_MODEL_FREEZE.json',dict(task_id=TASK,hashes=hashes,
        supplied_config_sha256=sha(ROOT/'configs'/f'{TASK}.json'),
        source_return_sha256=identities['source_return_sha256'],
        t006_archive_sha256=identities['t006_archive_sha256'],
        exposed_ids=list(range(128)),reserved_closed_ids=list(range(128,160)),
        raw_cache_identities=identities['raw_cache_identities'],replay_started=False))
    sys.path.insert(0,str(ROOT/'tests'))
    from test_ulrich_cache_repair import run_controls
    result=dict(passed=False,checks=[])
    def record(name,passed):
        result['checks'].append(dict(name=name,passed=passed))
        save(WORK/'controls_progress.json',result)
        print('PASS',name,flush=True)
    try:run_controls(WORK/'synthetic_cache_fixtures',record)
    except Exception:
        result['traceback']=traceback.format_exc();save(WORK/'controls.json',result);raise
    result['passed']=True;save(WORK/'controls.json',result)
    save(WORK/'metrics.json',dict(task_id=TASK,status='IMPLEMENTING',controls_passed=len(result['checks']),
        refits=0,searches=0,new_physical_evaluations=0,reserved_evaluations=0,replay_started=False))
    return 0


def replay():
    frozen=checked_inputs()
    if not read(WORK/'controls.json')['passed']:raise PermissionError('Cache controls must pass before replay')
    metrics=read(WORK/'metrics.json')
    if metrics['replay_started']:raise PermissionError('Replay already attempted; preserve and reuse saved results')
    cfg=read(ROOT/'configs'/f'{TASK}.json')
    ids=cfg['original_exposed_ids']
    for point_id in ids:require_allowed_id(point_id,range(128))
    if ids!=list(range(128)):raise ReplayStop('INPUT_PROVENANCE_BLOCKER','Unexpected exposed ID list')
    metrics['replay_started']=True;save(WORK/'metrics.json',metrics)
    # All identities/IDs above are checked before opening any numerical array.
    with (TABLE/'coefficient_table.csv').open(newline='',encoding='utf-8') as f:rows=list(csv.DictReader(f))
    if [int(r['point_id']) for r in rows]!=ids:raise ReplayStop('INPUT_PROVENANCE_BLOCKER','Coefficient table ID order')
    for i,row in enumerate(rows):
        role='future_function_training' if i<96 else 'future_function_development'
        if row['role']!=role:raise ReplayStop('INPUT_PROVENANCE_BLOCKER','Changed exposed split role')
    coordinates={n:np.asarray([float(r[n]) for r in rows]) for n in ('xi_minus','xi_plus')}
    metadata=read(TABLE/'feature_reconstruction.json')
    names=metadata['canonical_order']
    if len(names)!=11:raise ReplayStop('INPUT_PROVENANCE_BLOCKER','Changed canonical channel count')
    stable=np.empty((128,11));saved=np.empty_like(stable);candidate_checks=[]
    domains={}
    for a,name in enumerate(names):
        group=OLD/'channels'/f'{a:02d}';result=read(group/'result.json')
        if result.get('eligible') is not True:raise ReplayStop('INPUT_PROVENANCE_BLOCKER','Original channel is not eligible')
        with np.load(group/'predictions.npz',allow_pickle=False) as z:
            if not np.array_equal(z['point_ids'],ids) or z['prediction'].shape!=(128,):
                raise ReplayStop('INPUT_PROVENANCE_BLOCKER','Saved prediction schema')
            saved[:,a]=z['prediction']
        if result['zero']:
            if result['status']!='NUMERICALLY_ZERO_CANDIDATE':raise ReplayStop('INPUT_PROVENANCE_BLOCKER','Unfrozen zero decision')
            stable[:,a]=0.
            absolute=float(np.max(np.abs(stable[:,a]-saved[:,a])))
            check=dict(channel=name,zero=True,relative_l2=None,maximum_absolute=absolute,passed=absolute<=1e-14)
        else:
            model=read(group/'model.json')
            require_domain(coordinates,model['domain']);domains[name]=model['domain']
            stable[:,a]=predict_factored(model,coordinates)
            error=coefficient_metrics(stable[:,a],saved[:,a],model['train_rms'])
            check=dict(channel=name,zero=False,relative_l2=error['relative_l2'],
                maximum_absolute=float(np.max(np.abs(stable[:,a]-saved[:,a]))),
                passed=error['finite'] and error['relative_l2']<=1e-12)
        candidate_checks.append(check);save(WORK/'candidate_replay_checks.json',candidate_checks)
        if not check['passed']:raise ReplayStop('RESPONSE_MISMATCH','Frozen candidate differs from saved prediction: '+name)
    np.savez_compressed(WORK/'candidate_replay.npz',point_ids=np.asarray(ids),prediction=stable,original_prediction=saved)
    with np.load(TABLE/'base_features.npz',allow_pickle=False) as z:
        base={k:z[k] for k in ('richardson_from_T004','fine_h0.0005','coarse_h0.001')}
    for key,value in base.items():
        if value.shape!=(64,11,2,2,2) or value.dtype!=np.dtype('float64') or not np.isfinite(value).all():
            raise ReplayStop('INPUT_PROVENANCE_BLOCKER','Base feature schema: '+key)
    degrees=np.asarray(metadata['degrees']);base_gap=float(metadata['base_gap'])
    if degrees.shape!=(11,) or base_gap<=0:raise ReplayStop('INPUT_PROVENANCE_BLOCKER','Affine metadata')
    hashes={(r['point_id'],r['stage']):r for r in frozen['raw_cache_identities']}
    stages=('calibration','validation');components=(('yxx',(1,0,0)),('xyy',(0,1,1)))
    prediction=np.empty((128,2,2,32));reference=np.empty_like(prediction);fine_prediction=np.empty_like(prediction)
    local_ids=np.empty((128,2,32),dtype=int);checks=[];sensitivity=[];projection_checks=[];schema_checks=[]
    for point_id in ids:
        scale=(coordinates['xi_plus'][point_id]-coordinates['xi_minus'][point_id])/base_gap
        weights=scale**degrees
        for stage_index,stage in enumerate(stages):
            expected=list(range(0,32)) if stage=='calibration' else list(range(32,64))
            identity=hashes[(point_id,stage)]
            block=load_tensor_block(ROOT/identity['path'],point_id=point_id,allowed_ids=range(128),
                tensor_shapes={k:(32,2,2,2) for k in ('raw','hall','ohmic')},
                expected_local_ids=expected,expected_sha256=identity['sha256'])
            local=block['local_indices'];local_ids[point_id,stage_index]=local
            schema_checks.append(dict(point_id=point_id,stage=stage,local_indices=local.tolist(),
                storage_local_indices=block['storage_local_indices'].tolist(),row_permutation=block['row_permutation'].tolist(),passed=True))
            projected=project_quadratic_tensor(block['raw'])
            for key,computed in [('hall',projected.hall),('ohmic',projected.ohmic)]:
                err=computed-block[key]
                passed=bool(np.allclose(computed,block[key],rtol=1e-12,atol=1e-12))
                projection_checks.append(dict(point_id=point_id,stage=stage,part=key,
                    maximum_absolute=float(np.max(np.abs(err))),passed=passed,rtol=1e-12,atol=1e-12))
                if not passed:
                    save(WORK/'projection_checks.json',projection_checks)
                    raise ReplayStop('INPUT_PROVENANCE_BLOCKER','Saved raw/projection inconsistency')
            for component_index,(name,(a,b,c)) in enumerate(components):
                primary=(base['richardson_from_T004'][local,:,a,b,c]*weights)@stable[point_id]
                fine=(base['fine_h0.0005'][local,:,a,b,c]*weights)@stable[point_id]
                truth=block['hall'][:,a,b,c];err=primary-truth;delta=fine-primary
                rms=float(np.sqrt(np.mean(truth*truth)));absolute=float(np.sqrt(np.mean(err*err)))
                relative=float(np.linalg.norm(err)/max(np.linalg.norm(truth),np.finfo(float).tiny))
                branch='relative' if rms>1e-10 else 'absolute_near_zero'
                passed=bool(np.isfinite(primary).all() and (relative<=1e-8 if rms>1e-10 else absolute<=1e-12))
                row=dict(point_id=point_id,spectral_role='TRAIN' if point_id<96 else 'EXPOSED_DEVELOPMENT',
                    stage=stage,component=name,raw_rms=rms,absolute_rms=absolute,relative_l2=relative,
                    maximum_absolute_residual=float(np.max(np.abs(err))),signed_residual_mean=float(np.mean(err)),
                    gate=branch,threshold=1e-8 if rms>1e-10 else 1e-12,passed=passed)
                checks.append(row)
                sensitivity.append(dict(point_id=point_id,stage=stage,component=name,
                    fine_minus_richardson_rms=float(np.sqrt(np.mean(delta*delta))),
                    fine_minus_richardson_maximum=float(np.max(np.abs(delta))),
                    fine_minus_richardson_signed_mean=float(np.mean(delta)),
                    relative_to_raw_norm=float(np.linalg.norm(delta)/max(np.linalg.norm(truth),np.finfo(float).tiny))))
                prediction[point_id,stage_index,component_index]=primary
                reference[point_id,stage_index,component_index]=truth
                fine_prediction[point_id,stage_index,component_index]=fine
                with (WORK/'response_progress.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(row)+'\n')
    table(WORK/'exposed_response_closure.csv',checks)
    table(WORK/'geometry_sensitivity.csv',sensitivity)
    save(WORK/'projection_checks.json',projection_checks);save(WORK/'cache_schema_checks.json',schema_checks)
    np.savez_compressed(WORK/'response_predictions.npz',point_ids=np.asarray(ids),local_indices=local_ids,
        stages=np.asarray(stages),components=np.asarray([c[0] for c in components]),
        prediction=prediction,reference=reference,fine_prediction=fine_prediction)
    after=verify_hashes(ROOT,frozen['hashes']);save(WORK/'input_hashes_after.json',after)
    verify_hashes(ROOT,require_frozen_record(WORK/'REPLAY_SOURCE_FREEZE.json')['hashes'])
    all_passed=len(checks)==512 and all(r['passed'] for r in checks) and all(r['passed'] for r in candidate_checks)
    status='CANDIDATE_FROZEN_ON_EXPOSED_DATA' if all_passed else 'RESPONSE_MISMATCH'
    declaration=read(OLD/'RAW_CONSTRUCTION_DECLARATION.json')
    if all_passed:
        freeze_if_valid(WORK/'STRUCTURED_CANDIDATE_FREEZE.json',dict(
            task_id=TASK,status='construction_informed_candidate_on_exposed_data',
            input_model_freeze_sha256=sha(WORK/'INPUT_MODEL_FREEZE.json'),
            input_hashes=frozen['hashes'],raw_cache_identities=frozen['raw_cache_identities'],
            source_return_sha256=frozen['source_return_sha256'],t006_archive_sha256=frozen['t006_archive_sha256'],
            raw_declaration_sha256=sha(OLD/'RAW_CONSTRUCTION_DECLARATION.json'),
            factor_freeze_sha256=sha(OLD/'SPECTRAL_FACTOR_FREEZE.json'),search_freeze_sha256=sha(OLD/'SEARCH_SCHEDULE_FREEZE.json'),
            original_source_freeze_sha256=sha(OLD/'SOURCE_FREEZE.json'),
            replay_source_freeze_sha256=sha(WORK/'REPLAY_SOURCE_FREEZE.json'),
            replay_source_hashes=require_frozen_record(WORK/'REPLAY_SOURCE_FREEZE.json')['hashes'],
            canonical_order=names,affine_metadata=metadata,domains=domains,settings=declaration['settings'],
            normalization=declaration['metadata']['normalization_status'],
            response_check_sha256=sha(WORK/'exposed_response_closure.csv'),
            candidate_check_sha256=sha(WORK/'candidate_replay_checks.json'),
            prediction_sha256=sha(WORK/'response_predictions.npz'),
            geometry_sensitivity_sha256=sha(WORK/'geometry_sensitivity.csv'),
            reserved_ids_closed=list(range(128,160)),new_physical_evaluations=0,
            prospective=False,analytically_verified=False,exact_constants=False),
            checks_passed=all_passed,root=ROOT,input_hashes=frozen['hashes'])
    metrics.update(status=status,response_blocks=len(checks),response_values=int(prediction.size),
        response_blocks_passed=sum(r['passed'] for r in checks),raw_files_loaded=len(schema_checks),
        maximum_response_relative_l2=max(r['relative_l2'] for r in checks),
        maximum_response_absolute_rms=max(r['absolute_rms'] for r in checks),
        maximum_response_absolute_residual=max(r['maximum_absolute_residual'] for r in checks),
        maximum_candidate_replay_relative_l2=max(r['relative_l2'] for r in candidate_checks if not r['zero']),
        maximum_zero_replay_absolute=max(r['maximum_absolute'] for r in candidate_checks if r['zero']),
        maximum_projection_absolute=max(r['maximum_absolute'] for r in projection_checks),
        maximum_fine_richardson_sensitivity_rms=max(r['fine_minus_richardson_rms'] for r in sensitivity),
        all_input_hashes_unchanged=True,candidate_freeze_created=all_passed,repairs_used=0)
    save(WORK/'metrics.json',metrics)
    print(json.dumps(metrics,indent=2),flush=True)
    return 0


def main():
    if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
        raise PermissionError('Use the separate accounted cache-repair task')
    if (WORK/'STOP.json').exists():raise PermissionError('Stopped repair: preserve evidence')
    freeze_record(WORK/'REPLAY_SOURCE_FREEZE.json',dict(task_id=TASK,hashes={p:sha(ROOT/p) for p in SOURCE_PATHS}))
    stream=io.StringIO()
    with redirect_stdout(stream):np.show_config()
    save(Path(os.environ['QGEOM_OUTPUT_DIR'])/'versions.json',dict(executable=sys.executable,python=sys.version,
        numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),numpy_config=stream.getvalue()))
    try:
        if sys.argv[1:]==['controls']:return controls()
        if sys.argv[1:]==['replay']:return replay()
        raise ValueError('Expected controls or replay')
    except Exception as exc:
        status=exc.status if isinstance(exc,ReplayStop) else 'IMPLEMENTATION_BLOCKED'
        record=dict(status=status,error=repr(exc),traceback=traceback.format_exc())
        save(WORK/'STOP.json',record)
        if (WORK/'metrics.json').exists():
            metrics=read(WORK/'metrics.json');metrics.update(status=status,failure=record);save(WORK/'metrics.json',metrics)
        print(record['traceback'],flush=True);return 1


if __name__=='__main__':raise SystemExit(main())
