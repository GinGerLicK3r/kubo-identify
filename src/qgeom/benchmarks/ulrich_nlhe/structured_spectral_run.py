"""Bounded construction adapter. Existing exposed caches only; no physics path."""
import gzip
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
from qgeom.discovery.spectral_factors import compile_spectral_factors, denominator_schedule
from qgeom.discovery.factored_reconstruction import (fit_factored,predict_factored,factor_screen,
    raw_expression,FactoredSolveRejected,fail_fast)
from qgeom.validation.freeze import freeze_record, require_frozen_record
from qgeom.validation.provenance import jsonable
from qgeom.validation.symbolic_validation import coefficient_metrics,numerical_zero_proposal,normalized_contribution

ROOT=Path(__file__).resolve().parents[4]
TASK='ULRICH_NLHE_T007S_STRUCTURED_SPECTRAL'
WORK=ROOT/'workflow/work'/TASK
OLD=ROOT/'workflow/outbox/ULRICH_NLHE_T007'
TABLE=ROOT/'workflow/outbox/ULRICH_NLHE_T006'


def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def save(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(jsonable(value),indent=2,allow_nan=False)+'\n',encoding='utf-8')
def coordinates(x,names=('xi_minus','xi_plus')):return {n:x[:,j] for j,n in enumerate(names)}


def allowed_ids(ids):
    ids=list(ids)
    if any(type(i) is not int or not 0<=i<128 for i in ids):
        raise PermissionError('Reserved or invalid spectral ID: no I/O or prediction')
    return ids


def load_exposed(work,ids):
    ids=allowed_ids(ids)  # Must precede all file I/O, including freezes.
    require_frozen_record(work/'SPECTRAL_FACTOR_FREEZE.json')
    require_frozen_record(work/'SEARCH_SCHEDULE_FREEZE.json')
    if not read(work/'controls.json')['passed']:
        raise PermissionError('Mandatory controls have not passed')
    with np.load(OLD/'exposed_table.npz',allow_pickle=False) as z:
        if z['point_ids'].tolist()!=list(range(128)):
            raise PermissionError('Unexpected exposed table IDs')
        return {k:z[k][ids] for k in z.files}


def prepare():
    if (WORK/'controls.json').exists():
        raise PermissionError('Reuse completed controls; no repeated execution')
    cfg=read(ROOT/'configs'/f'{TASK}.json')
    graph=read(WORK/'RAW_CONSTRUCTION_DECLARATION.json')
    feature=read(TABLE/'feature_reconstruction.json')
    rank=read(TABLE/'groups/000/rank_conditioning.json')
    assert feature['degrees']==cfg['affine_basis']['degrees'] and feature['base_gap']==3.5
    assert all(r['rank']==11 and r['passed'] for r in rank)
    certificate=dict(positive_affine_scale=True,fixed_full_rank_base=True,
        unregularized_column_scaled_lstsq=True,degrees=feature['degrees'],base_gap=3.5,
        scale_factor=dict(kind='linear',coefficients=dict(xi_minus=-1.,xi_plus=1.),constant=0.,
            nonvanishing='1.5 <= xi_plus-xi_minus <= 4.5'),
        sources={'feature_reconstruction':sha(TABLE/'feature_reconstruction.json'),
            'cached_rank_gate':sha(TABLE/'groups/000/rank_conditioning.json'),
            'affine':sha(ROOT/'src/qgeom/core/affine.py'),
            'coefficient_map':sha(ROOT/'src/qgeom/discovery/tomography.py'),
            'scaling_and_unscaling':sha(ROOT/'src/qgeom/benchmarks/ulrich_nlhe/spectral_table_run.py')})
    metadata=compile_spectral_factors(graph,certificate)
    freeze_record(WORK/'SPECTRAL_FACTOR_FREEZE.json',metadata)
    if metadata['status']!='METADATA_READY':
        save(WORK/'STOP.json',dict(status='COEFFICIENT_ENVELOPE_UNPROVEN',physical_fits=0));return 0
    schedule=denominator_schedule(metadata,cfg['search'])
    freeze_record(WORK/'SEARCH_SCHEDULE_FREEZE.json',schedule)
    if schedule['status']=='FACTOR_FAMILY_TOO_LARGE':
        save(WORK/'STOP.json',dict(status=schedule['status'],physical_fits=0));return 0
    # Exact synthetic arrays saved and frozen before executing any control.
    rng=np.random.default_rng(7319)
    def hermitian(shape):
        a=rng.normal(size=shape)+1j*rng.normal(size=shape)
        return (a+a.swapaxes(-1,-2).conj())/2
    h=hermitian((3,2,2));j=hermitian((3,2,2,2));k=hermitian((3,2,2,2,2));k=(k+k.swapaxes(1,2))/2
    np.savez_compressed(WORK/'synthetic_matrices.npz',H=h,J=j,K=k)
    x=rng.uniform([-.8,1.5],[.8,2.5],size=(96,2));z=rng.uniform([-.8,1.5],[.8,2.5],size=(51,2))
    arrays=dict(train=x,evaluation=z)
    for name,c in [('train',x),('evaluation',z)]:
        u,v=c.T
        arrays['repeated_positive_'+name]=(u-.2*v)/((u-.3)**2+.7**2)**5
        arrays['excluded_gap_'+name]=(1+u*v)/(v-u)**2
    np.savez_compressed(WORK/'synthetic_functions.npz',**arrays)
    freeze_record(WORK/'SYNTHETIC_CONTROLS_FREEZE.json',dict(spec=read(WORK/'SYNTHETIC_CONTROL_SPEC.json'),
        arrays={n:sha(WORK/n) for n in ('synthetic_matrices.npz','synthetic_functions.npz')},
        target_data_loaded=False,random_stream='7319; matrices first, then train and distinct evaluation coordinates'))
    sys.path.insert(0,str(ROOT/'tests'))
    import test_spectral_ir as ir
    import test_factored_reconstruction as fitting
    context=dict(work=WORK,graph=graph,certificate=certificate,metadata=metadata,save=lambda name,v:save(WORK/name,v))
    controls=[ir.raw_correspondence,ir.pole_ledger,ir.affine_certificate,fitting.recovery,
              fitting.weighting,fitting.serialization,ir.exposure_and_failure,ir.unsupported_family]
    result=dict(passed=False,completed=[],physical_targets_loaded=False)
    def run(control):
        name=control.__name__
        try:
            evidence=control(context)
            save(WORK/'controls'/f'{name}.json',evidence)
            result['completed'].append(dict(control=name,passed=True));save(WORK/'controls_progress.json',result)
            print('PASS',name,flush=True);return True
        except Exception as exc:
            result['completed'].append(dict(control=name,passed=False,error=repr(exc),traceback=traceback.format_exc()))
            save(WORK/'controls.json',result);raise
    fail_fast([lambda c=c:run(c) for c in controls],lambda:None)
    result['passed']=True;save(WORK/'controls.json',result)
    save(WORK/'metrics.json',dict(task_id=TASK,status='IMPLEMENTING',phase_A='PASSED',phase_B='PASSED',phase_C='NOT_STARTED',phase_D='NOT_STARTED',
        completed_tiers=[],physical_fits=0,subset_fits=0,channels={},new_physics_evaluations=0,
        reserved_targets_loaded=0,reserved_predictions=0,synthetic_matrix_fixtures=3,mandatory_controls_passed=len(controls)))
    print('METADATA_AND_CONTROLS_READY',len(schedule['candidates']),flush=True)
    return 0


def save_candidate(path,record):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(gzip.compress(json.dumps(jsonable(record),separators=(',',':'),allow_nan=False).encode(),compresslevel=4))


def read_candidate(path):return json.loads(gzip.decompress(path.read_bytes()))


def finalize(a,selection,data,screen,domain,m):
    model=selection['model'];group=WORK/'channels'/f'{a:02d}'
    result=dict(id=selection['id'],status='CANDIDATE_NEEDS_MORE_INDEPENDENT_DATA',eligible=False,zero=False,
                parameters=model['diagnostics']['parameter_count'],selection=selection['metrics'])
    freeze_record(group/'NUMERIC_SELECTION.json',dict(id=selection['id'],model=model,
        selection_rule='First eligible complete tier; parameter count, exposed development error, condition, ID'))
    if result['parameters']>72:
        save(group/'result.json',result);return result
    subset_predictions=[];subset_records=[]
    for lo,hi in [(0,80),(16,96)]:
        path=group/f'subset_{lo}_{hi-1}.json'
        if path.exists():record=read(path)
        else:
            m['subset_fits']+=1
            try:
                fit=fit_factored(coordinates(data['x'][lo:hi]),data['beta'][lo:hi,a],model['factors'],model['exponents'],model['p'],domain=domain)
                prediction=predict_factored(fit,screen)
                record=dict(model=fit,prediction=prediction,screen=factor_screen(fit,screen),passed=True,ids=[lo,hi-1])
            except FactoredSolveRejected as exc:record=dict(passed=False,rejection=exc.diagnostics,ids=[lo,hi-1])
            save(path,record)
        subset_records.append(record)
        if record['passed']:subset_predictions.append(np.asarray(record['prediction']))
    stability=dict(performed=True,passed=False,overlapping=True,subsets=[[0,79],[16,95]])
    if len(subset_predictions)==2:
        p,q=subset_predictions;reference=predict_factored(model,screen)
        pair=float(np.linalg.norm(p-q)/max(np.linalg.norm(reference),np.finfo(float).tiny))
        versus=[float(np.linalg.norm(s-reference)/max(np.linalg.norm(reference),np.finfo(float).tiny)) for s in subset_predictions]
        stability.update(relative_agreement=pair,versus_full_train=versus,
            passed=pair<=1e-6 and all(r['screen']['passed'] for r in subset_records))
    save(group/'subset_stability.json',stability)
    result['stability']=stability
    if not stability['passed']:
        result['status']='UNSTABLE_CANDIDATE';save(group/'result.json',result);return result
    expression=raw_expression(model);errors={}
    for name,c in [('train',coordinates(data['x'][:96])),('development',coordinates(data['x'][96:])),('domain_screen',screen)]:
        stable=predict_factored(model,c);converted=expression.evaluate(c)
        errors[name]=float(np.linalg.norm(converted-stable)/max(np.linalg.norm(stable),np.finfo(float).tiny))
    conversion_passed=all(np.isfinite(v) and v<=1e-10 for v in errors.values())
    save(group/'raw_expression.json',dict(expression=expression.to_spec(),errors=errors,passed=conversion_passed,
        policy='No constant recognition; stable representation retained even if conversion unresolved'))
    result.update(status='STABLE_CANDIDATE' if conversion_passed else 'RAW_CONVERSION_UNRESOLVED',eligible=True,conversion_passed=conversion_passed,
        stable_model_path=f'channels/{a:02d}/model.json')
    save(group/'model.json',model)
    np.savez_compressed(group/'predictions.npz',point_ids=np.arange(128),prediction=predict_factored(model,coordinates(data['x'])))
    save(group/'result.json',result);return result


def search(seconds):
    deadline=time.perf_counter()+seconds
    cfg=read(ROOT/'configs'/f'{TASK}.json');m=read(WORK/'metrics.json')
    if m['status']!='IMPLEMENTING':raise PermissionError('Search closed; reuse results')
    metadata=require_frozen_record(WORK/'SPECTRAL_FACTOR_FREEZE.json')
    schedule=require_frozen_record(WORK/'SEARCH_SCHEDULE_FREEZE.json')
    domain=read(OLD/'PLAN.json')['domain_conditions']
    data=load_exposed(WORK,range(128));train=coordinates(data['x'][:96]);dev=coordinates(data['x'][96:])
    with np.load(OLD/'domain_probes.npz',allow_pickle=False) as z:screen=coordinates(z['coordinates'])
    m['phase_C']='RUNNING';save(WORK/'metrics.json',m)
    for a,name in enumerate(cfg['canonical_order']):
        group=WORK/'channels'/f'{a:02d}';key=str(a);group.mkdir(parents=True,exist_ok=True)
        if (group/'zero_check.json').exists():continue
        proposal=numerical_zero_proposal(data['beta'][:96,a],data['subset_beta'][:96,0,a]-data['subset_beta'][:96,1,a],data['d'][:96,a],data['b'][:96])
        freeze_record(group/'ZERO_TRAIN_FREEZE.json',dict(proposal=proposal,train_ids=[0,95]))
        development=normalized_contribution(data['beta'][96:,a],data['d'][96:,a],data['b'][96:]) if proposal['eligible'] else None
        passed=proposal['eligible'] and development<=1e-9
        save(group/'zero_check.json',dict(training=proposal,development_contribution=development,passed=passed))
        if passed:
            result=dict(status='NUMERICALLY_ZERO_CANDIDATE',zero=True,eligible=True,channel=name)
            save(group/'result.json',result);m['channels'][key]=result
            np.savez_compressed(group/'predictions.npz',point_ids=np.arange(128),prediction=np.zeros(128))
    save(WORK/'metrics.json',m)
    for tier in sorted({c['tier'] for c in schedule['candidates']}):
        if tier in m['completed_tiers']:continue
        pairs=[c for c in schedule['candidates'] if c['tier']==tier]
        active=[a for a in range(11) if str(a) not in m['channels']]
        if not active:break
        records={a:[] for a in active}
        for candidate in pairs:
            for a in active:
                path=WORK/'channels'/f'{a:02d}'/(candidate['id']+'.json.gz')
                if path.exists():record=read_candidate(path)
                else:
                    if time.perf_counter()>deadline-.5:
                        save(WORK/'metrics.json',m);print('CHECKPOINT',tier,candidate['id'],a,flush=True);return 0
                    record=dict(candidate,eligible=False)
                    m['physical_fits']+=1
                    try:
                        model=fit_factored(train,data['beta'][:96,a],metadata['factors'],candidate['exponents'],candidate['p'],domain=domain)
                        tm=model['train_metrics'];dm=coefficient_metrics(predict_factored(model,dev),data['beta'][96:,a],model['train_rms'])
                        record.update(model=model,metrics=dict(train=tm,development=dm))
                        accuracy=all(v['finite'] and v['relative_l2']<=1e-8 and v['maximum_stabilized_relative']<=1e-6 for v in (tm,dm))
                        if accuracy:
                            record['pole_screen']=factor_screen(model,screen)
                            record['eligible']=record['pole_screen']['passed']
                    except FactoredSolveRejected as exc:record['rejection']=exc.diagnostics
                    save_candidate(path,record)
                records[a].append(record)
        for a in active:
            eligible=[r for r in records[a] if r['eligible']]
            if eligible:
                if time.perf_counter()>deadline-1.:
                    save(WORK/'metrics.json',m);print('FINALIST_CHECKPOINT',a,tier,flush=True);return 0
                selection=min(eligible,key=lambda r:(r['parameters'],r['metrics']['development']['relative_l2'],r['model']['diagnostics']['condition'],r['id']))
                m['channels'][str(a)]=finalize(a,selection,data,screen,domain,m)
        m['completed_tiers'].append(tier);save(WORK/'metrics.json',m)
        print('TIER',tier,'fits',m['physical_fits'],'completed_channels',len(m['channels']),flush=True)
    for a in range(11):
        if str(a) not in m['channels']:
            m['channels'][str(a)]=dict(status='NO_VALIDATED_EXPRESSION_IN_COMPLETED_SEARCH',zero=False,eligible=False)
            save(WORK/'channels'/f'{a:02d}'/'result.json',m['channels'][str(a)])
    m['phase_C']='COMPLETED';m['status']='PARTIAL_CANDIDATES'
    if all(r['eligible'] for r in m['channels'].values()):
        m['status']='IMPLEMENTING';m['phase_D']='READY'
    else:m['phase_D']='NOT_OPENED_CHANNEL_GATE'
    save(WORK/'metrics.json',m);return 0


def responses():
    m=read(WORK/'metrics.json')
    if m['phase_D']!='READY' or not all(r['eligible'] for r in m['channels'].values()):
        raise PermissionError('All independent channel gates must pass first')
    data=load_exposed(WORK,range(128));cfg=read(ROOT/'configs'/f'{TASK}.json')
    with np.load(TABLE/'base_features.npz',allow_pickle=False) as z:base={k:z[k] for k in z.files}
    with np.load(TABLE/'measured_tensors.npz',allow_pickle=False) as z:
        assert z['point_ids'].tolist()==list(range(128));truth=z['hall']
    predictions=np.column_stack([np.load(WORK/'channels'/f'{a:02d}'/'predictions.npz',allow_pickle=False)['prediction'] for a in range(11)])
    rows=[]
    for point_id in allowed_ids(range(128)):
        scale=(data['x'][point_id,1]-data['x'][point_id,0])/3.5
        weights=scale**np.array(cfg['affine_basis']['degrees'])
        for name,(a,b,c) in [('yxx',(1,0,0)),('xyy',(0,1,1))]:
            primary=(base['richardson_from_T004'][...,a,b,c]*weights)@predictions[point_id]
            fine=(base['fine_h0.0005'][...,a,b,c]*weights)@predictions[point_id]
            for lo,hi in [(0,32),(32,64)]:
                y=truth[point_id,lo:hi,a,b,c];err=primary[lo:hi]-y
                rms=float(np.sqrt(np.mean(y*y)));absolute=float(np.sqrt(np.mean(err*err)))
                relative=float(np.linalg.norm(err)/max(np.linalg.norm(y),np.finfo(float).tiny))
                rows.append(dict(point_id=point_id,component=name,probes=[lo,hi-1],raw_rms=rms,absolute_rms=absolute,relative_l2=relative,
                    maximum_absolute=float(np.max(np.abs(err))),signed_mean=float(np.mean(err)),
                    geometry_step_sensitivity_rms=float(np.sqrt(np.mean((fine[lo:hi]-primary[lo:hi])**2))),
                    passed=relative<=1e-8 if rms>1e-10 else absolute<=1e-12))
                if not rows[-1]['passed']:
                    save(WORK/'response_checks.json',rows);m.update(status='PARTIAL_CANDIDATES',phase_D='FAILED_RESPONSE_GATE')
                    save(WORK/'metrics.json',m);return 0
    save(WORK/'response_checks.json',rows)
    freeze_record(WORK/'STRUCTURED_CANDIDATE_FREEZE.json',dict(status='construction_informed_candidate_on_exposed_data',
        candidates={str(a):sha(WORK/'channels'/f'{a:02d}'/'result.json') for a in range(11)},
        spectral_factors_sha256=sha(WORK/'SPECTRAL_FACTOR_FREEZE.json'),response_checks_sha256=sha(WORK/'response_checks.json'),
        prospective=False,exact_identity=False,reserved_closed=True))
    m.update(status='STRUCTURED_CANDIDATE_ON_EXPOSED_DATA',phase_D='PASSED');save(WORK/'metrics.json',m);return 0


def main():
    if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
        raise PermissionError('Use the accounted runner')
    if (WORK/'STOP.json').exists():raise PermissionError('Task stopped; preserve and reuse evidence')
    source_paths=['src/qgeom/discovery/spectral_ir.py','src/qgeom/discovery/spectral_factors.py',
        'src/qgeom/discovery/factored_reconstruction.py','src/qgeom/benchmarks/ulrich_nlhe/structured_spectral_run.py',
        'tests/test_spectral_ir.py','tests/test_factored_reconstruction.py','scripts/run_framework_checks.py',
        f'configs/{TASK}.json']
    hashes={p:sha(ROOT/p) for p in source_paths}
    freeze_record(WORK/'SOURCE_FREEZE.json',dict(hashes=hashes,input_hashes={
        'exposed_table':sha(OLD/'exposed_table.npz'),'domain_probes':sha(OLD/'domain_probes.npz'),
        'raw_declaration':sha(WORK/'RAW_CONSTRUCTION_DECLARATION.json')}))
    stream=io.StringIO()
    with redirect_stdout(stream):np.show_config()
    save(Path(os.environ['QGEOM_OUTPUT_DIR'])/'versions.json',dict(python=sys.version,executable=sys.executable,
        numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),numpy_config=stream.getvalue()))
    try:
        if sys.argv[1:] == ['prepare']:return prepare()
        if len(sys.argv)==3 and sys.argv[1]=='search':return search(float(sys.argv[2]))
        if sys.argv[1:] == ['responses']:return responses()
        raise ValueError('Expected prepare, search SECONDS, or responses')
    except Exception as exc:
        error=dict(status='NUMERICAL_IMPLEMENTATION_INCONCLUSIVE',error=repr(exc),traceback=traceback.format_exc())
        save(WORK/'STOP.json',error);print(error['traceback'],flush=True);return 1


if __name__=='__main__':raise SystemExit(main())
