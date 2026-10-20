"""Bounded data-only T007R adapter; no microscopic, symbolic or geometry calls."""
import ast
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import time
import traceback
import numpy as np
import scipy
from qgeom.discovery.rational_reconstruction import fit_rational,predict_rational,RationalSolveRejected
from qgeom.discovery.stabilized_rational import fit_stabilized,predict_stabilized,POLICY,fingerprint
from qgeom.validation.symbolic_validation import coefficient_metrics,pole_screen,require_domain
from qgeom.validation.freeze import require_frozen_record

ROOT=Path(__file__).resolve().parents[4]
TASK='ULRICH_NLHE_T007R_SOLVER_AUDIT'
WORK=ROOT/'workflow/work'/TASK
OLD=ROOT/'workflow/outbox/ULRICH_NLHE_T007'


def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,value):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def coords(x,names=('xi_minus','xi_plus')):return {n:x[:,j] for j,n in enumerate(names)}


def exposed(ids,*,targets=False):
    ids=list(ids)
    if any(type(i) is not int or not 0<=i<128 for i in ids):
        raise PermissionError('Reserved IDs 128..159 cannot be loaded or predicted')
    with np.load(OLD/'exposed_table.npz',allow_pickle=False) as data:
        if not np.array_equal(data['point_ids'],np.arange(128)):raise ValueError('Exposed table identity')
        return (data['x'][ids],data['beta'][ids]) if targets else data['x'][ids]


def predict(model,c):
    require_domain(c,model.get('domain_conditions',{}))
    return predict_stabilized(model,c) if model['backend']=='weighted_orthogonal_stabilized' else predict_rational(model,c)


def run_fit(backend,c,y,p,q,domain):
    if backend=='A':
        require_domain(c,domain)
        model=fit_rational(c,y,p,q,refinements=19,retain_best=True)
        model['domain_conditions']=domain
        for row in model['solver']:
            if 'numerator' in row:
                row['candidate_sha256']=fingerprint(dict(numerator=row['numerator'],denominator=row['denominator'],
                    center=model['center'],scale=model['scale'],p=p,q=q))
    else:model=fit_stabilized(c,y,p,q,max_steps=20,domain_conditions=domain)
    return model


def assessment(model,c_train,y_train,c_dev,y_dev,probes):
    train=coefficient_metrics(predict(model,c_train)[0],y_train,model['train_rms'])
    # Selection is already final before DEVELOPMENT is passed to this function.
    dev=coefficient_metrics(predict(model,c_dev)[0],y_dev,model['train_rms'])
    pred,den,terms=predict(model,probes)
    poles=pole_screen(den,terms,tolerance=POLICY['pole_tolerance'])
    poles['prediction_finite']=bool(np.isfinite(pred).all());poles['points']=len(pred)
    gates=all(m['finite'] and m['relative_l2']<=1e-8 and m['maximum_stabilized_relative']<=1e-6 for m in (train,dev))
    errors=[r.get('true_relative_l2') for r in model['solver'] if r.get('true_relative_l2') is not None]
    return dict(train_metrics=train,development_metrics=dev,pole_screen=poles,
                original_coefficient_gates=bool(gates),numerical_candidate=bool(gates and poles['passed'] and poles['prediction_finite']),
                selected_iteration=model['selected_iteration'],selection_role='TRAIN',
                nonmonotone_steps=sum(b>a for a,b in zip(errors,errors[1:])),
                stagnating_steps=sum(abs(b-a)<=1e-12*max(1.,a) for a,b in zip(errors,errors[1:])),
                possible_two_step_cycles=sum(r.get('two_step_cycle_distance',1.) is not None and r.get('two_step_cycle_distance',1.)<=1e-12 and (r.get('prediction_change_relative') or 0)>1e-12 for r in model['solver']),
                model_sha256=fingerprint(model))


def controls():
    if (WORK/'controls.json').exists():raise PermissionError('Reuse completed controls')
    sys.path.insert(0,str(ROOT/'tests'))
    from test_stabilized_rational import basis_checks,model_checks
    output=dict(task_id=TASK,controls=[],basis=[],synthetic_fits=0,passed=False)
    try:
        output['basis']=basis_checks()
        for ids in ([128],[159],[-1],[0,128]):
            try:exposed(ids)
            except PermissionError:pass
            else:raise AssertionError('Reserved access accepted')
        output['reserved_access_test']=True
        # Reuse the three passing T007 repair assertions, not their timed-out process.
        before=WORK/'before/src/qgeom/discovery/rational_reconstruction.py'
        def guard_ast(path):
            tree=ast.parse(path.read_text(encoding='utf-8'))
            return ast.dump(next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='rational_expressions'))
        assert guard_ast(before)==guard_ast(ROOT/'src/qgeom/discovery/rational_reconstruction.py')
        old_guard=OLD/'repaired_source/src/qgeom/discovery/symbolic.py'
        # The complete eligibility caller is unchanged, verified against its saved hash.
        expected=read(OLD/'REPAIR_01_FREEZE.json')['payload']['repaired_source_hashes']['src/qgeom/discovery/symbolic.py']
        assert sha(ROOT/'src/qgeom/discovery/symbolic.py')==expected
        output['recognition_guard_evidence']=dict(unchanged_ast=True,caller_sha256=expected,
            reused_log='workflow/outbox/ULRICH_NLHE_T007/execution/symbolic-guard-repair-01/test_output.txt',
            reused_log_sha256=sha(OLD/'execution/symbolic-guard-repair-01/test_output.txt'),process_timeout_preserved=True)
        x=exposed(range(128));center=(x[:96].min(0)+x[:96].max(0))/2;scale=(x[:96].max(0)-x[:96].min(0))/2
        uv=(x-center)/scale
        with np.load(OLD/'domain_probes.npz',allow_pickle=False) as z:probe=(z['coordinates']-center)/scale
        probe=np.vstack((probe,uv));names=('arbitrary_a','arbitrary_b');c=coords(uv[:96],names);dev=coords(uv[96:],names)
        u,v=uv.T;f=((u-.17)**2+.31**2);g=((v+.23)**2+.41**2)
        targets=[(2,4,(.7+.2*u-.11*v+.03*u*v)/(f*g)),(1,8,(.35-.21*u+.08*v)/(f*f*g*g)),(1,2,(u-.3*v)/(1+.4*u*u+.2*v*v))]
        for backend in ('A','B'):
            for j,(p,q,y) in enumerate(targets):
                row=dict(backend=backend,control='S'+str(j+1),p=p,q=q);start=time.perf_counter();output['synthetic_fits']+=1
                write(WORK/'controls_progress.json',output)
                try:
                    model=run_fit(backend,c,y[:96],p,q,{})
                    row.update(assessment(model,c,y[:96],dev,y[96:],coords(probe,names)))
                    row['model_checks']=model_checks(model,dev,c,predict)
                    row['passed']=bool(row['development_metrics']['relative_l2']<=1e-8 and row['pole_screen']['prediction_finite'] and row['pole_screen']['passed'])
                    write(WORK/'synthetic'/f'{backend}_S{j+1}.json',model)
                except Exception as exc:
                    row.update(passed=False,error=repr(exc),traceback=traceback.format_exc())
                    if isinstance(exc,RationalSolveRejected):row['solver']=exc.diagnostics
                row['elapsed_seconds']=time.perf_counter()-start;output['controls'].append(row)
                write(WORK/'controls_progress.json',output)
                if backend=='B' and not row['passed']:
                    # A failed required control is decisive: no later control or fit.
                    break
        output['passed']=all(r['passed'] for r in output['controls'] if r['backend']=='B')
    except Exception as exc:
        output.update(error=repr(exc),traceback=traceback.format_exc())
    write(WORK/'controls.json',output)
    if not output['passed']:write(WORK/'STOP.json',dict(status='NUMERICAL_IMPLEMENTATION_INCONCLUSIVE',reason='Required stabilized controls or affected invariant failed'))
    print(json.dumps({k:v for k,v in output.items() if k not in ('controls','recognition_guard_evidence')},indent=2))
    for r in output['controls']:print(r['backend'],r['control'],r['passed'],r.get('development_metrics'),r.get('error'))
    return 0 if output['passed'] else 1


def real(seconds):
    if not read(WORK/'controls.json')['passed']:raise PermissionError('Synthetic gate closed')
    plan=require_frozen_record(WORK/'SHORTLIST_FREEZE.json');domain=read(OLD/'PLAN.json')['domain_conditions']
    x,y=exposed(range(128),targets=True);train=coords(x[:96]);dev=coords(x[96:])
    with np.load(OLD/'domain_probes.npz',allow_pickle=False) as z:probes=coords(np.vstack((z['coordinates'],x)))
    deadline=time.perf_counter()+seconds;finished=[]
    for i,pair in enumerate(plan['pairs']):
        for backend in ('A','B'):
            path=WORK/'real'/f'{i:02d}_{backend}.json'
            if path.exists():continue
            started=path.with_suffix('.started.json')
            if started.exists():raise PermissionError('Incomplete fit preserved; no automatic repeat')
            if time.perf_counter()>deadline-1.5:
                print('BATCH_CHECKPOINT',len(finished));return 0
            write(started,dict(pair=i,backend=backend,task_id=TASK))
            row=dict(pair_index=i,backend=backend,channel=pair['channel'],channel_index=pair['channel_index'],p=pair['p'],q=pair['q'])
            clock=time.perf_counter()
            try:
                model=run_fit(backend,train,y[:96,pair['channel_index']],pair['p'],pair['q'],domain)
                row.update(assessment(model,train,y[:96,pair['channel_index']],dev,y[96:,pair['channel_index']],probes))
                row['model']=model
                row['train_improvement_ratio']=pair['cached_train_metrics']['relative_l2']/max(row['train_metrics']['relative_l2'],np.finfo(float).tiny)
                row['development_improvement_ratio']=pair['cached_development_metrics']['relative_l2']/max(row['development_metrics']['relative_l2'],np.finfo(float).tiny)
            except Exception as exc:
                row.update(error=repr(exc),traceback=traceback.format_exc())
                if isinstance(exc,RationalSolveRejected):row['solver']=exc.diagnostics
            row.update(elapsed_seconds=time.perf_counter()-clock,source_freeze_sha256=sha(WORK/'SOURCE_FREEZE.json'),
                       shortlist_sha256=sha(WORK/'SHORTLIST_FREEZE.json'),input_sha256=sha(OLD/'exposed_table.npz'))
            write(path,row);finished.append(path.name)
            print(path.name,row.get('train_metrics',{}).get('relative_l2'),row.get('development_metrics',{}).get('relative_l2'),row.get('error'),flush=True)
    print('SHORTLIST_COMPLETE');return 0


def main():
    if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):raise PermissionError('Use accounted runner')
    if (WORK/'STOP.json').exists():raise PermissionError('Task stopped; reuse evidence')
    frozen=require_frozen_record(WORK/'SOURCE_FREEZE.json')
    for path,h in frozen['hashes'].items():
        if sha(ROOT/path)!=h:raise PermissionError('Frozen source/input changed: '+path)
    write(Path(os.environ['QGEOM_OUTPUT_DIR'])/'versions.json',dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),policy=POLICY))
    return controls() if sys.argv[1]=='controls' else real(float(sys.argv[2]))


if __name__=='__main__':raise SystemExit(main())
