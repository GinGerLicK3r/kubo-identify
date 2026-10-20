"""T007 adapter: exposed scalar tables only; no microscopic or geometry calls."""
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import traceback
import unittest
import numpy as np
import scipy
from qgeom.discovery.expression_trees import Expression
from qgeom.discovery.rational_reconstruction import degree_schedule,fit_rational,predict_rational,RationalSolveRejected
from qgeom.discovery.symbolic import TieredRationalSearch,SymbolicCandidate
from qgeom.validation.symbolic_validation import numerical_zero_proposal,normalized_contribution,pole_screen
from qgeom.validation.freeze import freeze_record,require_frozen_record
from qgeom.validation.provenance import jsonable

ROOT=Path(__file__).resolve().parents[4]
TASK='ULRICH_NLHE_T007'
WORK=ROOT/'workflow/work'/TASK
UPSTREAM=ROOT/'workflow/outbox/ULRICH_NLHE_T006'
PRIMARY='richardson_from_T004'


def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,value):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(jsonable(value),indent=2,allow_nan=False)+'\n',encoding='utf-8')
def load(p):
    with np.load(p,allow_pickle=False) as a:return {k:a[k] for k in a.files}
def arrays(p,**values):np.savez_compressed(p,**values)


class ExposedTableLoader:
    """Allowlisted measured IDs only; reject reserved IDs before file access."""
    def group(self,point_id):
        if not isinstance(point_id,int) or not 0<=point_id<128:
            raise PermissionError('Reserved spectral targets and predictions are closed in T007')
        return UPSTREAM/'groups'/f'{point_id:03d}'

    def coefficients(self,point_id):
        group=self.group(point_id)
        return load(group/(PRIMARY+'_coefficients.npz')),require_frozen_record(group/'COEFFICIENT_FREEZE.json')

    def raw(self,point_id,stage):
        group=self.group(point_id)
        if stage not in ('calibration','validation'):raise PermissionError('Unknown exposed response stage')
        return load(group/(stage+'_raw.npz'))


class SymbolicAudit:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
            raise PermissionError('Use the accounted T007 runner')
        self.cfg=read(ROOT/'configs/ULRICH_NLHE_T007.json');self.plan=read(WORK/'PLAN.json')
        self.sources=read(WORK/'source_manifest.json');self.inputs=read(WORK/'input_hashes.json')
        for path,digest in {**self.sources,**self.inputs}.items():
            if sha(ROOT/path)!=digest:raise PermissionError('Source/input drift: '+path)
        if (WORK/'STOP.json').exists():raise PermissionError('Stopped task: reuse evidence')
        self.m=read(WORK/'metrics.json') if (WORK/'metrics.json').exists() else dict(task_id=TASK,status='IMPLEMENTING',
            prepared=False,channels_completed=[],candidate_pairs_attempted=0,least_squares_steps=0,
            half_table_fits=0,half_table_least_squares_steps=0,finalist_conversions=0,exact_canonicalizations=0,
            new_raw_evaluations=0,new_geometry_evaluations=0,new_tomography_solves=0,reserved_predictions=0,
            reserved_responses=0,neural_or_spline_fits=0,next_task_authorized=False)
        if self.m['status']!='IMPLEMENTING':raise PermissionError('Task completed: reuse evidence')
        self.loader=ExposedTableLoader()

    def flush(self):write(WORK/'metrics.json',self.m)
    def event(self,event,**values):
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(jsonable(dict(event=event,utc=datetime.now(timezone.utc).isoformat(),**values)))+'\n')

    def prepare(self):
        if self.m['prepared']:raise PermissionError('Reuse completed preparation')
        freeze_record(WORK/'T007_SEARCH_FREEZE.json',dict(task_id=TASK,version='1.0',config=self.cfg,plan=self.plan,
            source_hashes=self.sources,input_hashes=self.inputs,normalization='provisional_S8_unit_integral',
            source_blindness='continued source-withheld search, not historically assumption-free'))
        self.event('search_design_frozen',sha256=sha(WORK/'T007_SEARCH_FREEZE.json'))
        sys.path.insert(0,str(ROOT/'tests'))
        result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromName('test_ulrich_symbolic_coeff'))
        self.m['tests']=dict(run=result.testsRun,failures=len(result.failures),errors=len(result.errors))
        self.flush()
        if not result.wasSuccessful():raise RuntimeError('Focused synthetic/access/legacy tests failed')
        schedule=degree_schedule(2,p_max=8,q_max=8,sum_max=12,parameter_max=64)
        if [list(p) for p in schedule]!=self.cfg['search']['degree_pairs']:raise ValueError('Frozen degree schedule mismatch')
        with (UPSTREAM/'coefficient_table.csv').open(newline='',encoding='utf-8') as f:table=list(csv.DictReader(f))
        if len(table)!=128 or [int(r['point_id']) for r in table]!=list(range(128)):raise ValueError('Measured table identity')
        x=[];beta=[];sub=[];d=[];b=[]
        names=self.cfg['canonical_channels']
        for i,row in enumerate(table):
            fit,frozen=self.loader.coefficients(i)
            values=np.array([float(row['beta_'+name]) for name in names])
            if not np.array_equal(values,fit['beta']) or not np.array_equal(values,frozen['beta']):
                raise ValueError('CSV/freeze/array coefficients differ')
            expected='future_function_training' if i<96 else 'future_function_development'
            if row['role']!=expected or frozen['row']['role']!=expected:raise ValueError('Role changed')
            x.append([float(row[n]) for n in self.cfg['input_variables']]);beta.append(values)
            sub.append(fit['subset_beta']);d.append(fit['d']);b.append(fit['b'])
        arrays(WORK/'exposed_table.npz',point_ids=np.arange(128),x=np.array(x),beta=np.array(beta),
            subset_beta=np.array(sub),d=np.array(d),b=np.array(b))
        c,g=np.meshgrid(np.linspace(-2.5,2.5,41),np.linspace(1.5,4.5,41),indexing='ij')
        screen=np.column_stack(((c-g/2).ravel(),(c+g/2).ravel()))
        arrays(WORK/'domain_probes.npz',coordinates=screen,center=c.ravel(),gap=g.ravel())
        data=load(WORK/'exposed_table.npz')
        for a,name in enumerate(names):
            proposal=numerical_zero_proposal(data['beta'][:96,a],data['subset_beta'][:96,0,a]-data['subset_beta'][:96,1,a],
                data['d'][:96,a],data['b'][:96])
            freeze_record(WORK/f'ZERO_TRAIN_PROPOSAL_{a:02d}.json',dict(channel=name,channel_index=a,proposal=proposal,
                training_ids=list(range(96)),exposed_table_sha256=sha(WORK/'exposed_table.npz'),
                search_freeze_sha256=sha(WORK/'T007_SEARCH_FREEZE.json')))
            self.event('training_zero_proposal_frozen',channel_index=a,eligible=proposal['eligible'])
        write(WORK/'versions.json',dict(python=sys.version,executable=sys.executable,numpy=np.__version__,scipy=scipy.__version__))
        self.m['prepared']=True;self.flush();self.event('preparation_completed')

    def context(self):
        if not self.m['prepared']:raise PermissionError('Preparation required')
        freeze=require_frozen_record(WORK/'T007_SEARCH_FREEZE.json')
        if freeze['source_hashes']!=self.sources or freeze['input_hashes']!=self.inputs:raise PermissionError('Changed freeze')
        data=load(WORK/'exposed_table.npz');probes=load(WORK/'domain_probes.npz')['coordinates']
        coordinates=lambda x:{n:x[:,i] for i,n in enumerate(self.cfg['input_variables'])}
        train=coordinates(data['x'][:96]);development=coordinates(data['x'][96:]);probe=coordinates(probes)
        engine=TieredRationalSearch(schedule=self.cfg['search']['degree_pairs'],domain_conditions=self.plan['domain_conditions'],
            domain_probes=probe,refinements=2,rank_relative=1e-12,condition_max=1e10,
            relative_limit=1e-8,pointwise_limit=1e-6,pole_tolerance=1e-10)
        return data,train,development,probe,engine

    def complete(self,a,result):
        group=WORK/'channels'/f'{a:02d}'
        write(group/'result.json',result)
        write(group/'COMPLETE.json',dict(channel_index=a,status=result['status'],
            hashes={p.name:sha(p) for p in group.iterdir() if p.is_file()}))
        self.m['channels_completed'].append(a);self.flush();self.event('channel_completed',channel_index=a,status=result['status'])

    def finalize_channel(self,a,selection,data,train,development,probe,engine):
        group=WORK/'channels'/f'{a:02d}';model=selection['model'];y=data['beta'][:96,a];dy=data['beta'][96:,a]
        noise=float(np.linalg.norm(data['subset_beta'][:96,0,a]-data['subset_beta'][:96,1,a])/max(np.linalg.norm(y),np.finfo(float).tiny))
        self.m['finalist_conversions']+=1;self.flush()
        self.event('finalist_conversion',channel_index=a,selected_id=selection['id'])
        finalized=engine.finalize(selection,train,y,development,dy,noise_relative=noise)
        write(group/'expression_finalist.json',finalized)
        status='SELECTED_CANDIDATE' if selection['eligible'] and finalized['eligible'] else 'INCONCLUSIVE_NUMERICAL_ACCURACY'
        stability=dict(performed=False,passed=False,reason='Raw-variable expression did not pass')
        if selection['eligible'] and finalized['eligible']:
            if model['fit_parameter_count']>40:
                status='INSUFFICIENT_SUBSET_REDUNDANCY';stability['reason']='Selected parameter count exceeds 40'
            else:
                fits=[];checks=[]
                for name,index in [('even',np.arange(0,96,2)),('odd',np.arange(1,96,2))]:
                    path=group/f'stability_{name}.json'
                    if path.exists():record=read(path)
                    else:
                        self.m['half_table_fits']+=1;self.flush()
                        self.event('half_table_fit_attempt',channel_index=a,subset=name,training_ids=index.tolist())
                        try:
                            fit=fit_rational({n:v[index] for n,v in train.items()},y[index],model['p'],model['q'],**engine.options)
                            self.m['half_table_least_squares_steps']+=len(fit['solver'])
                            prediction,den,scale=predict_rational(fit,probe)
                            poles=pole_screen(den,scale,tolerance=1e-10)
                            record=dict(model=fit,passed=poles['passed'] and bool(np.isfinite(prediction).all()),pole_screen=poles)
                        except RationalSolveRejected as exc:
                            self.m['half_table_least_squares_steps']+=len(exc.diagnostics)
                            record=dict(passed=False,reason=str(exc),solver=exc.diagnostics)
                        write(path,record);self.flush()
                    checks.append(record)
                    if record['passed']:fits.append(predict_rational(record['model'],probe)[0])
                stability=dict(performed=True,passed=False,subset_checks=checks)
                if all(r['passed'] for r in checks):
                    error=float(np.linalg.norm(fits[0]-fits[1])/max(np.linalg.norm(fits[0]),np.finfo(float).tiny))
                    stability.update(relative_l2=error,limit=1e-6,passed=error<=1e-6)
                    arrays(group/'stability_predictions.npz',even=fits[0],odd=fits[1])
                if not stability['passed']:status='INCONCLUSIVE_NUMERICAL_ACCURACY'
        if not selection['eligible']:status='NO_VALIDATED_EXPRESSION'
        write(group/'stability.json',stability)
        self.complete(a,dict(channel_index=a,channel=self.cfg['canonical_channels'][a],status=status,
            zero=False,coefficient_candidate_eligible=selection['eligible'] and finalized['eligible'],
            promotion_passed=status=='SELECTED_CANDIDATE',selected_id=selection['id'],
            parameter_count=model['fit_parameter_count'],degrees=[model['p'],model['q']],
            candidate=finalized['candidate'],stability=stability,domain_conditions=self.plan['domain_conditions']))

    def search(self,seconds):
        deadline=time.perf_counter()+seconds
        data,train,development,probe,engine=self.context()
        for a,name in enumerate(self.cfg['canonical_channels']):
            if a in self.m['channels_completed']:
                group=WORK/'channels'/f'{a:02d}'
                for p,digest in read(group/'COMPLETE.json')['hashes'].items():
                    if sha(group/p)!=digest:raise PermissionError('Changed completed channel')
                continue
            if deadline-time.perf_counter()<2.:break
            group=WORK/'channels'/f'{a:02d}';group.mkdir(parents=True,exist_ok=True)
            zero=group/'zero_check.json'
            if not zero.exists():
                proposed=require_frozen_record(WORK/f'ZERO_TRAIN_PROPOSAL_{a:02d}.json')['proposal']
                dev=normalized_contribution(data['beta'][96:,a],data['d'][96:,a],data['b'][96:]) if proposed['eligible'] else None
                result=dict(training=proposed,development_normalized_contribution=dev,
                    development_performed=proposed['eligible'],passed=proposed['eligible'] and dev<=1e-9)
                write(zero,result);self.event('zero_development_checked',channel_index=a,**result)
            result=read(zero)
            if result['passed']:
                candidate=SymbolicCandidate(Expression.constant(0),tuple(train),self.plan['domain_conditions'],
                    metrics=result,provenance=dict(fit_role='TRAIN',selection_role='EXPOSED_DEVELOPMENT',
                    zero_label='numerically_zero_candidate_not_proven_identity'))
                self.complete(a,dict(channel_index=a,channel=name,status='numerically_zero_candidate',zero=True,
                    promotion_passed=True,candidate=candidate.to_spec(),domain_conditions=self.plan['domain_conditions']))
                continue
            selection_path=group/'NUMERIC_SELECTION.json'
            if selection_path.exists():
                selection=require_frozen_record(selection_path)['selection']
            else:
                selection=None;examined=[]
                for tier in sorted({p+q for p,q in engine.schedule}):
                    records=[]
                    for p,q in [pq for pq in engine.schedule if sum(pq)==tier]:
                        path=group/f'pair_p{p}_q{q}.json'
                        if path.exists():record=read(path)
                        else:
                            if deadline-time.perf_counter()<2.:
                                self.event('clean_checkpoint',channel_index=a,next_pair=[p,q]);self.flush();return
                            self.m['candidate_pairs_attempted']+=1;self.flush()
                            self.event('rational_pair_attempt',channel_index=a,p=p,q=q)
                            record=engine.fit_pair(train,data['beta'][:96,a],development,data['beta'][96:,a],p,q)
                            solver=record.get('model',{}).get('solver',record.get('solver',[]))
                            self.m['least_squares_steps']+=len(solver);write(path,record);self.flush()
                        records.append(record);examined.append(record)
                    selection=engine.select_tier(records)
                    self.event('degree_tier_completed',channel_index=a,total_degree=tier,
                        examined_ids=[r['id'] for r in records],eligible_ids=[r['id'] for r in records if r['eligible']])
                    if selection is not None:break
                if selection is None:
                    fitted=[r for r in examined if 'model' in r and r['development_metrics']['finite']]
                    if not fitted:
                        self.complete(a,dict(channel_index=a,channel=name,status='NO_VALIDATED_EXPRESSION',
                            promotion_passed=False,zero=False,reason='No finite fitted candidate'));continue
                    selection=min(fitted,key=lambda r:(r['development_metrics']['relative_l2'],r['parameter_count'],r['id']))
                freeze_record(selection_path,dict(channel_index=a,selection=selection,
                    selection_rule='First eligible complete total-degree tier; parameter count, development error, condition, ID',
                    search_freeze_sha256=sha(WORK/'T007_SEARCH_FREEZE.json')))
                self.event('numeric_selection_frozen',channel_index=a,eligible=selection['eligible'],selected_id=selection['id'])
            if deadline-time.perf_counter()<2.:break
            self.finalize_channel(a,selection,data,train,development,probe,engine)
            print(json.dumps(dict(channel=name,completed=len(self.m['channels_completed']))),flush=True)
        self.flush()
        if len(self.m['channels_completed'])==11 and deadline-time.perf_counter()>2.:self.finish(data)
        else:self.event('clean_checkpoint',channels_completed=self.m['channels_completed'])

    def finish(self,data=None):
        if len(self.m['channels_completed'])!=11:raise PermissionError('All independent searches must finish first')
        if data is None:data=self.context()[0]
        results=[read(WORK/'channels'/f'{a:02d}'/'result.json') for a in range(11)]
        promoted=all(r['promotion_passed'] for r in results)
        coefficients_available=all('candidate' in r for r in results)
        # Reconstruct only when every coordinate has an eligible coefficient expression.
        eligible=all(r.get('zero') or r.get('coefficient_candidate_eligible',False) for r in results)
        assembled=[]
        if coefficients_available and eligible:
            coordinates={n:data['x'][:,i] for i,n in enumerate(self.cfg['input_variables'])}
            beta=np.column_stack([SymbolicCandidate.from_spec(r['candidate']).predict(coordinates) for r in results])
            base=load(UPSTREAM/'base_features.npz')[PRIMARY]
            metadata=read(UPSTREAM/'feature_reconstruction.json');degrees=np.array(metadata['degrees'])
            prediction=np.empty((128,64,2));truth=np.empty_like(prediction)
            self.event('existing_response_reconstruction_started',measured_ids=list(range(128)))
            for i in range(128):
                scale=(data['x'][i,1]-data['x'][i,0])/3.5
                phi=base*scale**degrees[None,:,None,None,None]
                for stage,indices in [('calibration',slice(0,32)),('validation',slice(32,64))]:
                    hall=self.loader.raw(i,stage)['hall']
                    for k,(component,a,b,c) in enumerate([('yxx',1,0,0),('xyy',0,1,1)]):
                        y=hall[:,a,b,c];p=phi[indices,:,a,b,c]@beta[i];error=p-y
                        rms=float(np.sqrt(np.mean(y*y)));absolute=float(np.sqrt(np.mean(error*error)))
                        relative=float(np.linalg.norm(error)/np.linalg.norm(y)) if rms>0 else None
                        branch='relative_nonzero' if rms>1e-10 else 'absolute_nearzero'
                        passed=relative<=1e-8 if branch=='relative_nonzero' else absolute<=1e-12
                        assembled.append(dict(point_id=i,role='TRAIN' if i<96 else 'EXPOSED_DEVELOPMENT',stage=stage,
                            component=component,raw_signal_RMS=rms,absolute_RMS=absolute,relative_L2=relative,
                            maximum_absolute=float(np.max(np.abs(error))),branch=branch,passed=passed))
                        prediction[i,indices,k]=p;truth[i,indices,k]=y
            arrays(WORK/'existing_response_predictions.npz',point_ids=np.arange(128),coefficients=beta,prediction=prediction,truth=truth)
            write(WORK/'existing_response_errors.json',assembled)
            with (WORK/'existing_response_errors.csv').open('w',newline='',encoding='utf-8') as f:
                writer=csv.DictWriter(f,fieldnames=list(assembled[0]));writer.writeheader();writer.writerows(assembled)
        self.m['assembled_response_blocks']=len(assembled)
        self.m['assembled_response_failures']=sum(not r['passed'] for r in assembled)
        if promoted and len(assembled)==512 and all(r['passed'] for r in assembled):
            self.m['status']='SYMBOLIC_CANDIDATE_READY'
            freeze_record(WORK/'T007_SYMBOLIC_CANDIDATE_FREEZE.json',dict(task_id=TASK,status=self.m['status'],
                candidates=results,domain_conditions=self.plan['domain_conditions'],config=self.cfg,
                search_freeze_sha256=sha(WORK/'T007_SEARCH_FREEZE.json'),source_hashes=self.sources,input_hashes=self.inputs,
                response_errors_sha256=sha(WORK/'existing_response_errors.json'),exposure='IDs 0..127 exposed; 128..159 unopened',
                normalization='provisional_S8_unit_integral',arbitrary_Gamma_inferred=False,exact_identity=False))
        elif any(r['status']=='INSUFFICIENT_SUBSET_REDUNDANCY' for r in results):self.m['status']='INSUFFICIENT_SUBSET_REDUNDANCY'
        elif any(r['status']=='INCONCLUSIVE_NUMERICAL_ACCURACY' for r in results):self.m['status']='INCONCLUSIVE_NUMERICAL_ACCURACY'
        elif any(r['promotion_passed'] for r in results):self.m['status']='PARTIAL_CANDIDATES'
        else:self.m['status']='NO_VALIDATED_EXPRESSION'
        self.flush();write(WORK/'CHECKPOINT_DECISION.json',dict(task_id=TASK,status=self.m['status'],
            channels=[dict(channel=r['channel'],status=r['status'],promotion_passed=r['promotion_passed']) for r in results],
            assembled_response_performed=bool(assembled),reserved_predictions=0,reserved_responses=0,next_task_authorized=False))
        self.event('scientific_outcome',status=self.m['status'])


def main():
    audit=SymbolicAudit()
    try:
        if sys.argv[1:]==['prepare']:audit.prepare()
        elif len(sys.argv)==3 and sys.argv[1]=='search':audit.search(float(sys.argv[2]))
        elif sys.argv[1:]==['finish']:audit.finish()
        else:raise ValueError('Expected prepare, search SECONDS, or finish')
    except Exception:
        error=traceback.format_exc();print(error);audit.m['status']='FAILED';audit.flush()
        write(WORK/'STOP.json',dict(task_id=TASK,status='FAILED',traceback=error,next_task_authorized=False))
        return 1
    print(json.dumps(audit.m));return 0


if __name__=='__main__':raise SystemExit(main())
