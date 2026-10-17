"""Q1_2B_T002: six saved-data fits, immutable freeze, then diagnostics.

No Hamiltonian, projector, geometry, kernel or eigensolver module is imported.
Diagnostic NPZ fields are hashed for integrity initially, but used numerically
only after the fit freeze. No T001 arrays are regenerated or overwritten.
"""
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import traceback

import numpy as np
from qgeom.benchmarks.q1_two_band.q1_fit import solve_scaled

ROOT=Path(__file__).resolve().parents[4]
WORK=ROOT/'workflow/work/Q1_2B_T002'
PACKET=ROOT/'workflow/outbox/Q1_2B_T002'
CONFIG=ROOT/'configs/Q1_2B_T002.json'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def ahash(a):
    return hashlib.sha256(a.tobytes(order='C')).hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write(path, value, exclusive=False):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('x' if exclusive else 'w',encoding='utf-8') as stream:
        json.dump(value,stream,indent=2,allow_nan=False);stream.write('\n')
        stream.flush();os.fsync(stream.fileno())


def table(path, rows):
    if not rows:return
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with Path(path).open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader()
        for row in rows:
            writer.writerow({k:json.dumps(v) if isinstance(v,(list,dict)) else v for k,v in row.items()})


class Stop(RuntimeError):
    def __init__(self,reason,detail):
        super().__init__(detail);self.reason=reason


class Batch:
    def __init__(self,output):
        self.output=Path(output);self.config=read(CONFIG)
        self.events=WORK/'fit_events.jsonl'
        self.m=dict(task_id='Q1_2B_T002',complete=False,stop_reason=None,required_failures=[],checks=[],
                    fits=[],conditioning=[],evaluations=[],ablations=[],input_verification=[],
                    actual_fit_calls=0,actual_unscaled_svd_calls=0,reused_fits=0,reused_svd_records=0,
                    new_physics_evaluations=0,primary_fit_id='FULL_N128',matches_source=None)
        self.predictions={};self.prediction_index={};self.data={};self.design={}

    def event(self,event,**details):
        with self.events.open('a',encoding='utf-8') as stream:
            stream.write(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),event=event,**details),allow_nan=False)+'\n')
            stream.flush();os.fsync(stream.fileno())

    def check(self,name,passed,category='integrity',details=None,reason='INPUT_INTEGRITY_STOP'):
        item=dict(name=name,category=category,status='PASS' if passed else 'FAIL',details=details)
        self.m['checks'].append(item)
        if not passed:
            self.m['required_failures'].append(item);raise Stop(reason,name)

    def gate(self,name,value,limit=1e-10,category='linear_algebra',reason='LINEAR_ALGEBRA_STOP'):
        self.check(name,bool(np.isfinite(value) and value<=limit),category,dict(value=float(value),limit=limit),reason)

    def flush(self):
        write(self.output/'metrics.json',self.m)
        table(self.output/'checks.csv',self.m['checks'])
        table(self.output/'evaluations.csv',self.m['evaluations'])
        table(self.output/'ablations.csv',self.m['ablations'])
        table(self.output/'coefficients.csv',self.m['fits'])
        write(self.output/'coefficients.json',dict(primary_fit_id='FULL_N128',fits=self.m['fits']))

    def preflight(self):
        self.check('accounted_task',os.environ.get('QGEOM_TASK_ID')=='Q1_2B_T002' and bool(os.environ.get('QGEOM_ACCOUNTED_RUN')))
        self.plan=read(WORK/'fit_plan.json')
        self.m['plan_sha256']=digest(WORK/'fit_plan.json')
        self.m['code_sha256']=self.plan['code_sha256']
        for path,expected in {**self.plan['code_sha256'],**self.plan['input_sha256']}.items():
            self.check('frozen_'+path,digest(ROOT/path)==expected)
        old=read(WORK/'old_file_manifest.json')
        changed=[p for p,v in old.items() if p not in self.plan['mutable_old_paths'] and digest(ROOT/p)!=v['sha256']]
        self.check('old_evidence_unchanged',not changed,details=changed)
        self.ledger_before_science=(ROOT/'workflow/budget_ledger.csv').read_bytes()
        with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as stream:rows=list(csv.DictReader(stream))
        ends=[r for r in rows if r['status']!='STARTED']
        unmatched={r['command_id'] for r in rows if r['status']=='STARTED'}-{r['command_id'] for r in ends}
        self.check('only_current_run_unfinished',unmatched=={os.environ['QGEOM_ACCOUNTED_RUN']})
        state=read(ROOT/'workflow/state.json')
        self.check('state_authorization',state['active_task_id']=='Q1_2B_T002' and 'Q1_2B_T002' in state['authorized_task_ids'])
        self.check('stage1_accepted',state['branches']['Q1_2B']['accepted_stages']==[1])
        self.gate('state_ledger_consumption',abs(state['cumulative_numerical_subprocess_seconds']-sum(float(r['elapsed_seconds']) for r in ends)),1e-7,'accounting','INPUT_INTEGRITY_STOP')
        for name in self.plan['thread_environment']:
            self.check('thread_'+name,os.environ.get(name)=='2')
        self.manifest=read(ROOT/self.config['input_manifest'])
        for item in self.manifest['arrays']:
            path=ROOT/item['live_path_at_return']
            self.check('array_file_'+path.name,path.is_file() and digest(path)==item['sha256'])
            with np.load(path,allow_pickle=False) as arrays:
                self.check('array_fields_'+path.name,set(arrays.files)==set(item['fields']))
                for key,expected in item['fields'].items():
                    value=arrays[key]
                    self.check('field_'+path.name+'_'+key,
                        list(value.shape)==expected['shape'] and str(value.dtype)==expected['dtype'] and ahash(value)==expected['sha256'])
                self.check('case_N_'+path.name,str(arrays['case_id'])==item['case_id'] and int(arrays['N'])==item['N'])
                x,y=arrays['Phi_FD'].copy(),arrays['Y_K'].copy()
            # No geometry or source-combination arithmetic before freezing.
            imag=float(np.max(np.abs(y.imag))/max(1.0,float(np.max(np.abs(y)))))
            self.gate('label_imaginary_'+path.name,imag,1e-10,'input_quality','INPUT_INTEGRITY_STOP')
            self.check('finite_fit_data_'+path.name,bool(np.all(np.isfinite(x)) and np.all(np.isfinite(y))))
            self.data[(item['N'],item['case_id'])]=dict(X=x.reshape(-1,3,order='C'),Y=y.reshape(-1,order='C'))
            self.m['input_verification'].append(dict(case_id=item['case_id'],N=item['N'],path=item['live_path_at_return'],
                sha256=item['sha256'],fields_verified=len(item['fields']),label_imaginary_scaled_max=imag,
                label_imaginary_raw_max=float(np.max(np.abs(y.imag))),label_imaginary_scale=max(1.0,float(np.max(np.abs(y))))))
        for n in (32,64,128):
            x=np.concatenate([self.data[(n,c)]['X'] for c in self.config['case_order']])
            y=np.concatenate([self.data[(n,c)]['Y'] for c in self.config['case_order']])
            self.check('stack_shape_'+str(n),x.shape==(3*n*n,3) and y.shape==(3*n*n,))
            self.check('nonzero_label_'+str(n),float(np.linalg.norm(y))>0,reason='ZERO_REFERENCE_STOP')
            scales=np.sqrt(np.mean(x*x,axis=0))
            self.check('scales_'+str(n),bool(np.all(np.isfinite(scales)) and np.all(scales>1e-12)),
                       'linear_algebra',dict(column_rms=scales.tolist()),'SCALING_STOP')
            self.design[n]=dict(X=x,Y=y,y=y.real.copy(),scales=scales,Z=x/scales)
        self.event('INPUTS_VERIFIED',fields_used_for_fit=['Phi_FD','Y_K'],diagnostic_fields_used_only_for_hashes=True)
        write(self.output/'environment.json',dict(python=sys.version,executable=sys.executable,numpy=np.__version__,
            platform=platform.platform(),thread_environment={k:os.environ[k] for k in self.plan['thread_environment']},
            workers=1,ai_usage='unavailable'))

    def fingerprint(self,n):
        d=self.design[n]
        return dict(N=n,X_sha256=ahash(d['X']),y_real_sha256=ahash(d['y']),
                    numerical_code_sha256=self.plan['numerical_code_sha256'],rcond=1e-12)

    def fit(self,spec):
        n,fit_id,columns=spec['N'],spec['fit_id'],spec['columns'];data=self.design[n]
        fingerprint=self.fingerprint(n)
        cp=WORK/'fit_cache'/('conditioning_N'+str(n)+'.json')
        if not any(c['N']==n for c in self.m['conditioning']):
            if cp.exists():
                cond=read(cp);self.check('cached_svd_fingerprint_'+str(n),cond['fingerprint']==fingerprint)
                self.m['reused_svd_records']+=1
            else:
                self.event('SVD_STARTED',N=n)
                self.m['actual_unscaled_svd_calls']+=1
                singular=np.linalg.svd(data['X'],compute_uv=False)
                rank=int(np.count_nonzero(singular>1e-12*singular[0]))
                cond=dict(N=n,raw_singular_values=singular.tolist(),rank=rank,rcond=1e-12,
                          raw_condition_number=float(singular[0]/singular[-1]) if singular[-1]>0 else None,
                          column_rms=data['scales'].tolist(),fingerprint=fingerprint)
                write(cp,cond,exclusive=True);self.event('SVD_COMPLETED',N=n,sha256=digest(cp))
            self.check('unscaled_full_rank_'+str(n),cond['rank']==3,'linear_algebra',cond,'RANK_STOP')
            self.m['conditioning'].append(cond)
        path=WORK/'fit_cache'/(fit_id+'.json')
        if path.exists():
            fit=read(path)
            self.check('cached_fit_fingerprint_'+fit_id,fit['fingerprint']==fingerprint and fit['columns']==columns)
            self.m['reused_fits']+=1
            self.event('FIT_REUSED',fit_id=fit_id,sha256=digest(path))
        else:
            existing=[json.loads(line) for line in self.events.read_text(encoding='utf-8').splitlines()]
            self.check('no_unresolved_fit_'+fit_id,not any(e['event']=='FIT_STARTED' and e['fit_id']==fit_id for e in existing))
            self.event('FIT_STARTED',fit_id=fit_id,N=n,columns=columns,fingerprint=fingerprint)
            self.m['actual_fit_calls']+=1
            solved=solve_scaled(data['Z'],data['y'],columns)
            beta=np.zeros(3,dtype=np.float64)
            beta[columns]=np.asarray(solved['scaled_coefficients'])/data['scales'][columns]
            prediction=data['X']@beta
            scaled_prediction=data['Z'][:,columns]@np.asarray(solved['scaled_coefficients'])
            ynorm=float(np.linalg.norm(data['y']))
            if ynorm==0:raise Stop('ZERO_REFERENCE_STOP','Restoration reference norm zero')
            restoration=float(np.linalg.norm(prediction-scaled_prediction)/max(ynorm,1e-30))
            fit=dict(**spec,**solved,beta=beta.tolist(),scales=data['scales'].tolist(),
                     retained_scales=data['scales'][columns].tolist(),rows=len(data['y']),
                     restoration=restoration,restoration_denominator=max(ynorm,1e-30),
                     objective_mse=float(np.mean((prediction-data['y'])**2)),fingerprint=fingerprint)
            # Persist the actual solve even if a following algebra check fails.
            write(path,fit,exclusive=True);self.event('FIT_COMPLETED',fit_id=fit_id,sha256=digest(path))
        self.check('rank_'+fit_id,fit['rank']==len(columns),'linear_algebra',dict(rank=fit['rank']),'RANK_STOP')
        self.check('finite_coefficients_'+fit_id,bool(np.all(np.isfinite(fit['beta']))),'linear_algebra',reason='LINEAR_ALGEBRA_STOP')
        self.gate('restoration_'+fit_id,fit['restoration'])
        self.gate('stationarity_'+fit_id,fit['stationarity'])
        self.check('finite_fit_objective_'+fit_id,bool(np.isfinite(fit['objective_mse'])),'linear_algebra',reason='LINEAR_ALGEBRA_STOP')
        self.m['fits'].append(fit);self.flush()

    def freeze(self):
        payload=dict(task_id='Q1_2B_T002',primary_fit_id='FULL_N128',primary_role_immutable=True,
                     fit_order=[f['fit_id'] for f in self.m['fits']],fits=self.m['fits'],
                     plan_sha256=self.m['plan_sha256'],code_sha256=self.plan['code_sha256'],
                     inputs_sha256=digest(ROOT/self.config['input_manifest']),
                     calibration_only=True,coefficients_compared_to_source=False,diagnostics_started=False)
        path=WORK/'FIT_FREEZE.json'
        if path.exists():
            self.check('freeze_matches_existing',read(path)==payload)
            self.event('FIT_FREEZE_REUSED',sha256=digest(path))
        else:
            write(path,payload,exclusive=True)
            self.event('FIT_FREEZE_CREATED',sha256=digest(path),primary_fit_id='FULL_N128')
        self.m['freeze_sha256']=digest(path)

    def errors(self,prediction,label):
        norm=float(np.linalg.norm(label))
        if norm==0:raise Stop('ZERO_REFERENCE_STOP','Evaluation label norm zero')
        error=prediction-label
        return dict(relative_l2=float(np.linalg.norm(error)/norm),absolute_rms=float(np.sqrt(np.mean(np.abs(error)**2))),
                    maximum_absolute=float(np.max(np.abs(error))),label_l2=norm,label_rms=float(np.sqrt(np.mean(np.abs(label)**2))),
                    mse=float(np.mean(np.abs(error)**2)),rows=int(label.size))

    def evaluate_prediction(self,key,prediction,n,category,fit_id,feature_field,pooled=False):
        self.predictions[key]=np.asarray(prediction,dtype=np.float64)
        self.check('prediction_finite_'+key,bool(np.all(np.isfinite(prediction))),'prediction',reason='LINEAR_ALGEBRA_STOP')
        self.prediction_index[key]=dict(N=n,category=category,fit_id=fit_id,feature_field=feature_field,
            shape=list(prediction.shape),dtype=str(prediction.dtype),sha256=ahash(prediction),
            case_order=self.config['case_order'],ordering='Concatenate C-order (N,N) fields; contiguous N*N rows per case')
        for i,case in enumerate(self.config['case_order']):
            start,end=i*n*n,(i+1)*n*n
            self.m['evaluations'].append(dict(category=category,fit_id=fit_id,N=n,case_id=case,
                prediction_key=key,start=start,stop=end,**self.errors(prediction[start:end],self.data[(n,case)]['Y'])))
        if pooled:
            self.m['evaluations'].append(dict(category=category,fit_id=fit_id,N=n,case_id='POOLED',
                prediction_key=key,start=0,stop=3*n*n,**self.errors(prediction,self.design[n]['Y'])))

    def diagnostics(self):
        self.check('freeze_present_before_diagnostics',digest(WORK/'FIT_FREEZE.json')==self.m['freeze_sha256'])
        self.event('POST_FREEZE_DIAGNOSTICS_STARTED',freeze_sha256=self.m['freeze_sha256'])
        source=np.array([1.0,-1.0,-1.0])
        for fit in self.m['fits']:
            fit['signed_source_coefficient_error']=(np.array(fit['beta'])-source).tolist()
            fit['maximum_absolute_source_coefficient_error']=float(np.max(np.abs(np.array(fit['beta'])-source)))
            n=fit['N'];prediction=self.design[n]['X']@np.array(fit['beta'])
            self.evaluate_prediction('own__'+fit['fit_id'],prediction,n,'own_grid_calibration',fit['fit_id'],'Phi_FD',True)
        primary=self.m['fits'][0]
        for n in (32,64):
            self.evaluate_prediction('cross__FULL_N128__N'+str(n),self.design[n]['X']@np.array(primary['beta']),n,
                                     'cross_resolution_calibration','FULL_N128','Phi_FD')
        for n in (32,64,128):
            phi=[]
            for case in self.config['case_order']:
                item=next(a for a in self.manifest['arrays'] if a['N']==n and a['case_id']==case)
                self.check('diagnostic_input_unchanged_'+case+'_'+str(n),digest(ROOT/item['live_path_at_return'])==item['sha256'])
                with np.load(ROOT/item['live_path_at_return'],allow_pickle=False) as arrays:
                    phi.append(arrays['Phi_diag'].reshape(-1,3))
            analytic=np.concatenate(phi)
            fit=next(f for f in self.m['fits'] if f['fit_id']=='FULL_N'+str(n))
            self.evaluate_prediction('diag__'+fit['fit_id'],analytic@np.array(fit['beta']),n,
                                     'fixed_fit_analytic_diagnostic',fit['fit_id'],'Phi_diag')
            self.evaluate_prediction('source_fd__N'+str(n),self.design[n]['X']@source,n,
                                     'unfitted_source_numeric','SOURCE','Phi_FD')
            self.evaluate_prediction('source_diag__N'+str(n),analytic@source,n,
                                     'unfitted_source_analytic','SOURCE','Phi_diag')
        own=[r for r in self.m['evaluations'] if r['category']=='own_grid_calibration']
        full=next(r for r in own if r['fit_id']=='FULL_N128' and r['case_id']=='POOLED')
        rounding=1e-10*max(float(np.mean(self.design[128]['y']**2)),1e-30)
        omitted={0:'(Sx/Delta)*gxy_FD',1:'(Sy/Delta)*gxx_FD',2:'Dx(gxy_FD)'}
        for fit in self.m['fits'][3:]:
            reduced=next(r for r in own if r['fit_id']==fit['fit_id'] and r['case_id']=='POOLED')
            j=next(i for i in range(3) if i not in fit['columns'])
            change=reduced['mse']-full['mse']
            record=dict(fit_id=fit['fit_id'],omitted_column=j,omitted_feature=omitted[j],
                        full_pooled_mse=full['mse'],ablation_pooled_mse=reduced['mse'],mse_increase=change,
                        rounding_tolerance=rounding,source_of_evidence='same calibration library')
            self.m['ablations'].append(record)
            self.check('nested_loss_'+fit['fit_id'],change>=-rounding,'linear_algebra',record,'LINEAR_ALGEBRA_STOP')
        primary_cases=[r for r in own if r['fit_id']=='FULL_N128' and r['case_id']!='POOLED']
        self.m['descriptive_targets']=dict(coefficient_target_passed=primary['maximum_absolute_source_coefficient_error']<0.05,
            each_case_error_target_passed=all(r['relative_l2']<0.02 for r in primary_cases),
            maximum_coefficient_error=primary['maximum_absolute_source_coefficient_error'],
            maximum_primary_case_relative_l2=max(r['relative_l2'] for r in primary_cases),
            coefficient_threshold=0.05,case_error_threshold=0.02)
        self.m['matches_source']=self.m['descriptive_targets']['coefficient_target_passed'] and self.m['descriptive_targets']['each_case_error_target_passed']
        self.check('freeze_unchanged_after_diagnostics',digest(WORK/'FIT_FREEZE.json')==self.m['freeze_sha256'])
        # Store predictions once, directly at their final packet location.
        PACKET.mkdir(exist_ok=True)
        path=PACKET/'predictions.npz'
        if path.exists():
            raise Stop('INPUT_INTEGRITY_STOP','Existing predictions must be inspected, never overwritten')
        np.savez_compressed(path,**self.predictions)
        self.m['predictions']=dict(path=path.relative_to(ROOT).as_posix(),sha256=digest(path),bytes=path.stat().st_size,
                                  arrays=self.prediction_index)
        write(self.output/'prediction_index.json',self.m['predictions'])
        self.event('DIAGNOSTICS_COMPLETED',matches_source=self.m['matches_source'],predictions_sha256=digest(path))

    def run(self):
        try:
            self.preflight()
            for spec in self.config['fit_order']:self.fit(spec)
            self.freeze();self.diagnostics()
            self.check('ledger_not_written_by_scientific_code',(ROOT/'workflow/budget_ledger.csv').read_bytes()==self.ledger_before_science)
            for path,expected in {**self.plan['code_sha256'],**self.plan['input_sha256']}.items():
                self.check('post_hash_'+path,digest(ROOT/path)==expected)
            old=read(WORK/'old_file_manifest.json')
            current={p.relative_to(ROOT).as_posix():p.stat().st_size for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts}
            new_bytes=sum(v for p,v in current.items() if p not in old)+sum(max(0,current[p]-v['bytes']) for p,v in old.items() if p in current)
            self.check('new_task_storage',new_bytes<=8388608,'storage',dict(bytes=new_bytes,limit=8388608),'ARTIFACT_LIMIT_STOP')
            self.check('project_storage',sum(current.values())<=104857600,'storage',dict(bytes=sum(current.values()),limit=104857600),'ARTIFACT_LIMIT_STOP')
            self.m['complete']=True
        except Stop as exc:
            self.m['stop_reason'],self.m['failure']=exc.reason,str(exc)
        except Exception as exc:
            self.m['stop_reason'],self.m['failure']='IMPLEMENTATION_ERROR',repr(exc)
            self.m['traceback']=traceback.format_exc()
        finally:
            self.m['completed_fit_ids']=[f['fit_id'] for f in self.m['fits']]
            self.m['unfinished_fit_ids']=[f['fit_id'] for f in self.config['fit_order'] if f['fit_id'] not in self.m['completed_fit_ids']]
            self.flush()
        return self.m


def evaluate(output):
    return Batch(output).run()
