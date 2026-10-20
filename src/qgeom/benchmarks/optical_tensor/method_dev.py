"""Exposed-data method comparison. No microscopic label or geometry imports."""
import csv
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import sys
import traceback
import unittest
import numpy as np
from qgeom.discovery.coordinate_charts import AffineMonotoneChart
from qgeom.discovery.rational_coeff import (PositiveBernsteinRationalCoefficient,PositiveShepardCoefficient,
    TransformIneligible,coefficient_from_spec)
from qgeom.discovery.smooth_coeff import ContinuousCoefficientFunction
from qgeom.validation.coverage import CoverageError
from qgeom.validation.freeze import freeze_record,require_frozen_record
from qgeom.validation.provenance import jsonable,content_hash
from qgeom.validation.metrics import continuous_metrics
from qgeom.validation.response_gates import coefficient_response_metrics

ROOT=Path(__file__).resolve().parents[4]
WORK=ROOT/'workflow/work/OPTICAL_T003_METHOD_DEV'
DESIGN='OPTICAL_T003_DEVELOPMENT_DESIGN_FREEZE.json'
STAGES=('prepare','rational_A1','rational_A2','shepard','compare')


def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(jsonable(value),indent=2,allow_nan=False)+'\n',encoding='utf-8');os.replace(tmp,path)
def csv_rows(path,rows):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with Path(path).open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader()
        for row in rows:writer.writerow({k:json.dumps(jsonable(v)) if isinstance(v,(dict,list,tuple,np.ndarray)) else v for k,v in row.items()})


class ExposedDataLoader:
    """Only two immutable NPZ inputs; no pathname or reserved-role escape hatch."""
    def __init__(self,contract,root=ROOT,audit=None):
        self.contract=contract;self.root=Path(root).resolve();self.audit=audit
        if set(contract['datasets'])!={'train','development'}:raise PermissionError('Dataset allowlist changed')
    def resolve(self,section,key):
        if key not in self.contract[section]:raise PermissionError('Input is not allowlisted: '+str(key))
        item=self.contract[section][key];path=(self.root/item['path']).resolve()
        if not path.is_relative_to(self.root) or not path.is_file() or sha(path)!=item['sha256']:
            raise PermissionError('Allowlisted input path/hash failed: '+str(key))
        if self.audit:self.audit('INPUT_OPEN',section=section,key=key,path=item['path'],sha256=item['sha256'])
        return path
    def load_npz(self,key):
        path=self.resolve('datasets',key)
        with np.load(path,allow_pickle=False) as f:
            # No extra stored arrays are exposed to the method learner.
            return {name:f[name] for name in ('Delta','omega','coefficients_0','coefficients_1','structures','labels_0','labels_1')}
    def metadata(self,key):return read(self.resolve('metadata',key))


def raw(data):return dict(Delta=data['Delta'],omega=data['omega'],eta=.12)
def candidate_key(row):return (row['response_max'],row['response_RMS'],row['parameter_count'],row['candidate_id'])


class MethodTask:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!='OPTICAL_T003_METHOD_DEV' or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
            raise PermissionError('Use the accounted method-development runner')
        self.cfg=read(ROOT/'configs/OPTICAL_T003_METHOD_DEV.json');self.plan=read(WORK/'PLAN.json')
        self.m=read(WORK/'metrics.json') if (WORK/'metrics.json').exists() else dict(task_id='OPTICAL_T003_METHOD_DEV',version='1.0',
            scope='EXPOSED_DEVELOPMENT_ONLY',status='IMPLEMENTING',completed_stages=[],events=[],checks=[],candidates=[],
            response_errors=[],coefficient_errors=[],solver_diagnostics=[],baseline=[],new_kubo_evaluations=0,
            reserved_exposure=False,source_answer_compared=False)
        self.loader=ExposedDataLoader(read(WORK/'INPUT_CONTRACT.json'),audit=self.event)
        self.out=Path(os.environ['QGEOM_OUTPUT_DIR'])
    def flush(self):write(WORK/'metrics.json',self.m)
    def event(self,event,**details):
        row=dict(event=event,utc=datetime.now(timezone.utc).isoformat(),**details);self.m['events'].append(row)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(row)+'\n');f.flush();os.fsync(f.fileno())
        self.flush()
    def check(self,name,passed,**details):
        self.m['checks'].append(dict(name=name,passed=bool(passed),**details));self.flush()
        if not passed:raise RuntimeError('Integrity check failed: '+name)
    def inputs(self):
        require_frozen_record(WORK/DESIGN)
        train=self.loader.load_npz('train');development=self.loader.load_npz('development')
        activity=self.loader.metadata('train_freeze')['payload']
        return train,development,activity
    def export_tables(self):
        for name,key in [('method_candidate_table.csv','candidates'),('method_exposed_response_errors.csv','response_errors'),
            ('method_exposed_coefficient_errors.csv','coefficient_errors'),('rational_solver_diagnostics.csv','solver_diagnostics'),
            ('old_spline_baseline_check.csv','baseline')]:csv_rows(WORK/name,self.m[key])
        self.flush()

    def prepare(self):
        record=freeze_record(WORK/DESIGN,dict(plan=self.plan,config=self.cfg,input_contract=read(WORK/'INPUT_CONTRACT.json'),
            source_manifest_sha256=sha(WORK/'source_manifest.json'),new_candidate_fits_observed=False,
            new_labels_authorized=0,development_role='EXPOSED_DEVELOPMENT',sealed_tests_authorized=False))
        self.event('DESIGN_FROZEN',file=DESIGN,sha256=sha(WORK/DESIGN),payload_hash=record['sha256'])
        train,dev,activity=self.inputs();metadata=self.loader.metadata('dataset_manifest')
        for role,data,count in [('train',train,736),('development',dev,128)]:
            shapes={'Delta':(count,),'omega':(count,),'coefficients_0':(count,6),'coefficients_1':(count,6),
                'structures':(count,16,6),'labels_0':(count,16),'labels_1':(count,16)}
            filename=Path(self.loader.contract['datasets'][role]['path']).name
            for name,value in data.items():
                self.check('dataset:'+role+':'+name,value.shape==shapes[name] and value.dtype==np.float64 and np.isfinite(value).all(),
                    shape=list(value.shape),dtype=str(value.dtype))
                self.check('upstream_array_metadata',list(value.shape)==metadata[filename]['arrays'][name]['shape'])
        oldcfg=self.loader.metadata('old_config')
        self.check('unchanged_order',oldcfg['source']['targets']==['real_absorptive_xx','imag_absorptive_xy'] and oldcfg['structures']==self.plan['channels'])
        self.check('verified_train_cache',activity['train_data_sha256']==self.loader.contract['datasets']['train']['sha256'])
        for target,index in [('real_absorptive_xx',0),('imag_absorptive_xy',3)]:
            self.check('frozen_activity:'+target,[r['active'] for r in activity['activities'][target]]==[i==index for i in range(6)])
        chart=AffineMonotoneChart.from_dict(self.plan['chart']);box=chart.image_domains()
        u,v=np.meshgrid(np.linspace(*box[0],41),np.linspace(*box[1],81),indexing='ij')
        flat=np.column_stack((u.ravel(),v.ravel()))
        original=np.linalg.solve(chart.matrix,(np.sinh(flat)-chart.offset).T).T
        mask=np.isfinite(original).all(axis=1)&np.all(original>=chart.domains[:,0],axis=1)&np.all(original<=chart.domains[:,1],axis=1)
        interior=original[mask]
        edges=[]
        for axis in (0,1):
            for end in (0,1):
                edge=np.empty((41,2));edge[:,axis]=chart.domains[axis,end];edge[:,1-axis]=np.linspace(*chart.domains[1-axis],41);edges.append(edge)
        domain=np.vstack((interior,*edges));coords=dict(Delta=domain[:,0],omega=domain[:,1],eta=.12)
        chart.raw_coordinates(coords)
        np.savez_compressed(WORK/'diagnostic_grid.npz',Delta=domain[:,0],omega=domain[:,1],chart_grid_raw=original,
            chart_grid=flat,chart_grid_valid_raw_domain=mask)
        self.m['diagnostic_grid']=dict(chart_shape=[41,81],retained_chart_points=int(mask.sum()),excluded_outside_raw_domain=int((~mask).sum()),
            edge_samples=164,total_prediction_points=len(domain),new_labels=False,grid_sha256=sha(WORK/'diagnostic_grid.npz'))
        suite=unittest.defaultTestLoader.discover(str(ROOT/'tests'),pattern='test_optical_method_dev.py')
        result=unittest.TextTestRunner(verbosity=2).run(suite)
        self.m['generic_tests']=dict(run=result.testsRun,failures=len(result.failures),errors=len(result.errors));self.flush()
        if not result.wasSuccessful():raise RuntimeError('Synthetic/integrity tests failed; logs preserved')
        # Read-only saved comparators; no fit and no microscopic evaluator call.
        for key,target,index,label_index,transform,lam in [('hall_baseline','imag_absorptive_xy',3,1,'IDENTITY',1e-7),
            ('longitudinal_baseline','real_absorptive_xx',0,0,'LOG_FIXED_SIGN',1e-9)]:
            result=self.loader.metadata(key);row=next(r for r in result['candidates'] if r['transform']==transform and r['lambda_s']==lam)
            model=ContinuousCoefficientFunction(result['parameters'][row['parameter_index']]);pred=model.predict(raw(dev))
            coefficients=np.zeros((128,6));coefficients[:,index]=pred
            metric=coefficient_response_metrics(dev[f'labels_{label_index}'],dev['structures'],coefficients,self.plan['development_ids'],activity['response_floors'][target],.008,.004)
            expected=row['response_validation']
            self.check('unchanged_saved_baseline:'+target,abs(metric['maximum']-expected['maximum'])<1e-12 and abs(metric['equal_group_rms']-expected['equal_group_rms'])<1e-12)
            record=dict(target=target,basis_counts=result['basis_counts'],transform=transform,lambda_s=lam,refitted=False,
                response_max=metric['maximum'],response_RMS=metric['equal_group_rms'],original_max=expected['maximum'],
                original_RMS=expected['equal_group_rms'],coefficient_metrics=continuous_metrics(pred,dev[f'coefficients_{label_index}'][:,index],activity['activities'][target][index]['coefficient_RMS']))
            self.m['baseline'].append(record)
            write(WORK/(key+'_comparison.json'),dict(summary=record,response_errors=metric['groups']))
        self.export_tables()

    def evaluate_candidate(self,identifier,model,train,dev,activity):
        specification=model.to_spec();prediction=model.predict(raw(dev));target=dev['coefficients_1'][:,3]
        train_rms=specification['target_transform']['training_rms']
        cm=continuous_metrics(prediction,target,train_rms)
        coefficients=np.zeros((len(target),6));coefficients[:,3]=prediction
        response=coefficient_response_metrics(dev['labels_1'],dev['structures'],coefficients,self.plan['development_ids'],
            activity['response_floors']['imag_absorptive_xy'],.008,.004)
        path=WORK/'models'/f'{identifier}.json';path.parent.mkdir(exist_ok=True);model.save(path)
        restored=type(model).load(path);again=restored.predict(raw(dev))
        roundtrip=float(np.max(np.abs(again-prediction))) if np.isfinite(again).all() and np.isfinite(prediction).all() else None
        with np.load(WORK/'diagnostic_grid.npz',allow_pickle=False) as f:grid=dict(Delta=f['Delta'],omega=f['omega'],eta=.12)
        grid_pred=model.predict(grid);numerator,denominator=model.components(grid)
        certificate=specification['denominator_certificate']
        finite=bool(np.isfinite(prediction).all() and np.isfinite(grid_pred).all() and np.isfinite(numerator).all() and np.isfinite(denominator).all())
        denominator_ok=bool(np.all(denominator>0) and denominator.min()>=certificate['lower']-1e-12 and denominator.max()<=certificate['upper']+1e-12)
        transform=specification['target_transform'];sign_ok=True
        if transform['kind']=='LOG_FIXED_SIGN':sign_ok=bool(np.all(transform['sign']*prediction>0) and np.all(transform['sign']*grid_pred>0) and np.all(transform['sign']*target>0))
        guarded=False
        try:model.predict(dict(Delta=[1.79],omega=[1.],eta=.12))
        except CoverageError:guarded=True
        solvers=specification.get('solver_diagnostics',[]);solver_ok=all(r['success'] and np.isfinite(r['optimality']) for r in solvers)
        roundtrip_ok=roundtrip is not None and roundtrip<1e-10*(1+train_rms)
        promising=bool(response['acceptable'] and finite and denominator_ok and sign_ok and guarded and solver_ok and roundtrip_ok)
        row=dict(candidate_id=identifier,method=specification['method'],transform=transform['kind'],eligible=True,
            parameter_count=specification['parameter_count'],response_max=response['maximum'],response_RMS=response['equal_group_rms'],
            response_target_met=response['acceptable'],finite=finite,sign_preserved=sign_ok,raw_domain_guard=guarded,
            denominator_positive=denominator_ok,denominator_certificate=certificate,grid_denominator_min=float(denominator.min()),grid_denominator_max=float(denominator.max()),
            solver_success=solver_ok,roundtrip_max_abs=roundtrip,roundtrip_limit=1e-10*(1+train_rms),roundtrip_passed=roundtrip_ok,
            promising_exposed_only=promising,model_sha256=sha(path),**{'coefficient_'+k:v for k,v in cm.items()})
        self.m['candidates'].append(row)
        self.m['response_errors'].extend(dict(candidate_id=identifier,target='imag_absorptive_xy',role='EXPOSED_DEVELOPMENT',
            channels=self.plan['channels'],Delta=float(dev['Delta'][i]),omega=float(dev['omega'][i]),**r) for i,r in enumerate(response['groups']))
        errors=np.abs(prediction-target);floor=1e-6*max(train_rms,1e-30)
        self.m['coefficient_errors'].extend(dict(candidate_id=identifier,id=identity,role='EXPOSED_DEVELOPMENT',Delta=float(dev['Delta'][i]),omega=float(dev['omega'][i]),
            measured=float(target[i]),prediction=float(prediction[i]) if np.isfinite(prediction[i]) else None,
            absolute_error=float(errors[i]) if np.isfinite(errors[i]) else None,
            stabilized_relative_error=float(errors[i]/max(abs(target[i]),floor)) if np.isfinite(errors[i]) else None,train_floor=floor)
            for i,identity in enumerate(self.plan['development_ids']))
        self.m['solver_diagnostics'].extend(dict(candidate_id=identifier,**r) for r in solvers)
        write(WORK/'candidates'/f'{identifier}.json',dict(summary=row,configuration=specification,response=response,coefficient_metrics=cm))
        np.savez_compressed(WORK/'candidates'/f'{identifier}_diagnostics.npz',development_prediction=prediction,
            grid_prediction=grid_pred,grid_numerator=numerator,grid_denominator=denominator)
        self.event('CANDIDATE_COMPLETED',candidate_id=identifier,promising_exposed_only=promising);self.export_tables()

    def fit_family(self,family):
        train,dev,activity=self.inputs();values=train['coefficients_1'][:,3]
        common=dict(chart=self.plan['chart'],noise_floor=activity['activities']['imag_absorptive_xy'][3]['log_noise_floor'],solver_tolerance=1e-10,solver_max_iterations=200)
        configs=[]
        if family.startswith('rational'):
            index=int(family[-1])-1;degrees=self.cfg['positive_rational']['numerator_denominator_degrees'][index]
            for transform in self.cfg['positive_rational']['transforms']:
                for ridge in self.cfg['positive_rational']['ridge_lambdas']:
                    identifier=f'{family}_{transform}_ridge{ridge}'
                    configs.append((identifier,PositiveBernsteinRationalCoefficient,dict(common,transform=transform,numerator_degrees=degrees[0],
                        denominator_degrees=degrees[1],denominator_bounds=[.05,20.],ridge=ridge)))
        else:
            for transform in self.cfg['shepard']['transforms']:
                for rho in self.cfg['shepard']['rho']:
                    configs.append((f'shepard_{transform}_rho{rho}',PositiveShepardCoefficient,dict(common,transform=transform,rho=rho)))
        for identifier,cls,config in configs:
            self.event('CANDIDATE_FIT_START',candidate_id=identifier)
            try:model=cls.fit(raw(train),values,config=config)
            except TransformIneligible as exc:
                self.m['candidates'].append(dict(candidate_id=identifier,eligible=False,reason=str(exc),promising_exposed_only=False));self.export_tables();continue
            self.evaluate_candidate(identifier,model,train,dev,activity)

    def compare(self):
        rows=self.m['candidates'];self.check('complete_fixed_pool',len(rows)==14)
        promising=[r for r in rows if r.get('promising_exposed_only')]
        if promising:
            selected=min(promising,key=candidate_key)
            nomination=dict(status='PROMISING_EXPOSED_DEVELOPMENT_ONLY',candidate=selected,
                method_config=read(WORK/'models'/f'{selected["candidate_id"]}.json'),sealed_tests_authorized=False,
                scientific_acceptance=False,requires_fresh_preregistered_validation=True)
            write(WORK/'method_nomination.json',nomination);self.m.update(status='READY_FOR_REVIEW',nomination=selected)
        else:
            self.m.update(status='FAILED',scientific_stop=True,failed_stage='compare',error='No fixed candidate met exposed-development targets')
            write(WORK/'STOP.json',dict(reason=self.m['error'],scientific_stop=True,new_data_exposed=False))
        self.export_tables();return bool(promising)

    def run(self,stage):
        if (WORK/'STOP.json').exists():raise PermissionError('Stopped task; review required')
        if stage not in STAGES or self.m['completed_stages']!=list(STAGES[:STAGES.index(stage)]):raise PermissionError('Wrong or completed stage')
        try:
            for p,h in read(WORK/'source_manifest.json').items():
                if sha(ROOT/p)!=h:raise RuntimeError('Frozen source changed: '+p)
            self.event('STAGE_START',stage=stage);print('STAGE_START '+stage,flush=True)
            if stage in ('rational_A1','rational_A2','shepard'):self.fit_family(stage)
            elif stage=='compare':
                if not self.compare():self.event('SCIENTIFIC_STOP',stage=stage);print(self.m['error'],flush=True);return 1
            else:self.prepare()
            self.m['completed_stages'].append(stage);self.event('STAGE_COMPLETE',stage=stage);print('STAGE_COMPLETE '+stage,flush=True);return 0
        except Exception as exc:
            self.m.update(status='FAILED',failed_stage=stage,error=repr(exc),scientific_stop=False,traceback=traceback.format_exc())
            self.flush();write(WORK/'STOP.json',dict(stage=stage,error=repr(exc),scientific_stop=False))
            print(self.m['traceback'],flush=True);return 1


if __name__=='__main__':raise SystemExit(MethodTask().run(sys.argv[1]))
