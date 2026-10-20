"""Stage-gated OPTICAL_T002 orchestration over existing tomography and splines.

This module supplies no optical energy function. It retains all six measured
channels, selects activity on TRAIN, then uses generic charted spline fitting.
Each stage runs through the cumulative runner; failed scientific gates stop it.
"""
import csv
from dataclasses import replace
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import sys
import traceback
import unittest
import numpy as np
from scipy.stats import qmc
from qgeom.core.domain import periodic_grid
from qgeom.core.model import PointState
from qgeom.discovery.pipeline import build_discovery_dataset
from qgeom.discovery.tomography import tomograph_coefficients
from qgeom.discovery.smooth_coeff import fit_coefficient_function,ContinuousCoefficientFunction,ContinuousCoefficientModel
from qgeom.discovery.coordinate_charts import AffineMonotoneChart
from qgeom.validation.freeze import freeze_record,require_frozen_record
from qgeom.validation.provenance import content_hash,jsonable
from qgeom.validation.metrics import continuous_metrics
from .observable import OpticalTensorObservable
from .structures import grammar,band_state,channel_metadata
from .models import local_model
from .final_models import OpticalFinalModel,analytic_bounds

ROOT=Path(__file__).resolve().parents[4]
WORK=ROOT/'workflow/work/OPTICAL_T002'
SELECTION='OPTICAL_FUNCTION_SELECTION_FREEZE.json'
CONTINUOUS='OPTICAL_CONTINUOUS_FUNCTION_FREEZE.json'
STAGES=('prepare','train','fit','spectral_final','periodic_final')


def read(path): return json.loads(Path(path).read_text(encoding='utf-8'))
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(jsonable(value),indent=2,allow_nan=False)+'\n',encoding='utf-8');os.replace(temp,path)
def csv_rows(path,rows):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with Path(path).open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=keys);writer.writeheader()
        for row in rows:writer.writerow({k:json.dumps(jsonable(v)) if isinstance(v,(dict,list,tuple,np.ndarray)) else v for k,v in row.items()})
def from_entries(entries):
    e=np.asarray(entries);j=np.zeros(e.shape[:2]+(2,2),complex)
    j[:,:,0,0]=e[:,:,0];j[:,:,1,1]=e[:,:,1];j[:,:,0,1]=e[:,:,2]+1j*e[:,:,3];j[:,:,1,0]=j[:,:,0,1].conj()
    return j
def relative(a,b,floor=1e-12):
    difference=np.asarray(a)-np.asarray(b);norm=float(np.linalg.norm(b));absolute=float(np.linalg.norm(difference))
    return dict(relative_l2=absolute/max(norm,floor),absolute_norm=absolute,absolute_rms=float(np.sqrt(np.mean(np.abs(difference)**2))),
                reference_norm=norm,near_zero_norm=floor,metric='absolute_norm' if norm<floor else 'relative_l2',
                tested_value=absolute if norm<floor else absolute/norm)
def raw_coordinates(points):
    return dict(Delta=np.array([p['Delta'] for p in points]),omega=np.array([p['omega'] for p in points]),eta=.12)
def require_role(role,work=WORK):
    if role=='spectral_final': return require_frozen_record(Path(work)/SELECTION)
    if role=='periodic_final':
        payload=require_frozen_record(Path(work)/CONTINUOUS)
        if payload['status']!='functional_learned': raise PermissionError('Continuous coefficient gate is incomplete')
        return payload
    if role not in ('train','validation','center_shift'): raise ValueError('Unknown spectral role')
def predict_coefficients(payload,target,spectral):
    AffineMonotoneChart.from_dict(payload['chart']).raw_coordinates(spectral)
    return ContinuousCoefficientModel(**payload['models'][target]).predict(spectral)


class ScientificStop(RuntimeError): pass


class FunctionalTask:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!='OPTICAL_T002' or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
            raise PermissionError('Use the accounted runner')
        self.cfg=read(ROOT/'configs/OPTICAL_T002.json');self.plan=read(WORK/'PLAN.json')
        self.output=Path(os.environ['QGEOM_OUTPUT_DIR']);self.metrics_path=WORK/'metrics.json'
        self.m=read(self.metrics_path) if self.metrics_path.exists() else dict(task_id='OPTICAL_T002',version='1.0',status='IMPLEMENTING',
            completed_stages=[],checks=[],events=[],tomography=[],channel_activity=[],fit_path=[],validation=[],spectral_test=[],
            fresh_jet_transfer=[],periodic_final=[],center_shift=[],source_answer_compared=False,spectral_final_exposed=False,
            periodic_final_exposed=[],new_benchmark=False)
        self.targets=self.cfg['source']['targets'];self.channels=grammar().names
        self.bank=from_entries(read(ROOT/'workflow/outbox/OPTICAL_T001/LOCAL_DESIGN_FREEZE.json')['payload']['entries'])

    def flush(self):write(self.metrics_path,self.m)
    def check(self,name,passed,**details):
        self.m['checks'].append(dict(name=name,passed=bool(passed),**details))
        if not passed:self.flush();raise ScientificStop('Fixed gate failed: '+name)
    def event(self,event,**details):
        row=dict(event=event,utc=datetime.now(timezone.utc).isoformat(),**details);self.m['events'].append(row)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as stream:
            stream.write(json.dumps(row)+'\n');stream.flush();os.fsync(stream.fileno())
        self.flush();print(event,flush=True)
    def freeze(self,name,payload):
        record=freeze_record(WORK/name,payload);self.event('FROZEN',file=name,sha256=sha(WORK/name),payload_hash=record['sha256'])
        return record

    def prepare(self):
        self.check('six_channels_preserved',self.channels==self.cfg['structures'])
        self.check('budget_authorized',read(ROOT/'workflow/state.json')['project_numerical_ceiling_seconds']==900)
        t001=read(ROOT/'workflow/outbox/OPTICAL_T001/source_manifest.json')
        for name in self.plan['unchanged_physics_paths']:
            self.check('unchanged:'+name,sha(ROOT/name)==t001[name])
        self.check('T001_bank_hash',content_hash(self.bank)==read(ROOT/'workflow/outbox/OPTICAL_T001/LOCAL_DESIGN_FREEZE.json')['payload']['bank_sha256'])
        chart=AffineMonotoneChart.from_dict(self.plan['chart'])
        bounds={p['id']:analytic_bounds(p) for p in self.cfg['final_periodic']['models']}
        self.check('analytic_only_final_bounds',all(v['gap_lower']>=1.8 and v['gap_upper']<=8.2 and v['globally_insulating'] for v in bounds.values()),bounds=bounds)
        # Coordinate-only duplicate handling: retain first rounded-to-14-place key,
        # then consume the next point of the same pre-seeded Sobol stream.
        used=set();points=[];rejected=[];draws=[];gap_domain=np.asarray(self.cfg['spectral']['gap']);omega_domain=np.asarray(self.cfg['spectral']['omega'])
        seeds=self.cfg['spectral']['seeds']
        for role,seed_prefix in [('train','train'),('validation','validation'),('spectral_final','final')]:
            spec=self.cfg['spectral'][role]
            for component,count,seed in [('uniform',spec['base_sobol'],seeds[seed_prefix+'_base']),('focused',spec['focused'],seeds[seed_prefix+'_focused'])]:
                # A bounded pre-seeded sequence; only consumed prefixes are used.
                sequence=qmc.Sobol(2,scramble=True,seed=seed).random_base2(self.plan['sobol_draw_power'])
                accepted=0
                for stream_index,unit in enumerate(sequence):
                    if component=='uniform':gap=gap_domain[0]+unit[0]*np.diff(gap_domain)[0];omega=omega_domain[0]+unit[1]*np.diff(omega_domain)[0]
                    else:
                        gap=2.+unit[0]*4.8;omega=gap-.72+unit[1]*1.44
                    key=tuple(np.round([gap,omega],14));reason=None
                    if not omega_domain[0]<=omega<=omega_domain[1]:reason='outside_raw_omega_domain'
                    elif key in used:reason='duplicate_rounded_14_decimals'
                    if reason:
                        rejected.append(dict(role=role,component=component,seed=seed,stream_index=stream_index,Delta=gap,omega=omega,reason=reason));continue
                    used.add(key);points.append(dict(id=f'{role}_{sum(p["role"]==role for p in points):03d}',role=role,component=component,seed=seed,stream_index=stream_index,Delta=float(gap),omega=float(omega),eta=.12))
                    accepted+=1
                    if accepted==count:break
                self.check('fixed_sobol_count',accepted==count,role=role,component=component)
                draws.append(dict(role=role,component=component,seed=seed,generated=2**self.plan['sobol_draw_power'],consumed=stream_index+1,accepted=accepted))
            if role=='train':
                for axis in (0,1):
                    for edge in (0,1):
                        for j in range(1,9):
                            value=[0.,0.];domains=[gap_domain,omega_domain];other=1-axis
                            value[axis]=float(domains[axis][edge]);value[other]=float(domains[other][0]+j/9*(domains[other][1]-domains[other][0]))
                            key=tuple(np.round(value,14));self.check('anchor_not_duplicate',key not in used)
                            used.add(key);points.append(dict(id=f'train_{sum(p["role"]==role for p in points):03d}',role=role,component='boundary_anchor',seed=None,stream_index=None,Delta=value[0],omega=value[1],eta=.12))
        counts={r:sum(p['role']==r for p in points) for r in ('train','validation','spectral_final')}
        self.check('exact_role_counts',counts==dict(train=416,validation=96,spectral_final=96),counts=counts)
        entries=np.random.default_rng(20261031).uniform(-1,1,(16,2,4))
        design=dict(points=points,rejected=rejected,draws=draws,counts=counts,coordinate_duplicate_rule='rounded14 first occurrence; subsequent same-seed points only',
            roles_are_spectral_points_not_jets=True,chart=chart.to_dict(),chart_image_domains=chart.image_domains(),
            config_sha256=sha(ROOT/'configs/OPTICAL_T002.json'),T001_bank_sha256=content_hash(self.bank),subsets=self.cfg['tomography']['subsets'],
            independent_bank_entries=entries,independent_bank_sha256=content_hash(from_entries(entries)),channels=channel_metadata(),
            final_models=self.cfg['final_periodic'],analytic_final_bounds=bounds,new_labels_computed=False,
            source_manifest_sha256=sha(WORK/'source_manifest.json'),plan_sha256=sha(WORK/'PLAN.json'))
        self.freeze('OPTICAL_T002_SPECTRAL_DESIGN_FREEZE.json',design);csv_rows(WORK/'spectral_points.csv',points)
        csv_rows(WORK/'rejected_spectral_points.csv',rejected)
        # Existing fixtures only; no T001 full execution or new research labels.
        suite=unittest.defaultTestLoader.discover(str(ROOT/'tests'),pattern='test_optical_functions.py')
        result=unittest.TextTestRunner(verbosity=2).run(suite)
        self.m['generic_tests']=dict(run=result.testsRun,failures=len(result.failures),errors=len(result.errors))
        if not result.wasSuccessful():raise RuntimeError('Generic integrity tests failed; see original saved test log')
        self.check('generic_integrity_suite',True,tests=result.testsRun)

    def points(self,role):
        design=require_frozen_record(WORK/'OPTICAL_T002_SPECTRAL_DESIGN_FREEZE.json')
        return [p for p in design['points'] if p['role']==role]

    def tomography(self,role,points,bank=None,cache_name=None):
        require_role(role)
        bank=self.bank if bank is None else bank;name=cache_name or role
        path=WORK/(name+'_tomography.npz');meta_path=WORK/(name+'_tomography_manifest.json')
        identity=dict(points_hash=content_hash(points),bank_hash=content_hash(bank),
                      physics_hashes={p:sha(ROOT/p) for p in self.plan['tomography_identity_paths']})
        if path.exists():
            meta=read(meta_path)
            if meta['identity']!=identity or meta['sha256']!=sha(path):raise RuntimeError('Existing tomography cache is not valid')
            with np.load(path) as saved:return {key:saved[key] for key in saved.files}
        if role=='spectral_final':self.m['spectral_final_exposed']=True
        self.event('TOMOGRAPHY_EXPOSURE_START',role=role,cache=name,count=len(points),point_ids=[p['id'] for p in points])
        out={};records=[];provenance=[]
        for t,target in enumerate(self.targets):
            labels=[];features=[];responses=[]
            for p in points:
                center=p.get('center',0.);c=dict(E_lower=center-p['Delta']/2,E_upper=center+p['Delta']/2,omega=p['omega'],eta=.12)
                model,state=local_model(c,bank)
                state=replace(state,group_id=p['id'],split=role,spectral_coordinates={**c,'Delta':p['Delta']})
                observable=OpticalTensorObservable(p['omega'],.12,target)
                data=build_discovery_dataset(model,observable,grammar(),[state],{},band_state)
                labels.append(data.raw_labels);features.append(data.structure_matrix)
                if t==0:responses.append(observable.last_response['sigma'])
                provenance.append(dict(role=role,target=target,id=p['id'],**data.provenance))
            labels=np.asarray(labels);features=np.asarray(features);scales=np.sqrt(np.mean(features**2,axis=1))
            self.check('positive_tomography_scales',np.all(scales>0) and np.isfinite(scales).all(),role=role,target=target)
            normalized=features/scales[:,None,:];coords=raw_coordinates(points);coords['eta']=np.full(len(points),.12)
            result=tomograph_coefficients(labels,normalized,coords,[p['id'] for p in points],dict(subsets=self.cfg['tomography']['subsets'],max_condition=100.,max_residual=1e-10,max_subset_discrepancy=1e-8,near_zero_norm=1e-12))
            physical=result.coefficients/scales;sub=result.subset_coefficients/scales[:,None,:]
            out[f'labels_{t}']=labels;out[f'coefficients_{t}']=physical;out[f'subsets_{t}']=sub
            if t==0:out.update(structures=features,scales=scales,complex_sigma=np.asarray(responses))
            else:self.check('identical_full_library_both_targets',np.array_equal(features,out['structures']),role=role)
            for i,r in enumerate(result.checks):
                groups=[list(range(16)),*self.cfg['tomography']['subsets']]
                raw_singular=[np.linalg.svd(features[i,g],compute_uv=False) for g in groups]
                scaled_singular=[np.linalg.svd(normalized[i,g],compute_uv=False) for g in groups]
                residual=relative(features[i]@physical[i],labels[i]);discrepancy=relative(sub[i,0],sub[i,1])
                row=dict(role=role,target=target,id=points[i]['id'],Delta=points[i]['Delta'],omega=points[i]['omega'],**r,
                    original_conditions=[float(v[0]/v[-1]) for v in raw_singular],scaled_singular_values=[v.tolist() for v in scaled_singular],
                    column_scales=scales[i].tolist(),physical_reconstruction=residual,physical_subset_discrepancy=discrepancy,
                    channels=self.channels,coefficients=physical[i].tolist(),subset_coefficients=sub[i].tolist())
                records.append(row)
        out.update(Delta=np.array([p['Delta'] for p in points]),omega=np.array([p['omega'] for p in points]))
        np.savez_compressed(path,**out)
        write(meta_path,dict(identity=identity,sha256=sha(path),points=len(points),role=role,provenance=provenance))
        self.m['tomography'].extend(records);self.flush()
        # Preserve every calculated case, then stop on the first failing fixed gate.
        for r in records:
            self.check('six_channel_tomography_gates',r['accepted'] and max(r['subset_conditions'])<=100 and r['physical_reconstruction']['tested_value']<=1e-10 and r['physical_subset_discrepancy']['tested_value']<=1e-8,
                       role=role,target=r['target'],id=r['id'])
        csv_rows(WORK/'full_six_channel_tomography.csv',self.m['tomography'])
        return out

    def center_control(self):
        settings=read(ROOT/'configs/OPTICAL_T001.json')['spectral_exposed'][:3]
        points=[]
        for i,c in enumerate(settings):
            for center in (-.12,.12):points.append(dict(id=f'center_{i}_{center}',Delta=c['E_upper']-c['E_lower'],omega=c['omega'],eta=.12,center=center,role='center_shift'))
        shifted=self.tomography('center_shift',points)
        for t,target in enumerate(self.targets):
            with np.load(ROOT/f'workflow/outbox/OPTICAL_T001/dataset_{target}.npz') as data:original=data['coefficients'][:3].copy()
            for i,c in enumerate(settings):
                for center in (-.12,0.,.12):
                    value=original[i] if center==0 else shifted[f'coefficients_{t}'][2*i+(center>0)]
                    for a,channel in enumerate(self.channels):
                        diff=float(abs(value[a]-original[i,a]));significant=abs(original[i,a])>=1e-12
                        tested=diff/abs(original[i,a]) if significant else diff
                        self.m['center_shift'].append(dict(target=target,channel=channel,setting=i,center=center,reference=float(original[i,a]),coefficient=float(value[a]),error=tested,metric='relative' if significant else 'absolute',zero_center_reused=center==0,passed=tested<=1e-10))
                        self.check('center_shift_invariance',tested<=1e-10,target=target,channel=channel,setting=i,center=center,error=tested)
        csv_rows(WORK/'center_shift_invariance.csv',self.m['center_shift'])

    def train(self):
        self.center_control();data=self.tomography('train',self.points('train'))
        activities={}
        for t,target in enumerate(self.targets):
            c=data[f'coefficients_{t}'];sub=data[f'subsets_{t}'];g=data['structures']
            amplitude=np.sqrt(np.mean((c[:,None,:]*g)**2,axis=(0,1)))
            noise=np.sqrt(np.mean(((sub[:,0]-sub[:,1])[:,None,:]*g)**2,axis=(0,1)))
            maximum=float(amplitude.max());rows=[]
            for a,channel in enumerate(self.channels):
                threshold=max(100*noise[a],1e-8*maximum);active=bool(amplitude[a]>threshold)
                row=dict(target=target,channel=channel,active=active,contribution_RMS=float(amplitude[a]),subset_noise_contribution_RMS=float(noise[a]),
                    largest_contribution_RMS=maximum,activity_threshold=float(threshold),coefficient_RMS=float(np.sqrt(np.mean(c[:,a]**2))),
                    coefficient_subset_noise_RMS=float(np.sqrt(np.mean((sub[:,0,a]-sub[:,1,a])**2))),
                    log_noise_floor=float(100*np.sqrt(np.mean((sub[:,0,a]-sub[:,1,a])**2))),inactive_reserved_bound=float(max(100*noise[a],1e-7*maximum)),decision_role='train_only')
                rows.append(row);self.m['channel_activity'].append(row)
            activities[target]=rows
            self.check('some_training_active_channel',any(r['active'] for r in rows),target=target)
        self.freeze('OPTICAL_CHANNEL_ACTIVITY_FREEZE.json',dict(activities=activities,train_data_sha256=sha(WORK/'train_tomography.npz'),
            validation_labels_observed=False,spectral_final_observed=False,policy=self.cfg['activity']))
        csv_rows(WORK/'channel_activity.csv',self.m['channel_activity'])

    def fit(self):
        activity=require_frozen_record(WORK/'OPTICAL_CHANNEL_ACTIVITY_FREEZE.json')['activities']
        with np.load(WORK/'train_tomography.npz') as data:train={k:data[k] for k in data.files}
        validation=self.tomography('validation',self.points('validation'))
        train_x=raw_coordinates(self.points('train'));validation_x=raw_coordinates(self.points('validation'))
        smooth=self.cfg['smooth'];models={};all_pass=True;surface_rows=[]
        x,y=np.meshgrid(np.linspace(1.8,8.2,self.plan['surface_sample_count']),np.linspace(.35,7.4,self.plan['surface_sample_count']),indexing='ij')
        surface=dict(Delta=x.ravel(),omega=y.ravel(),eta=.12)
        self.event('FUNCTION_FIT_START',train_points=416,validation_points=96,final_unobserved=True)
        for t,target in enumerate(self.targets):
            components={}
            for a,channel in enumerate(self.channels):
                selection=activity[target][a]
                if not selection['active']:
                    components[channel]=dict(name=channel,dependency=[],transform='IDENTITY',constant_value=0.,physical_training_rms=selection['coefficient_RMS'],activity_threshold=selection['activity_threshold'])
                    self.m['fit_path'].append(dict(target=target,channel=channel,active=False,status='train_noise_inactive',candidate=False))
                    self.m['validation'].append(dict(target=target,channel=channel,active=False,absolute_coefficient_RMS=float(np.sqrt(np.mean(validation[f'coefficients_{t}'][:,a]**2)))))
                    diagnostic=ContinuousCoefficientFunction(components[channel]);surface_status='inactive_numerical_zero'
                else:
                    cfg=dict(domains={'Delta':[1.8,8.2],'omega':[.35,7.4]},warp_scale=1.,coordinate_warp='identity',coordinate_chart=self.plan['chart'],
                        degree=3,counts=[12,20],lambda_s=smooth['lambda_s'],tau=1e-6,max_condition=1e5,validation_relative_max=.01,validation_q95_max=.05,
                        log_noise_floor=selection['log_noise_floor'])
                    result=fit_coefficient_function(train_x,train[f'coefficients_{t}'][:,a],('Delta','omega'),smooth['transforms'],cfg,
                        dict(spectral=validation_x,coefficients=validation[f'coefficients_{t}'][:,a]),name=channel)
                    write(WORK/f'fit_{target}_{channel}.json',result)
                    for row in result['candidates']:self.m['fit_path'].append(dict(target=target,channel=channel,active=True,**row))
                    selected=result['specification'];all_pass=all_pass and selected is not None
                    self.m['validation'].append(dict(target=target,channel=channel,active=True,passed=selected is not None,selected=result['selected']))
                    if selected is not None:components[channel]=selected;diagnostic=ContinuousCoefficientFunction(selected);surface_status='validation_selected'
                    else:
                        eligible=[r for r in result['candidates'] if r.get('finite') and r.get('parameter_index') is not None]
                        best=min(eligible,key=lambda r:(r['pointwise_q95'],r['relative_l2'],-r['lambda_s'],r['transform']!='IDENTITY')) if eligible else None
                        diagnostic=ContinuousCoefficientFunction(result['parameters'][best['parameter_index']]) if best else None
                        surface_status='unaccepted_diagnostic_only'
                values=diagnostic.predict(surface) if diagnostic is not None else np.full(len(x.ravel()),np.nan)
                for gap,omega,value in zip(surface['Delta'],surface['omega'],values):
                    surface_rows.append(dict(target=target,channel=channel,Delta=float(gap),omega=float(omega),eta=.12,coefficient=float(value) if np.isfinite(value) else None,status=surface_status))
            models[target]=dict(spectral_names=['Delta','omega','eta'],coefficient_names=self.channels,components=components)
        csv_rows(WORK/'coefficient_surface_samples.csv',surface_rows)
        csv_rows(WORK/'coefficient_fit_path.csv',self.m['fit_path']);csv_rows(WORK/'coefficient_validation.csv',self.m['validation']);self.flush()
        self.check('all_active_functions_pass_validation',all_pass)
        payload=dict(status='selection_frozen',models=models,chart=self.plan['chart'],activity=activity,
            design_sha256=sha(WORK/'OPTICAL_T002_SPECTRAL_DESIGN_FREEZE.json'),role_hashes={role:content_hash(self.points(role)) for role in ('train','validation','spectral_final')},
            jet_bank_sha256=content_hash(self.bank),source_hashes=read(WORK/'source_manifest.json'),versions=read(WORK/'versions.json'),
            data_hashes={role:sha(WORK/(role+'_tomography.npz')) for role in ('train','validation')},validation=self.m['validation'],
            spectral_final_unobserved=not self.m['spectral_final_exposed'],periodic_features_labels_unobserved=not self.m['periodic_final_exposed'],
            budget_snapshot=read(ROOT/'workflow/state.json')['cumulative_numerical_subprocess_seconds'],budget_snapshot_excludes_running_command=True,
            current_command_reserved_timeout=24.,config_sha256=sha(ROOT/'configs/OPTICAL_T002.json'))
        self.freeze(SELECTION,payload)
        write(WORK/'frozen_function_models.json',payload)

    def spectral_final(self):
        payload=require_role('spectral_final');points=self.points('spectral_final');data=self.tomography('spectral_final',points)
        coords=raw_coordinates(points);passed=True
        for t,target in enumerate(self.targets):
            predicted=predict_coefficients(payload,target,coords)
            for a,channel in enumerate(self.channels):
                decision=payload['activity'][target][a];measured=data[f'coefficients_{t}'][:,a]
                if decision['active']:
                    metric=continuous_metrics(predicted[:,a],measured,decision['coefficient_RMS'],1e-6)
                    ok=metric['finite'] and metric['relative_l2']<.015 and metric['pointwise_q95']<.075
                    row=dict(target=target,channel=channel,active=True,passed=bool(ok),**metric)
                else:
                    contribution=float(np.sqrt(np.mean((measured[:,None]*data['structures'][:,:,a])**2)))
                    ok=contribution<=decision['inactive_reserved_bound']
                    row=dict(target=target,channel=channel,active=False,measured_contribution_RMS=contribution,threshold=decision['inactive_reserved_bound'],passed=bool(ok),noise_statistics_role='frozen_train')
                self.m['spectral_test'].append(row);passed=passed and ok
        csv_rows(WORK/'coefficient_spectral_test.csv',self.m['spectral_test']);self.flush()
        self.check('all_reserved_coefficients_pass',passed)
        design=require_frozen_record(WORK/'OPTICAL_T002_SPECTRAL_DESIGN_FREEZE.json');bank=from_entries(design['independent_bank_entries'])
        chosen=sorted(points,key=lambda p:(p['Delta'],p['omega']))[:8]
        self.event('FRESH_JET_TRANSFER_START',point_ids=[p['id'] for p in chosen],bank_hash=content_hash(bank))
        for t,target in enumerate(self.targets):
            c=predict_coefficients(payload,target,raw_coordinates(chosen));labels=[];features=[]
            for i,p in enumerate(chosen):
                model,state=local_model(dict(E_lower=-p['Delta']/2,E_upper=p['Delta']/2,omega=p['omega'],eta=.12),bank)
                state=replace(state,group_id=p['id'],split='spectral_final')
                data=build_discovery_dataset(model,OpticalTensorObservable(p['omega'],.12,target),grammar(),[state],{},band_state)
                labels.append(data.raw_labels);features.append(data.structure_matrix)
                prediction=data.structure_matrix@c[i]
                metric=relative(prediction,data.raw_labels)
                ok=metric['relative_l2']<.01 if metric['reference_norm']>=1e-12 else metric['absolute_rms']<=1e-10
                self.m['fresh_jet_transfer'].append(dict(target=target,id=p['id'],Delta=p['Delta'],omega=p['omega'],channels=self.channels,passed=bool(ok),**metric))
            np.savez_compressed(WORK/f'fresh_jet_{target}.npz',labels=np.asarray(labels),structures=np.asarray(features),predicted_coefficients=c)
        csv_rows(WORK/'fresh_jet_transfer.csv',self.m['fresh_jet_transfer']);self.flush()
        self.check('all_fresh_jet_responses_pass',all(r['passed'] for r in self.m['fresh_jet_transfer']))
        self.freeze(CONTINUOUS,dict(**{k:v for k,v in payload.items() if k!='status'},status='functional_learned',selection_freeze_sha256=sha(WORK/SELECTION),
            spectral_test=self.m['spectral_test'],fresh_jet_transfer=self.m['fresh_jet_transfer'],periodic_features_labels_unobserved=True))

    def periodic_final(self):
        payload=require_role('periodic_final');model=OpticalFinalModel();x,y=periodic_grid(32);k=np.stack((x,y),axis=-1)
        self.check('final_model_ids_still_unexposed',not self.m['periodic_final_exposed'])
        for params in self.cfg['final_periodic']['models']:
            self.m['periodic_final_exposed'].append(params['id']);self.event('PERIODIC_FINAL_EXPOSURE_START',model=params['id'],coefficient_freeze_sha256=sha(WORK/CONTINUOUS))
            # No eigenvalues, features or labels of this family are opened before the event/freeze.
            energies=np.linalg.eigvalsh(model.hamiltonian(k,params));gap=energies[...,1]-energies[...,0]
            self.check('final_gap_domain_filling',np.all((gap>=1.8)&(gap<=8.2)) and np.all(energies[...,0]<0) and np.all(energies[...,1]>0),model=params['id'],min_gap=float(gap.min()),max_gap=float(gap.max()))
            for omega in self.cfg['final_periodic']['frequencies']:
                state=PointState(k,params,params['id'],'final',dict(Delta=gap,omega=omega,eta=.12))
                for target in self.targets:
                    observable=OpticalTensorObservable(omega,.12,target)
                    data=build_discovery_dataset(model,observable,grammar(),[state],{},band_state)
                    coords=dict(Delta=gap.ravel(),omega=np.full(gap.size,omega),eta=.12)
                    coefs=predict_coefficients(payload,target,coords);prediction=np.sum(coefs*data.structure_matrix,axis=1)
                    metric=relative(prediction,data.raw_labels,1e-10)
                    near=metric['reference_norm']<1e-10;ok=metric['absolute_rms']<1e-8 if near else metric['relative_l2']<.01
                    row=dict(model=params['id'],target=target,omega=omega,eta=.12,N=32,channels=self.channels,near_zero=near,passed=bool(ok),**metric,
                             mean_raw=float(np.mean(data.raw_labels)),mean_prediction=float(np.mean(prediction)),provenance=data.provenance)
                    self.m['periodic_final'].append(row)
                    np.savez_compressed(WORK/f'final_{params["id"]}_{omega}_{target}.npz',raw=data.raw_labels,prediction=prediction,structures=data.structure_matrix,coefficients=coefs,Delta=gap.ravel())
                self.flush()
        rows=self.m['periodic_final'];eligible=[r['relative_l2'] for r in rows if not r['near_zero']]
        aggregate=float(np.sqrt(np.mean(np.square(eligible)))) if eligible else 0.
        self.m['periodic_summary']=dict(blocks=len(rows),equal_block_relative_RMS=aggregate,
            by_target={t:dict(equal_block_relative_RMS=float(np.sqrt(np.mean([r['relative_l2']**2 for r in rows if r['target']==t and not r['near_zero']]))),blocks=sum(r['target']==t for r in rows)) for t in self.targets})
        csv_rows(WORK/'periodic_final_response_errors.csv',rows);self.flush()
        self.check('all_periodic_final_blocks_pass',len(rows)==20 and all(r['passed'] for r in rows) and aggregate<.005,aggregate=aggregate)
        self.m['status']='READY_FOR_REVIEW'

    def run(self,stage):
        if stage not in STAGES:raise ValueError('Unknown stage')
        if (WORK/'STOP.json').exists():raise PermissionError('Prior STOP requires review; no further experiment')
        if stage in self.m['completed_stages']:raise PermissionError('Reuse completed stage')
        index=STAGES.index(stage)
        if self.m['completed_stages']!=list(STAGES[:index]):raise PermissionError('Prerequisite stages are incomplete')
        try:
            for name,digest in read(WORK/'source_manifest.json').items():
                if sha(ROOT/name)!=digest:raise RuntimeError('Frozen execution source changed: '+name)
            self.event('STAGE_START',stage=stage)
            getattr(self,stage)();self.m['completed_stages'].append(stage)
            self.event('STAGE_COMPLETE',stage=stage);self.flush();return 0
        except Exception as exc:
            scientific=isinstance(exc,ScientificStop)
            self.m.update(status='FAILED',failed_stage=stage,error=repr(exc),scientific_stop=scientific,traceback=traceback.format_exc())
            self.flush();write(WORK/'STOP.json',dict(stage=stage,error=repr(exc),scientific_stop=scientific))
            print(self.m['traceback'],flush=True);return 1


if __name__=='__main__':raise SystemExit(FunctionalTask().run(sys.argv[1]))
