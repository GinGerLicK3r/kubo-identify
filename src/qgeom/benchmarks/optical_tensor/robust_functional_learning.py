"""Prospectively frozen OPTICAL_T002R orchestration; no new optical solver."""
from dataclasses import replace
from datetime import datetime,timezone
import json
import os
from pathlib import Path
import sys
import traceback
import unittest
import numpy as np
from scipy.stats import qmc
from qgeom.core.model import PointState
from qgeom.core.domain import periodic_grid
from qgeom.discovery.pipeline import build_discovery_dataset
from qgeom.discovery.tomography import tomograph_coefficients
from qgeom.discovery.coordinate_charts import AffineMonotoneChart
from qgeom.discovery.smooth_coeff import (fit_coefficient_function,ContinuousCoefficientFunction,
    rerank_coefficient_candidates)
from qgeom.validation.freeze import freeze_record,require_frozen_record
from qgeom.validation.provenance import content_hash
from qgeom.validation.metrics import continuous_metrics
from qgeom.validation.response_gates import (training_response_floor,coefficient_response_metrics,
    grouped_response_metrics,response_candidate_key)
from .observable import OpticalTensorObservable
from .structures import grammar,band_state,channel_metadata
from .models import local_model
from .final_models import OpticalFinalModel,analytic_bounds
from .functional_learning import read,write,sha,csv_rows,from_entries,raw_coordinates,relative,predict_coefficients

ROOT=Path(__file__).resolve().parents[4]
WORK=ROOT/'workflow/work/OPTICAL_T002R'
OLD=ROOT/'workflow/outbox/OPTICAL_T002'
DESIGN='OPTICAL_T002R_SPECTRAL_DESIGN_FREEZE.json'
ACTIVITY='OPTICAL_T002R_TRAIN_FREEZE.json'
SELECTION='OPTICAL_T002R_SELECTION_FREEZE.json'
CONTINUOUS='OPTICAL_T002R_CONTINUOUS_FUNCTION_FREEZE.json'
STAGES=('prepare_train','validation','fit_12x20','fit_14x24','fit_16x28','select','spectral_final','fresh_jet','periodic_final')


class ScientificStop(RuntimeError): pass


def stage_access(role,work=WORK):
    """Reserved-role authorization is separate from the historical T002 STOP."""
    work=Path(work)
    if (work/'STOP.json').exists(): raise PermissionError('This task has stopped for review')
    require_frozen_record(work/DESIGN)
    if role=='train': return None
    if role=='validation': return require_frozen_record(work/ACTIVITY)
    if role=='spectral_final': return require_frozen_record(work/SELECTION)
    if role=='fresh_jet':
        result=require_frozen_record(work/'OPTICAL_T002R_SPECTRAL_PASS.json')
        if not result['passed']: raise PermissionError('Spectral final did not pass')
        return require_frozen_record(work/SELECTION)
    if role=='periodic_final':
        result=require_frozen_record(work/CONTINUOUS)
        if result['status']!='functional_learned': raise PermissionError('Continuous gate incomplete')
        return result
    raise ValueError('Unknown role')


def load_arrays(path):
    with np.load(path) as data: return {k:data[k] for k in data.files}


class RobustTask:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!='OPTICAL_T002R' or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
            raise PermissionError('Use the separate accounted T002R runner')
        self.cfg=read(ROOT/'configs/OPTICAL_T002R.json');self.plan=read(WORK/'PLAN.json')
        self.out=Path(os.environ['QGEOM_OUTPUT_DIR'])
        self.targets=self.cfg['source']['targets'];self.channels=grammar().names
        self.bank=from_entries(read(ROOT/'workflow/outbox/OPTICAL_T001/LOCAL_DESIGN_FREEZE.json')['payload']['entries'])
        self.m=read(WORK/'metrics.json') if (WORK/'metrics.json').exists() else dict(task_id='OPTICAL_T002R',version='1.0',
            status='IMPLEMENTING',completed_stages=[],events=[],checks=[],tomography=[],activity=[],
            candidate_summary=[],spectral_coefficients=[],spectral_response=[],fresh_jet=[],periodic_final=[],
            exposed_roles=[],periodic_models_exposed=[],source_answer_compared=False)

    def flush(self): write(WORK/'metrics.json',self.m)
    def event(self,event,**details):
        row=dict(event=event,utc=datetime.now(timezone.utc).isoformat(),**details)
        self.m['events'].append(row)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(row)+'\n');f.flush();os.fsync(f.fileno())
        self.flush();print(event,flush=True)
    def check(self,name,passed,**details):
        self.m['checks'].append(dict(name=name,passed=bool(passed),**details));self.flush()
        if not passed: raise ScientificStop('Fixed gate failed: '+name)
    def freeze(self,name,payload):
        rec=freeze_record(WORK/name,payload)
        self.event('FROZEN',file=name,sha256=sha(WORK/name),payload_hash=rec['sha256']);return rec
    def points(self,role):
        return [p for p in require_frozen_record(WORK/DESIGN)['points'] if p['role']==role]

    def freeze_design(self):
        original=require_frozen_record(OLD/'OPTICAL_T002_SPECTRAL_DESIGN_FREEZE.json')
        self.check('same_six_channels',self.channels==self.cfg['structures'])
        self.check('same_unopened_periodic_parameters',self.cfg['final_periodic']['models']==original['final_models']['models'])
        self.check('same_periodic_grid_and_frequencies',self.cfg['final_periodic']['grid_N']==32 and
            self.cfg['final_periodic']['frequencies']==original['final_models']['frequencies'])
        self.check('original_bank_hash',content_hash(self.bank)==original['T001_bank_sha256'])
        old_sources=read(OLD/'source_manifest.json')
        for name in self.plan['unchanged_paths']:
            self.check('unchanged:'+name,sha(ROOT/name)==old_sources[name])
        oldpoints=original['points'];used={tuple(np.round([p['Delta'],p['omega']],14)) for p in oldpoints}
        historical=[dict(p,task='OPTICAL_T002',historical_only=p['role']=='spectral_final') for p in oldpoints]
        for i,p in enumerate(read(ROOT/'configs/OPTICAL_T001.json')['spectral_exposed']):
            key=tuple(np.round([p['E_upper']-p['E_lower'],p['omega']],14));used.add(key)
            historical.append(dict(id=f'T001_calibration_{i}',Delta=key[0],omega=key[1],task='OPTICAL_T001',historical_only=True))
        points=[]
        for p in oldpoints:
            if p['role'] in ('train','validation'):
                points.append(dict(p,id='reused_T002_'+p['id'],role='train',source_role=p['role'],source_id=p['id'],origin='reused_T002'))
        rejected=[];streams=[];new=self.cfg['new_design']
        for role,key in [('train','additional_train'),('validation','fresh_validation'),('spectral_final','fresh_spectral_final')]:
            cfg=new[key]
            for component,seed in zip(('uniform','broad_focus','tight_focus'),cfg['seeds']):
                sequence=qmc.Sobol(2,scramble=True,seed=seed).random_base2(self.plan['sobol_power'])
                accepted=0
                for index,unit in enumerate(sequence):
                    if component=='uniform':gap=1.8+6.4*unit[0];omega=.35+7.05*unit[1]
                    else:
                        span=new[component]['omega_minus_Delta'];gap=2.+4.8*unit[0];omega=gap+span[0]+(span[1]-span[0])*unit[1]
                    coordinate=tuple(np.round([gap,omega],14));reason=None
                    if not .35<=omega<=7.4:reason='outside_domain'
                    elif coordinate in used:reason='duplicate_of_prior_or_current_coordinate_round14'
                    if reason:
                        rejected.append(dict(role=role,component=component,seed=seed,stream_index=index,Delta=gap,omega=omega,reason=reason));continue
                    used.add(coordinate)
                    points.append(dict(id=f'T002R_{role}_{component}_{accepted:03d}',role=role,component=component,
                        seed=seed,stream_index=index,Delta=float(gap),omega=float(omega),eta=.12,origin='new_T002R'))
                    accepted+=1
                    if accepted==cfg[component]:break
                self.check('fixed_stream_count',accepted==cfg[component],role=role,component=component)
                streams.append(dict(role=role,component=component,seed=seed,generated=len(sequence),consumed=index+1,accepted=accepted))
        counts={role:sum(p['role']==role for p in points) for role in ('train','validation','spectral_final')}
        self.check('exact_splits',counts==dict(train=736,validation=128,spectral_final=96),counts=counts)
        independent_ids=[p['id'] for component in ('uniform','broad_focus','tight_focus') for p in
            sorted([p for p in points if p['role']=='spectral_final' and p['component']==component],key=lambda p:p['stream_index'])[:8]]
        entries=np.random.default_rng(20261204).uniform(-1,1,(16,2,4))
        bounds={p['id']:analytic_bounds(p) for p in self.cfg['final_periodic']['models']}
        self.check('analytic_domain_bounds',all(v['gap_lower']>=1.8 and v['gap_upper']<=8.2 and v['globally_insulating'] for v in bounds.values()))
        self.freeze(DESIGN,dict(points=points,counts=counts,streams=streams,rejected=rejected,old_exposure_registry=historical,
            original_bank_sha256=content_hash(self.bank),subsets=self.cfg['tomography']['subsets'],channels=channel_metadata(),
            independent_bank_entries=entries,independent_bank_seed=20261204,independent_bank_sha256=content_hash(from_entries(entries)),
            independent_point_ids=independent_ids,chart=self.plan['chart'],config=self.cfg,config_sha256=sha(ROOT/'configs/OPTICAL_T002R.json'),
            plan_sha256=sha(WORK/'PLAN.json'),source_manifest_sha256=sha(WORK/'source_manifest.json'),
            final_model_source_sha256=sha(ROOT/'src/qgeom/benchmarks/optical_tensor/final_models.py'),
            analytic_bounds=bounds,new_labels_observed=False))
        csv_rows(WORK/'spectral_points.csv',points);csv_rows(WORK/'coordinate_rejections.csv',rejected)
        write(WORK/'historical_exposure_registry.json',dict(points=historical,
            old_independent_jet_point_ids=read(ROOT/'workflow/state.json')['exposure_records_by_task']['OPTICAL_T002']['independent_jet_point_ids'],
            old_reserved_used_for_fitting_or_ranking=False,periodic_models_unexposed=['OPT_F1','OPT_F2']))

    def tomography(self,role,points):
        stage_access(role)
        path=WORK/(role+'_new_tomography.npz')
        if path.exists():raise PermissionError('Reuse saved stage; no duplicate measurements')
        self.m['exposed_roles'].append(role)
        self.event('LABEL_EXPOSURE_START',role=role,point_ids=[p['id'] for p in points])
        output={};records=[];provenance=[]
        for t,target in enumerate(self.targets):
            labels=[];structures=[];sigma=[]
            for p in points:
                model,state=local_model(dict(E_lower=-p['Delta']/2,E_upper=p['Delta']/2,omega=p['omega'],eta=.12),self.bank)
                state=replace(state,group_id=p['id'],split=role)
                observable=OpticalTensorObservable(p['omega'],.12,target)
                data=build_discovery_dataset(model,observable,grammar(),[state],{},band_state)
                labels.append(data.raw_labels);structures.append(data.structure_matrix)
                if t==0:sigma.append(observable.last_response['sigma'])
                provenance.append(dict(id=p['id'],target=target,**data.provenance))
            labels=np.asarray(labels);g=np.asarray(structures);scales=np.sqrt(np.mean(g*g,axis=1))
            self.check('positive_scales',np.isfinite(scales).all() and np.all(scales>0),role=role,target=target)
            normalized=g/scales[:,None,:];coords=raw_coordinates(points);coords['eta']=np.full(len(points),.12)
            result=tomograph_coefficients(labels,normalized,coords,[p['id'] for p in points],dict(subsets=self.cfg['tomography']['subsets'],
                max_condition=100.,max_residual=1e-10,max_subset_discrepancy=1e-8,near_zero_norm=1e-12))
            c=result.coefficients/scales;sub=result.subset_coefficients/scales[:,None,:]
            output[f'labels_{t}']=labels;output[f'coefficients_{t}']=c;output[f'subsets_{t}']=sub
            if t==0:output.update(structures=g,scales=scales,complex_sigma=np.asarray(sigma))
            else:self.check('identical_six_structures',np.array_equal(g,output['structures']),role=role)
            for i,check in enumerate(result.checks):
                physical=relative(g[i]@c[i],labels[i])
                halves=[relative(x,c[i]) for x in sub[i]]
                records.append(dict(role=role,target=target,id=points[i]['id'],Delta=points[i]['Delta'],omega=points[i]['omega'],
                    **check,physical_reconstruction=physical,full_vs_half_physical=halves,
                    column_scales=scales[i],coefficients=c[i],subset_coefficients=sub[i],channels=self.channels))
        output.update(Delta=np.array([p['Delta'] for p in points]),omega=np.array([p['omega'] for p in points]))
        np.savez_compressed(path,**output)
        write(WORK/(role+'_new_tomography_manifest.json'),dict(sha256=sha(path),points_hash=content_hash(points),
            source_hashes={p:sha(ROOT/p) for p in self.plan['tomography_identity_paths']},provenance=provenance))
        self.m['tomography'].extend(records);self.flush()
        csv_rows(WORK/'new_six_channel_tomography.csv',self.m['tomography'])
        for row in records:
            passed=(row['accepted'] and max([row['condition'],*row['subset_conditions']])<=100 and
                row['physical_reconstruction']['tested_value']<=1e-10 and all(x['tested_value']<=1e-8 for x in row['full_vs_half_physical']))
            # Accumulate without rewriting the entire evidence on every passing row.
            self.m['checks'].append(dict(name='tomography_gates',passed=bool(passed),role=role,target=row['target'],id=row['id']))
            if not passed:self.flush();raise ScientificStop('Fixed tomography gate failed: '+row['id'])
        self.flush();return output

    def reuse_training(self,added):
        oldpoints=require_frozen_record(OLD/'OPTICAL_T002_SPECTRAL_DESIGN_FREEZE.json')['points'];chunks=[];cache=[]
        for role in ('train','validation'):
            path=OLD/(role+'_tomography.npz');meta=read(OLD/(role+'_tomography_manifest.json'))
            self.check('cache_bytes:'+role,sha(path)==meta['sha256'])
            self.check('cache_points:'+role,content_hash([p for p in oldpoints if p['role']==role])==meta['identity']['points_hash'])
            self.check('cache_bank:'+role,meta['identity']['bank_hash']==content_hash(self.bank))
            self.check('cache_sources:'+role,all(sha(ROOT/p)==h for p,h in meta['identity']['physics_hashes'].items()))
            values=load_arrays(path);self.check('cache_size:'+role,len(values['Delta'])==dict(train=416,validation=96)[role])
            chunks.append(values);cache.append(dict(role=role,used_as='previously_exposed_train',path=str(path.relative_to(ROOT)),sha256=sha(path),manifest_sha256=sha(OLD/(role+'_tomography_manifest.json'))))
        # Original cache column/row ordering is retained exactly; source IDs are in the design.
        chunks.append(added);pooled={k:np.concatenate([x[k] for x in chunks],axis=0) for k in chunks[0]}
        points=self.points('train');self.check('pooled_order',np.array_equal(pooled['Delta'],[p['Delta'] for p in points]) and np.array_equal(pooled['omega'],[p['omega'] for p in points]))
        np.savez_compressed(WORK/'train_pooled.npz',**pooled)
        write(WORK/'cache_reuse.json',dict(caches=cache,new_points=224,total_points=736,pooled_sha256=sha(WORK/'train_pooled.npz'),
            original_cache_bytes_recomputed=False,old_reserved_imported=False))
        return pooled

    def prepare_train(self):
        self.freeze_design()
        suite=unittest.defaultTestLoader.discover(str(ROOT/'tests'),pattern='test_optical_robust_functions.py')
        result=unittest.TextTestRunner(verbosity=2).run(suite)
        self.m['generic_tests']=dict(run=result.testsRun,failures=len(result.failures),errors=len(result.errors));self.flush()
        if not result.wasSuccessful():raise RuntimeError('Generic integrity suite failed; original output retained')
        added=self.tomography('train',[p for p in self.points('train') if p['origin']=='new_T002R'])
        data=self.reuse_training(added);activities={};floors={}
        for t,target in enumerate(self.targets):
            c=data[f'coefficients_{t}'];sub=data[f'subsets_{t}'];g=data['structures']
            amplitude=np.sqrt(np.mean((c[:,None,:]*g)**2,axis=(0,1)))
            noise=np.sqrt(np.mean(((sub[:,0]-sub[:,1])[:,None,:]*g)**2,axis=(0,1)))
            maximum=float(amplitude.max());rows=[]
            for a,channel in enumerate(self.channels):
                threshold=max(100*noise[a],1e-8*maximum)
                rows.append(dict(target=target,channel=channel,active=bool(amplitude[a]>threshold),
                    contribution_RMS=float(amplitude[a]),noise_contribution_RMS=float(noise[a]),activity_threshold=float(threshold),
                    coefficient_RMS=float(np.sqrt(np.mean(c[:,a]**2))),log_noise_floor=float(100*np.sqrt(np.mean((sub[:,0,a]-sub[:,1,a])**2))),
                    inactive_reserved_bound=float(max(100*noise[a],1e-7*maximum)),decision_role='pooled_train_only'))
            self.m['activity'].extend(rows);activities[target]=rows
            floors[target]=training_response_floor(data[f'labels_{t}'],1e-10)
        csv_rows(WORK/'channel_activity.csv',self.m['activity'])
        self.freeze(ACTIVITY,dict(activities=activities,response_floors=floors,train_data_sha256=sha(WORK/'train_pooled.npz'),
            plan_sha256=sha(WORK/'PLAN.json'),validation_unobserved=True,fresh_spectral_final_unobserved=True))
        for target,rows in activities.items():
            self.check('exactly_one_data_selected_active_coefficient',sum(r['active'] for r in rows)==1,target=target)

    def validation(self): self.tomography('validation',self.points('validation'))

    def fit_resolution(self,counts):
        activity=stage_access('validation');train=load_arrays(WORK/'train_pooled.npz');val=load_arrays(WORK/'validation_new_tomography.npz')
        train_x=raw_coordinates(self.points('train'));val_x=raw_coordinates(self.points('validation'))
        ids=[p['id'] for p in self.points('validation')];path=[];rows=[]
        for t,target in enumerate(self.targets):
            a=next(i for i,row in enumerate(activity['activities'][target]) if row['active']);channel=self.channels[a]
            cfg=dict(domains={'Delta':[1.8,8.2],'omega':[.35,7.4]},warp_scale=1.,coordinate_warp='identity',coordinate_chart=self.plan['chart'],
                degree=3,counts=counts,lambda_s=self.cfg['smooth_candidates']['lambda_s'],tau=1e-6,max_condition=1e5,
                validation_relative_max=.01,validation_q95_max=.05,log_noise_floor=activity['activities'][target][a]['log_noise_floor'])
            # Coefficient-only acceptance flags are legacy diagnostics, never the revision's selector.
            fitted=fit_coefficient_function(train_x,train[f'coefficients_{t}'][:,a],('Delta','omega'),['IDENTITY','LOG_FIXED_SIGN'],cfg,
                dict(spectral=val_x,coefficients=val[f'coefficients_{t}'][:,a]),name=channel)
            def evaluator(spec):
                coefficients=np.zeros((len(ids),6));coefficients[:,a]=ContinuousCoefficientFunction(spec).predict(val_x)
                return coefficient_response_metrics(val[f'labels_{t}'],val['structures'],coefficients,ids,
                    activity['response_floors'][target],.008,.004)
            ranked=rerank_coefficient_candidates(fitted,evaluator,response_candidate_key,kkt_tolerance=self.plan['kkt_tolerance'])
            result=dict(target=target,channel=channel,basis_counts=counts,legacy_coefficient_diagnostics=fitted,**ranked)
            write(WORK/f'candidates_{target}_{counts[0]}x{counts[1]}.json',result)
            for row in ranked['candidates']:
                identifier=f'{target}_{counts[0]}x{counts[1]}_{row["transform"]}_{row["lambda_s"]}'
                metric=row.get('response_validation')
                record={k:v for k,v in row.items() if k!='response_validation'}
                record.update(target=target,channel=channel,candidate_id=identifier,basis_counts=counts,
                    max_response_error=metric['maximum'] if metric else None,response_RMS=metric['equal_group_rms'] if metric else None)
                path.append(record)
                if metric:
                    rows.extend(dict(target=target,channel=channel,channels=self.channels,candidate_id=identifier,**group) for group in metric['groups'])
        write(WORK/f'path_{counts[0]}x{counts[1]}.json',path)
        csv_rows(WORK/f'validation_responses_{counts[0]}x{counts[1]}.csv',rows)
        self.m['candidate_summary'].extend(path);self.flush()
        csv_rows(WORK/'complete_candidate_path.csv',self.m['candidate_summary'])

    def select(self):
        activity=stage_access('validation');models={};selected=[];all_ok=True
        for target in self.targets:
            pool=[]
            for counts in self.cfg['smooth_candidates']['basis_counts']:
                result=read(WORK/f'candidates_{target}_{counts[0]}x{counts[1]}.json')
                for row in result['candidates']:
                    if row['response_acceptable']:pool.append((row,result['parameters'][row['parameter_index']]))
            if not pool:all_ok=False;continue
            row,spec=min(pool,key=lambda pair:response_candidate_key(pair[0]))
            components={r['channel']:dict(name=r['channel'],dependency=[],transform='IDENTITY',constant_value=0.,
                physical_training_rms=r['coefficient_RMS'],activity_threshold=r['activity_threshold']) for r in activity['activities'][target]}
            components[spec['name']]=spec
            models[target]=dict(spectral_names=['Delta','omega','eta'],coefficient_names=self.channels,components=components)
            selected.append(dict(target=target,channel=spec['name'],basis_counts=spec['spline']['counts'],**row))
        write(WORK/'validation_selection.json',dict(all_targets_passed=all_ok,selected=selected,ranking='worst_response,RMS,parameter_count,-lambda,lexical_transform'))
        self.m['selected']=selected;self.flush()
        self.check('both_targets_have_eligible_robust_model',all_ok)
        self.freeze(SELECTION,dict(status='validation_selected',models=models,chart=self.plan['chart'],activity=activity,
            design_sha256=sha(WORK/DESIGN),design=require_frozen_record(WORK/DESIGN),
            source_hashes=read(WORK/'source_manifest.json'),config_sha256=sha(ROOT/'configs/OPTICAL_T002R.json'),versions=read(WORK/'versions.json'),
            train_data_sha256=sha(WORK/'train_pooled.npz'),validation_data_sha256=sha(WORK/'validation_new_tomography.npz'),
            cache_reuse=read(WORK/'cache_reuse.json'),all_candidates=self.m['candidate_summary'],selected=selected,
            candidate_file_hashes={p.name:sha(p) for p in sorted(WORK.glob('candidates_*.json'))},
            budget_snapshot=read(ROOT/'workflow/state.json')['per_task_consumption']['OPTICAL_T002R'],
            budget_snapshot_excludes_running_command=True,reserved_command_timeout=self.plan['command_timeout'],
            spectral_final_unobserved=True,independent_jet_unobserved=True,periodic_unobserved=True))
        write(WORK/'frozen_function_models.json',models)

    def spectral_final(self):
        payload=stage_access('spectral_final');points=self.points('spectral_final');data=self.tomography('spectral_final',points)
        ids=[p['id'] for p in points];ok=True
        for t,target in enumerate(self.targets):
            c=predict_coefficients(payload,target,raw_coordinates(points))
            for a,row in enumerate(payload['activity']['activities'][target]):
                if row['active']:
                    metric=continuous_metrics(c[:,a],data[f'coefficients_{t}'][:,a],row['coefficient_RMS'])
                    passed=metric['finite'] and metric['relative_l2']<.01
                    self.m['spectral_coefficients'].append(dict(target=target,channel=row['channel'],active=True,passed=bool(passed),**metric))
                else:
                    contribution=float(np.sqrt(np.mean((data[f'coefficients_{t}'][:,None,a]*data['structures'][:,:,a])**2)))
                    passed=contribution<=row['inactive_reserved_bound']
                    self.m['spectral_coefficients'].append(dict(target=target,channel=row['channel'],active=False,passed=bool(passed),
                        contribution_RMS=contribution,threshold=row['inactive_reserved_bound']))
                ok=ok and passed
            metric=coefficient_response_metrics(data[f'labels_{t}'],data['structures'],c,ids,payload['activity']['response_floors'][target],.01)
            self.m['spectral_response'].extend(dict(target=target,channels=self.channels,**r) for r in metric['groups']);ok=ok and metric['acceptable']
        csv_rows(WORK/'spectral_final_coefficient_errors.csv',self.m['spectral_coefficients'])
        csv_rows(WORK/'spectral_final_response_errors.csv',self.m['spectral_response']);self.flush()
        self.check('all_new_spectral_final_gates',ok)
        self.freeze('OPTICAL_T002R_SPECTRAL_PASS.json',dict(passed=True,selection_sha256=sha(WORK/SELECTION),
            coefficient_errors=self.m['spectral_coefficients'],responses=self.m['spectral_response'],independent_jet_unobserved=True))

    def fresh_jet(self):
        payload=stage_access('fresh_jet');design=require_frozen_record(WORK/DESIGN)
        by_id={p['id']:p for p in self.points('spectral_final')};points=[by_id[i] for i in design['independent_point_ids']]
        bank=from_entries(design['independent_bank_entries']);ids=[p['id'] for p in points]
        self.event('INDEPENDENT_JET_EXPOSURE_START',point_ids=ids,bank_hash=content_hash(bank))
        for target in self.targets:
            labels=[];structures=[];c=predict_coefficients(payload,target,raw_coordinates(points))
            for p in points:
                model,state=local_model(dict(E_lower=-p['Delta']/2,E_upper=p['Delta']/2,omega=p['omega'],eta=.12),bank)
                data=build_discovery_dataset(model,OpticalTensorObservable(p['omega'],.12,target),grammar(),[replace(state,group_id=p['id'],split='fresh_jet')],{},band_state)
                labels.append(data.raw_labels);structures.append(data.structure_matrix)
            metric=coefficient_response_metrics(labels,structures,c,ids,payload['activity']['response_floors'][target],.01)
            self.m['fresh_jet'].extend(dict(target=target,channels=self.channels,**r) for r in metric['groups'])
            np.savez_compressed(WORK/f'fresh_jet_{target}.npz',labels=labels,structures=structures,coefficients=c)
        rows=self.m['fresh_jet'];rms=float(np.sqrt(np.mean([r['gate_score']**2 for r in rows]))) if all(r['finite'] for r in rows) else None
        self.m['fresh_jet_RMS']=rms;csv_rows(WORK/'fresh_jet_transfer.csv',rows);self.flush()
        self.check('all_fresh_jet_gates',len(rows)==48 and all(r['passed'] for r in rows) and rms<.005)
        self.freeze(CONTINUOUS,dict(**{k:v for k,v in payload.items() if k!='status'},status='functional_learned',
            selection_sha256=sha(WORK/SELECTION),spectral_pass_sha256=sha(WORK/'OPTICAL_T002R_SPECTRAL_PASS.json'),
            independent_jet_errors=rows,independent_jet_RMS=rms,periodic_unobserved=True))

    def periodic_final(self):
        payload=stage_access('periodic_final');model=OpticalFinalModel();x,y=periodic_grid(32);k=np.stack((x,y),axis=-1)
        for params in self.cfg['final_periodic']['models']:
            self.m['periodic_models_exposed'].append(params['id']);self.event('PERIODIC_EXPOSURE_START',model=params['id'],freeze_sha256=sha(WORK/CONTINUOUS))
            energies=np.linalg.eigvalsh(model.hamiltonian(k,params));gap=energies[...,1]-energies[...,0]
            self.check('periodic_domain_and_filling',np.all((gap>=1.8)&(gap<=8.2)) and np.all(energies[...,0]<0) and np.all(energies[...,1]>0),model=params['id'])
            for omega in self.cfg['final_periodic']['frequencies']:
                state=PointState(k,params,params['id'],'final',dict(Delta=gap,omega=omega,eta=.12))
                for target in self.targets:
                    data=build_discovery_dataset(model,OpticalTensorObservable(omega,.12,target),grammar(),[state],{},band_state)
                    c=predict_coefficients(payload,target,dict(Delta=gap.ravel(),omega=np.full(gap.size,omega),eta=.12))
                    pred=np.sum(c*data.structure_matrix,axis=1)
                    metric=grouped_response_metrics(data.raw_labels[None,:],pred[None,:],[params['id']+'_'+str(omega)],payload['activity']['response_floors'][target],.01)
                    self.m['periodic_final'].append(dict(model=params['id'],omega=omega,target=target,N=32,channels=self.channels,**metric['groups'][0]))
                    np.savez_compressed(WORK/f'periodic_{params["id"]}_{omega}_{target}.npz',raw=data.raw_labels,prediction=pred,structures=data.structure_matrix,coefficients=c,Delta=gap.ravel())
            self.flush()
        rows=self.m['periodic_final'];finite=all(r['finite'] for r in rows)
        rms=float(np.sqrt(np.mean([r['gate_score']**2 for r in rows]))) if finite else None
        self.m['periodic_summary']=dict(equal_block_RMS=rms,by_target={t:dict(worst=max(r['gate_score'] for r in rows if r['target']==t),
            equal_block_RMS=float(np.sqrt(np.mean([r['gate_score']**2 for r in rows if r['target']==t])))) for t in self.targets} if finite else {})
        csv_rows(WORK/'periodic_final_response_errors.csv',rows);self.flush()
        self.check('all_periodic_gates',len(rows)==20 and all(r['passed'] for r in rows) and rms<.005)
        self.m['status']='READY_FOR_REVIEW'

    def run(self,stage):
        if (WORK/'STOP.json').exists():raise PermissionError('Prior T002R STOP: review required')
        if stage not in STAGES or self.m['completed_stages']!=list(STAGES[:STAGES.index(stage)]):raise PermissionError('Wrong stage or completed stage')
        try:
            for p,h in read(WORK/'source_manifest.json').items():
                if sha(ROOT/p)!=h:raise RuntimeError('Frozen execution source changed: '+p)
            self.event('STAGE_START',stage=stage)
            if stage.startswith('fit_'):self.fit_resolution([int(x) for x in stage[4:].split('x')])
            else:getattr(self,stage)()
            self.m['completed_stages'].append(stage);self.event('STAGE_COMPLETE',stage=stage);self.flush();return 0
        except Exception as exc:
            self.m.update(status='FAILED',failed_stage=stage,error=repr(exc),scientific_stop=isinstance(exc,ScientificStop),traceback=traceback.format_exc())
            self.flush();write(WORK/'STOP.json',dict(stage=stage,error=repr(exc),scientific_stop=isinstance(exc,ScientificStop)))
            print(self.m['traceback'],flush=True);return 1


if __name__=='__main__':raise SystemExit(RobustTask().run(sys.argv[1]))
