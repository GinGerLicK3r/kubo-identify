"""T003R2: reuse coefficient tomography, select dependencies, gate held-out work."""
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import traceback
import numpy as np
import qgeom.observables.kubo as kubo; import qgeom.benchmarks.mitscherling_dc.mits_dc_model as mits_dc_model
from qgeom.benchmarks.mitscherling_dc.features import band_geometry
from qgeom.core.domain import periodic_grid
from qgeom.core.quadrature import EnergyQuadrature
from qgeom.discovery.tomography import coefficient_tomography
from qgeom.discovery.coefficient_table import coefficient_errors
from qgeom.discovery.dependency import select_spectral_dependencies, DependencyCoefficientModel, invariance_diagnostics
from qgeom.benchmarks.mitscherling_dc.mits_dc_tomography_run import local_jets, local_structures, read, sha, write, table, ScientificStop

ROOT=Path(__file__).resolve().parents[4]; TASK='MITS_DC_T003R2'; WORK=ROOT/'workflow/work'/TASK
SOURCE_FILES=['src/qgeom/'+n+'.py' for n in ('__init__','spectral_dependencies','mits_dc_dependencies_run',
    'tomography','coefficient_table','mits_dc_tomography_run','spline_basis','geometry','dc_features','kubo',
    'spectral','quadrature','mits_dc_model','q1_geometry','physics','q1_discovery_model')]
SOURCE_FILES+=['tests/test_mits_dc_dependencies.py','scripts/run_task.py','scripts/run_support.py',
    'scripts/prepare_mits_dc_dependencies.py','configs/MITS_DC_T003R2.json','workflow/inbox/MITS_DC_T003R2.md']

def require_freeze(path):
    if not Path(path).is_file(): raise PermissionError('Reserved evaluation requires '+Path(path).name)

class Experiment:
    def __init__(self,output,stage):
        self.output=Path(output); self.stage=stage; self.plan=read(WORK/'prepared_plan.json'); self.cfg=self.plan['config']
        self.split=read(WORK/'SPECTRAL_SPLIT_FREEZE.json')
        self.m=read(WORK/'scientific_state.json') if (WORK/'scientific_state.json').exists() else dict(task_id=TASK,
            status='RUNNING',completed_stages=[],checks=[],required_failures=[],events=[],dependency_candidates=[],
            dependency_selection=[],invariance=[],spectral_checks=[],coefficient_spectral_test=[],response_errors=[],
            blocks={},raw_train_validation_labels=0,raw_spectral_final_labels=0,raw_global_blocks=0,
            source_answer_used=False,source_blind_claim=False)

    def flush(self): write(WORK/'scientific_state.json',self.m); write(self.output/'metrics.json',self.m)
    def event(self,event,**extra):
        row=dict(utc=datetime.now(timezone.utc).isoformat(),event=event,stage=self.stage,**extra)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as stream:
            stream.write(json.dumps(row)+'\n'); stream.flush(); os.fsync(stream.fileno())
        self.m['events'].append(row); print(event,extra,flush=True)
    def check(self,name,passed,**details):
        row=dict(stage=self.stage,name=name,passed=bool(passed),**details); self.m['checks'].append(row)
        if not passed: self.m['required_failures'].append(row); raise ScientificStop('Required check failed: '+name)

    def parent(self,name):
        row=self.plan['reused_files'][name]; path=ROOT/row['path']; assert sha(path)==row['sha256'],name
        return path

    def integrity(self):
        assert os.environ['QGEOM_TASK_ID']==TASK and os.environ['QGEOM_ACCOUNTED_RUN']
        assert self.stage not in self.m['completed_stages'] and not (WORK/'STOP.json').exists()
        assert sha(ROOT/f'configs/{TASK}.json')==self.plan['config_sha256']
        assert sha(WORK/'SPECTRAL_SPLIT_FREEZE.json')==self.plan['split_sha256']
        for name,digest in self.plan['protected_sha256'].items(): assert sha(ROOT/name)==digest,name
        for name in self.plan['reused_files']: self.parent(name)
        sources={name:sha(ROOT/name) for name in SOURCE_FILES}
        if (WORK/'source_manifest.json').exists(): assert sources==read(WORK/'source_manifest.json'),'Source changed after freeze'
        else:
            write(WORK/'source_manifest.json',sources)
            for name in SOURCE_FILES:
                dst=WORK/'executed_source'/name; dst.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(ROOT/name,dst)
            self.event('SOURCE_CONFIGURATION_AND_REUSED_SPLIT_FROZEN',source_sha256=sha(WORK/'source_manifest.json'),split_sha256=self.plan['split_sha256'])
        for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_THREAD_LIMIT'): assert os.environ[name]=='2'
        for name,key in [('DEPENDENCY_SELECTION_FREEZE.json','dependency_freeze_sha256'),('COEFFICIENT_FUNCTION_FREEZE.json','coefficient_freeze_sha256')]:
            if (WORK/name).exists():
                assert sha(WORK/name)==self.m[key]
                assert sha(WORK/'frozen_dependency_model.json')==read(WORK/name)['model_sha256']

    def exposed_data(self):
        with np.load(self.parent('tomography_train_validation.npz'),allow_pickle=False) as data:
            spectra=data['spectral']; values=data['coefficients']; ids=data['point_ids']
        roles={p['point_id']:p['split'] for p in self.split['points']}; result={}
        assert all(roles[int(i)]!='spectral_final' for i in ids)
        for role in ('train','validation'):
            mask=np.array([roles[int(i)]==role for i in ids]); sub=values[mask]
            result[role]=dict(spectral={n:spectra[mask,j] for j,n in enumerate(self.cfg['spectral_names'])},coefficients=sub,
                array_sha256=hashlib.sha256(spectra[mask].tobytes()+sub.tobytes()+ids[mask].tobytes()).hexdigest())
        result['exposed']=dict(spectral={n:spectra[:,j] for j,n in enumerate(self.cfg['spectral_names'])},coefficients=values)
        return result

    def preflight(self):
        parent=read(self.parent('scientific_state.json')); checks=parent['tomography_checks']
        self.check('parent_tomography_complete',len(checks)==178 and parent['raw_local_label_rows']==1424)
        self.check('parent_tomography_ranks',all(r['rank']==3 and r['subset_ranks']==[3,3] for r in checks))
        self.check('parent_tomography_condition',all(r['condition']<=30 for r in checks))
        self.check('parent_tomography_reconstruction',all(r['reconstruction_relative_l2']<=1e-10 for r in checks))
        self.check('parent_subset_agreement',all(r['subset_relative_discrepancy']<=1e-8 for r in checks))
        self.check('reserved_targets_unexposed',not parent['spectral_test'] and not parent['response_errors'])
        self.m['reused_tomography_points']=len(checks); self.m['reused_full_2d_path_results']=len(parent['fit_path'])
        self.m['parent_tomography_summary']=dict(condition_max=max(r['condition'] for r in checks),
            reconstruction_relative_max=max(r['reconstruction_relative_l2'] for r in checks),
            subset_discrepancy_max=max(r['subset_relative_discrepancy'] for r in checks))
        self.event('PARENT_EVIDENCE_REUSED',tomography_points=178,raw_labels_regenerated=0,full_2d_path_results=21)

    def selection(self):
        data=self.exposed_data(); previous=read(self.parent('scientific_state.json'))
        with np.load(self.parent('all_candidate_coefficients.npz'),allow_pickle=False) as arrays:
            cached=dict(candidates=arrays['theta'],path=previous['fit_path'])
            assert list(arrays['lambda_s'])==self.cfg['lambda_s']
        # The same fixed domains, basis, scaling, penalty and source hashes were verified in preparation.
        result=select_spectral_dependencies(data['train']['spectral'],data['train']['coefficients'],data['validation'],
            self.cfg['candidate_dependencies'],self.cfg,precomputed={tuple(self.cfg['spectral_names']):cached})
        self.m['dependency_candidates']=result['candidates']; self.m['dependency_selection']=result['selection']
        self.m['class_best']=result['class_best']; self.m['data_array_sha256']={r:data[r]['array_sha256'] for r in ('train','validation')}
        self.m['invariance']=invariance_diagnostics(data['exposed']['spectral'],data['exposed']['coefficients'],self.cfg['coefficient_names'])
        table(WORK/'dependency_candidates.csv',result['candidates']); table(WORK/'dependency_selection.csv',result['selection'])
        table(WORK/'invariance_diagnostics.csv',self.m['invariance'])
        write(WORK/'candidate_parameters.json',result['candidate_parameters']); write(WORK/'class_best.json',result['class_best'])
        self.flush()
        self.check('dependency_validation',result['model'] is not None,selection=result['selection'])
        model=result['model']; model.save(WORK/'frozen_dependency_model.json')
        frozen=dict(task_id=TASK,utc=datetime.now(timezone.utc).isoformat(),model=model.to_dict(),
            model_sha256=sha(WORK/'frozen_dependency_model.json'),selected=result['selection'],
            training_scales=result['training_rms'],epsilon_C=result['epsilon_C'],
            train_validation_npz_sha256=self.plan['reused_files']['tomography_train_validation.npz']['sha256'],
            data_array_sha256=self.m['data_array_sha256'],split_sha256=self.plan['split_sha256'],
            sources=read(WORK/'source_manifest.json'),source_manifest_sha256=sha(WORK/'source_manifest.json'),
            configuration_sha256=self.plan['config_sha256'],reserved_targets_used=False)
        write(WORK/'DEPENDENCY_SELECTION_FREEZE.json',frozen)
        self.m['dependency_freeze_sha256']=sha(WORK/'DEPENDENCY_SELECTION_FREEZE.json')
        self.event('DEPENDENCY_SELECTION_FROZEN',sha256=self.m['dependency_freeze_sha256'],
                   dependencies={n:c['dependency'] for n,c in model.components.items()})

    def spectral_test(self):
        require_freeze(WORK/'DEPENDENCY_SELECTION_FREEZE.json')
        self.event('SPECTRAL_FINAL_EXPOSURE_START',dependency_freeze_sha256=self.m['dependency_freeze_sha256']); self.flush()
        points=[p for p in self.split['points'] if p['split']=='spectral_final']; assert len(points)==19
        coordinates=np.array([[p[n] for n in self.cfg['spectral_names']] for p in points])
        h,v=local_jets(coordinates,self.cfg['jet_templates']); g=local_structures(h,v)
        self.check('reserved_jet_condition',bool(np.all(np.linalg.cond(g)<=30)),maximum=float(np.linalg.cond(g).max()))
        nodes,weights=EnergyQuadrature(160).nodes_weights()
        labels,qa=kubo.symmetric_dc_integrand(h,v,nodes,weights,.15,0.,.18)
        self.m['raw_spectral_final_labels']=int(labels.size); self.m['spectral_label_qa']=qa
        result=coefficient_tomography(g,labels.real,self.cfg['jet_subsets'],self.cfg['tomography_near_zero_norm'])
        for point,record in zip(points,result['checks']): record.update(point_id=point['point_id'],split='spectral_final')
        self.m['spectral_checks']=result['checks']
        np.savez_compressed(WORK/'tomography_spectral_final.npz',point_ids=[p['point_id'] for p in points],spectral=coordinates,
            structures=g,labels=labels,coefficients=result['coefficients'],subset_coefficients=result['subset_coefficients'])
        table(WORK/'spectral_tomography_checks.csv',result['checks']); self.flush()
        self.check('spectral_label_quality',qa['label_imaginary_max']<=1e-10 and qa['label_minimum']>=-1e-11,qa=qa)
        for r in result['checks']:
            sub=r['subset_absolute_discrepancy'] if r['subset_metric']=='absolute' else r['subset_relative_discrepancy']
            reconstruction=r['reconstruction_absolute_rms'] if r['label_norm']<1e-12 else r['reconstruction_relative_l2']
            self.check('spectral_tomography',r['rank']==3 and r['subset_ranks']==[3,3] and r['condition']<=30 and reconstruction<=1e-10 and sub<=1e-8,point_id=r['point_id'])
        model=DependencyCoefficientModel.load(WORK/'frozen_dependency_model.json')
        spectral={n:coordinates[:,j] for j,n in enumerate(self.cfg['spectral_names'])}
        pred=model.predict(spectral); epsilon=[model.components[n]['epsilon_C'] for n in self.cfg['coefficient_names']]
        errors=coefficient_errors(pred,result['coefficients'],epsilon)
        for name,record in zip(self.cfg['coefficient_names'],errors):
            record.update(coefficient=name,passed=bool(record['absolute_rms']<1e-6 if record['near_zero'] else record['relative_l2']<.02))
        self.m['coefficient_spectral_test']=errors; table(WORK/'coefficient_spectral_test.csv',errors)
        np.savez_compressed(WORK/'spectral_test_predictions.npz',prediction=pred,target=result['coefficients'])
        self.flush(); self.check('coefficient_spectral_final',all(r['passed'] for r in errors),coefficients=errors)
        frozen=dict(task_id=TASK,utc=datetime.now(timezone.utc).isoformat(),model_sha256=sha(WORK/'frozen_dependency_model.json'),
            dependency_freeze_sha256=self.m['dependency_freeze_sha256'],split_sha256=self.plan['split_sha256'],
            spectral_tomography_sha256=sha(WORK/'tomography_spectral_final.npz'),spectral_errors=errors,global_data_used=False)
        write(WORK/'COEFFICIENT_FUNCTION_FREEZE.json',frozen); self.m['coefficient_freeze_sha256']=sha(WORK/'COEFFICIENT_FUNCTION_FREEZE.json')
        self.event('COEFFICIENT_FUNCTION_FROZEN',sha256=self.m['coefficient_freeze_sha256'])
        spec=self.cfg['surface_samples']; p,m=np.meshgrid(np.linspace(*spec['domain'][0],spec['shape'][0]),np.linspace(*spec['domain'][1],spec['shape'][1]),indexing='ij')
        values=model.predict(dict(xi_plus=p.ravel(),xi_minus=m.ravel()))
        rows=[dict(xi_plus=float(x),xi_minus=float(y),physical_domain=bool(x-y>1),
            **{n:float(c[j]) for j,n in enumerate(self.cfg['coefficient_names'])}) for x,y,c in zip(p.ravel(),m.ravel(),values)]
        table(WORK/'coefficient_surface_samples.csv',rows)
        write(WORK/'surface_sample_metadata.json',dict(status='COEFFICIENT_FUNCTION_FROZEN',specification=spec,new_labels=False))

    def global_model(self,mid):
        require_freeze(WORK/'COEFFICIENT_FUNCTION_FREEZE.json')
        self.event('FINAL_TEST_EXPOSURE_START',model=mid,coefficient_freeze_sha256=self.m['coefficient_freeze_sha256']); self.flush()
        x,y=periodic_grid(64); params=next(p for p in self.cfg['models'] if p['id']==mid)
        matrices=mits_dc_model.matrices(x,y,params)
        bands=band_geometry(matrices['H'],matrices['vx'],matrices['vy'],metric_backend='spectral_projector')
        self.check('global_gap',bool(np.all(bands['gap']>1)),model=mid,minimum=float(bands['gap'].min()))
        model=DependencyCoefficientModel.load(WORK/'frozen_dependency_model.json')
        structures=np.column_stack([bands['structures'][n].ravel() for n in self.cfg['structures']])
        np.savez_compressed(WORK/(mid+'_geometry.npz'),energies=bands['energies'],structures=structures)
        nodes,weights=EnergyQuadrature(160).nodes_weights()
        for mu in self.cfg['mus']:
            key=f'{mid}_G0.18_U{float(mu)}'
            spectral=dict(xi_plus=(bands['energies'][...,1]-mu).ravel(),xi_minus=(bands['energies'][...,0]-mu).ravel())
            prediction=np.sum(model.predict(spectral)*structures,axis=1)
            target,qa=kubo.symmetric_dc_integrand(matrices['H'],matrices['vx'],nodes,weights,.15,mu,.18)
            self.m['raw_global_blocks']+=1; target=target.real.ravel(); delta=prediction-target
            relative=float(np.linalg.norm(delta)/np.linalg.norm(target))
            row=dict(model=mid,mu=mu,N=64,relative_l2=relative,absolute_rms=float(np.sqrt(np.mean(delta**2))),passed=relative<.01)
            self.m['response_errors'].append(row)
            path=WORK/(key+'.npz'); assert not path.exists()
            np.savez_compressed(path,**spectral,structures=structures,target=target,prediction=prediction)
            self.m['blocks'][key]=dict(sha256=sha(path),qa=qa,model=mid,mu=mu)
            table(WORK/'global_response_errors.csv',self.m['response_errors']); self.flush()
            self.check('global_label_quality',qa['label_imaginary_max']<=1e-10 and qa['label_minimum']>=-1e-11,block=key,qa=qa)
        if mid=='M8':
            rows=self.m['response_errors']; rms=float(np.sqrt(np.mean([r['relative_l2']**2 for r in rows])))
            passed=len(rows)==10 and all(r['passed'] for r in rows) and rms<.005
            self.m['final_summary']=dict(blocks=len(rows),equal_block_rms=rms,worst_block=max(r['relative_l2'] for r in rows),passed=passed)
            self.flush(); self.check('final_response_acceptance',passed,summary=self.m['final_summary'])
            self.m['status']='READY_FOR_REVIEW'; self.m['complete']=True

    def test_m7(self): self.global_model('M7')
    def test_m8(self): self.global_model('M8')

    def run(self):
        try:
            self.integrity(); getattr(self,self.stage)(); self.m['completed_stages'].append(self.stage)
        except Exception as exc:
            self.m['stop_reason']=str(exc); self.m['traceback']=traceback.format_exc()
            self.m['status']='BLOCKED' if isinstance(exc,PermissionError) else 'FAILED'
            write(WORK/'STOP.json',dict(status=self.m['status'],reason=str(exc),traceback=self.m['traceback']))
            print(self.m['traceback'],flush=True)
        self.flush(); return self.m
