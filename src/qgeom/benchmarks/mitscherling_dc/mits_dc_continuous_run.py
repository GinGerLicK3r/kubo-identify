"""T003R3 continuous tomography, frozen coefficient learning and fresh transfer."""
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import traceback
import numpy as np
import qgeom.observables.kubo as kubo; import qgeom.benchmarks.mitscherling_dc.mits_dc_model as mits_dc_model
from qgeom.core.two_band import matrix
from qgeom.core.domain import periodic_grid
from qgeom.benchmarks.mitscherling_dc.features import band_geometry
from qgeom.core.quadrature import EnergyQuadrature
from qgeom.discovery.tomography import coefficient_tomography
from qgeom.validation.sampling import interlaced_line, sobol_rectangle, rectangle_boundary_anchors, warped_interval
from qgeom.discovery.smooth_coeff import CoverageGuard, CoverageError, ContinuousCoefficientModel, fit_coefficient_function, continuous_metrics
from qgeom.benchmarks.mitscherling_dc.mits_dc_tomography_run import local_jets, local_structures, read, sha, write, table, ScientificStop

ROOT=Path(__file__).resolve().parents[4]; TASK='MITS_DC_T003R3'; WORK=ROOT/'workflow/work'/TASK
SOURCE_FILES=['src/qgeom/'+n+'.py' for n in ('__init__','continuous_sampling','continuous_coefficients','mits_dc_continuous_run',
    'tomography','coefficient_table','mits_dc_tomography_run','spline_basis','geometry','dc_features','kubo','spectral',
    'quadrature','mits_dc_model','q1_geometry','physics','q1_discovery_model')]
SOURCE_FILES+=['tests/test_mits_dc_continuous.py','scripts/run_task.py','scripts/run_support.py',
    'scripts/prepare_mits_dc_continuous.py','configs/MITS_DC_T003R3.json','workflow/inbox/MITS_DC_T003R3.md']

def require_freeze(path):
    if not Path(path).is_file(): raise PermissionError('Reserved evaluation requires '+Path(path).name)

def spectrum_only(x,y,p):
    """The prescribed Hamiltonian only: no current vertices, vectors or geometry."""
    h=matrix(p['cx']*np.cos(x)+p['cy']*np.cos(y),p['ax']*np.sin(x),p['ay']*np.sin(y),
             p['m']-p['bx']*np.cos(x)-p['by']*np.cos(y))
    return np.linalg.eigvalsh(h)

def build_point_manifest(cfg):
    points=[]; names=cfg['spectral_names']
    def append(coefficient,role,coords,kind):
        for xy in coords:
            points.append(dict(point_id=len(points),coefficient=coefficient,split=role,kind=kind,
                               **{n:float(xy[j]) for j,n in enumerate(names)}))
    for coefficient in cfg['coefficient_names']:
        deps=cfg['dependencies'][coefficient]
        if len(deps)!=1: continue
        axis=names.index(deps[0]); fixed=cfg['sampler_details']['line_fixed_coordinates'][coefficient]
        for role,values in interlaced_line(cfg['domains'][deps[0]],49,.18).items():
            coordinates=np.empty((len(values),2)); coordinates[:,axis]=values
            coordinates[:,1-axis]=fixed[names[1-axis]]; append(coefficient,role,coordinates,'interlaced_line')
    surface=next(n for n in cfg['coefficient_names'] if len(cfg['dependencies'][n])==2)
    domains=[cfg['domains'][n] for n in names]
    splits,sobol=sobol_rectangle(domains,dict(train=320,validation=96,spectral_final=96),
        cfg['sampling']['sobol_seed'],[1.,-1.],1.,.18,cfg['sampler_details']['sobol_draw_power'])
    for role,coordinates in splits.items(): append(surface,role,coordinates,'scrambled_sobol')
    anchors=rectangle_boundary_anchors(domains,[1.,-1.],1.,.18,cfg['sampler_details']['boundary_margin'])
    append(surface,'train',anchors,'boundary_anchor')
    pairs=[tuple(p[n] for n in names) for p in points]
    if len(set(pairs))!=len(pairs): raise ValueError('Continuous split points must be disjoint')
    if not all(p[names[0]]-p[names[1]]>1 for p in points): raise ValueError('Unsafe spectral point')
    return dict(task_id=TASK,utc=datetime.now(timezone.utc).isoformat(),points=points,sobol=sobol,
        counts={n:{r:sum(p['coefficient']==n and p['split']==r for p in points) for r in ('train','validation','spectral_final')} for n in cfg['coefficient_names']},
        coefficient_values_measured=False)

class Experiment:
    def __init__(self,output,stage):
        self.output=Path(output); self.stage=stage; self.plan=read(WORK/'prepared_plan.json'); self.cfg=self.plan['config']
        self.m=read(WORK/'scientific_state.json') if (WORK/'scientific_state.json').exists() else dict(task_id=TASK,status='RUNNING',
            completed_stages=[],checks=[],required_failures=[],events=[],tomography_checks=[],candidate_records=[],selection=[],
            spectral_final_metrics=[],response_errors=[],blocks={},new_local_labels=0,new_global_blocks=0,reused_tomography_points=0,
            source_answer_used=False,source_blind_claim=False,spectrum_only_checks=[])
    def flush(self): write(WORK/'scientific_state.json',self.m); write(self.output/'metrics.json',self.m)
    def event(self,event,**extra):
        row=dict(utc=datetime.now(timezone.utc).isoformat(),event=event,stage=self.stage,**extra)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps(row)+'\n'); f.flush(); os.fsync(f.fileno())
        self.m['events'].append(row); print(event,extra,flush=True)
    def check(self,name,passed,**details):
        row=dict(stage=self.stage,name=name,passed=bool(passed),**details); self.m['checks'].append(row)
        if not passed: self.m['required_failures'].append(row); raise ScientificStop('Required check failed: '+name)
    def parent(self,name):
        rec=self.plan['reused_files'][name]; path=ROOT/rec['path']; assert sha(path)==rec['sha256'],name
        return path
    def integrity(self):
        assert os.environ['QGEOM_TASK_ID']==TASK and os.environ['QGEOM_ACCOUNTED_RUN']
        assert self.stage not in self.m['completed_stages'] and not (WORK/'STOP.json').exists()
        assert sha(ROOT/f'configs/{TASK}.json')==self.plan['config_sha256']
        for name,digest in self.plan['protected_sha256'].items(): assert sha(ROOT/name)==digest,name
        for name in self.plan['reused_files']: self.parent(name)
        sources={name:sha(ROOT/name) for name in SOURCE_FILES}
        if (WORK/'source_manifest.json').exists(): assert sources==read(WORK/'source_manifest.json'),'Executed sources changed'
        else:
            write(WORK/'source_manifest.json',sources)
            for name in SOURCE_FILES:
                dst=WORK/'executed_source'/name; dst.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(ROOT/name,dst)
            self.event('SOURCE_CONFIGURATION_FROZEN',sha256=sha(WORK/'source_manifest.json'))
        for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_THREAD_LIMIT'): assert os.environ[name]=='2'
        for name,key in [('CONTINUOUS_POINT_MANIFEST.json','point_manifest_sha256'),('CONTINUOUS_SELECTION_FREEZE.json','selection_freeze_sha256'),('CONTINUOUS_COEFFICIENT_FREEZE.json','continuous_freeze_sha256')]:
            if (WORK/name).exists(): assert sha(WORK/name)==self.m[key]
        if (WORK/'CONTINUOUS_SELECTION_FREEZE.json').exists():
            assert sha(WORK/'frozen_continuous_model.json')==read(WORK/'CONTINUOUS_SELECTION_FREEZE.json')['model_sha256']
    def manifest(self):
        assert sha(WORK/'CONTINUOUS_POINT_MANIFEST.json')==self.m['point_manifest_sha256']
        return read(WORK/'CONTINUOUS_POINT_MANIFEST.json')
    def guard(self,coefficient,points):
        deps=self.cfg['dependencies'][coefficient]
        train=np.array([[p[n] for n in deps] for p in points if p['coefficient']==coefficient and p['split']=='train'])
        return CoverageGuard(deps,[self.cfg['domains'][n] for n in deps],train,.18,
                             self.cfg['coverage_constraints'] if len(deps)==2 else [])

    def preflight(self):
        points=build_point_manifest(self.cfg); write(WORK/'CONTINUOUS_POINT_MANIFEST.json',points)
        table(WORK/'continuous_points.csv',points['points']); self.m['point_manifest_sha256']=sha(WORK/'CONTINUOUS_POINT_MANIFEST.json')
        self.m['point_counts']=points['counts']; self.event('ALL_CONTINUOUS_POINTS_FROZEN',sha256=self.m['point_manifest_sha256'],points=len(points['points']))
        x,y=periodic_grid(64)
        for p in self.cfg['final_models']:
            self.event('SPECTRUM_ONLY_DOMAIN_CHECK_START',model=p['id'])
            energies=spectrum_only(x,y,p); np.savez_compressed(WORK/(p['id']+'_spectrum_only.npz'),energies=energies)
            for mu in self.cfg['mus']:
                spectral=dict(xi_plus=(energies[...,1]-mu).ravel(),xi_minus=(energies[...,0]-mu).ravel())
                for name in self.cfg['coefficient_names']:
                    guard=self.guard(name,points['points']); nearest=guard.nearest(spectral)
                    row=dict(model=p['id'],mu=mu,coefficient=name,passed=True,nearest=nearest,
                        raw_ranges={n:[float(v.min()),float(v.max())] for n,v in spectral.items()})
                    self.m['spectrum_only_checks'].append(row)
            self.check('spectrum_only_coverage',True,model=p['id'])
        write(WORK/'spectrum_only_coverage.json',self.m['spectrum_only_checks'])
        self.m['spectrum_files']={p['id']:sha(WORK/(p['id']+'_spectrum_only.npz')) for p in self.cfg['final_models']}
        self.check('all_final_spectra_supported',len(self.m['spectrum_only_checks'])==30)

    def prior_table(self):
        result={}
        for name in ('reused_evidence/tomography_train_validation.npz','tomography_spectral_final.npz'):
            with np.load(self.parent(name),allow_pickle=False) as data:
                for j,s in enumerate(data['spectral']):
                    result[tuple(s)]=dict(structures=data['structures'][j],labels=data['labels'][j],coefficients=data['coefficients'][j],subset_coefficients=data['subset_coefficients'][j])
        return result

    def measure(self,roles,filename):
        points=[p for p in self.manifest()['points'] if p['split'] in roles]
        coordinates=np.array([[p[n] for n in self.cfg['spectral_names']] for p in points]); old=self.prior_table()
        fresh=[i for i,xy in enumerate(coordinates) if tuple(xy) not in old]
        # Existing valid tomography is never repeated if an exact spectral pair recurs.
        g=np.empty((len(points),8,3)); labels=np.empty((len(points),8),complex)
        coefficients=np.empty((len(points),3)); subsets=np.empty((len(points),2,3)); records=[None]*len(points)
        self.m['current_prior_overlap']=len(points)-len(fresh)
        for i,xy in enumerate(coordinates):
            if tuple(xy) in old:
                a=old[tuple(xy)]; g[i]=a['structures']; labels[i]=a['labels']; coefficients[i]=a['coefficients']; subsets[i]=a['subset_coefficients']
                self.m['reused_tomography_points']+=1
                # Read-only diagnostics of saved inversion; no fit or label regeneration.
                residual=np.linalg.norm(g[i]@coefficients[i]-labels[i].real)/np.linalg.norm(labels[i])
                records[i]=dict(rank=3,subset_ranks=[3,3],condition=float(np.linalg.cond(g[i])),reconstruction_relative_l2=float(residual),
                    coefficient_norm=float(np.linalg.norm(coefficients[i])),subset_relative_discrepancy=float(np.linalg.norm(subsets[i,0]-subsets[i,1])/max(np.linalg.norm(coefficients[i]),1e-12)),reused=True)
        self.event('LOCAL_TOMOGRAPHY_START',roles=list(roles),points=len(points),new_points=len(fresh),manifest_sha256=self.m['point_manifest_sha256'])
        if fresh:
            h,v=local_jets(coordinates[fresh],self.cfg['jet_templates']); fresh_g=local_structures(h,v)
            condition=float(np.linalg.cond(fresh_g).max()); self.check('new_jet_condition',condition<=30,maximum=condition)
            nodes,weights=EnergyQuadrature(160).nodes_weights(); y,qa=kubo.symmetric_dc_integrand(h,v,nodes,weights,.15,0.,.18)
            self.m['new_local_labels']+=int(y.size); self.m[filename+'_qa']=qa
            fit=coefficient_tomography(fresh_g,y.real,self.cfg['jet_subsets'],self.cfg['tomography_near_zero_norm'])
            for j,i in enumerate(fresh):
                g[i]=fresh_g[j]; labels[i]=y[j]; coefficients[i]=fit['coefficients'][j]; subsets[i]=fit['subset_coefficients'][j]
                records[i]=dict(fit['checks'][j],reused=False)
        path=WORK/(filename+'.npz'); assert not path.exists()
        np.savez_compressed(path,point_ids=[p['point_id'] for p in points],spectral=coordinates,structures=g,labels=labels,coefficients=coefficients,subset_coefficients=subsets)
        self.m[filename+'_sha256']=sha(path)
        for p,r in zip(points,records): r.update(point_id=p['point_id'],coefficient=p['coefficient'],split=p['split'])
        self.m['tomography_checks']+=records; table(WORK/'tomography_checks.csv',self.m['tomography_checks']); self.flush()
        if fresh: self.check('raw_local_label_quality',qa['label_imaginary_max']<=1e-10 and qa['label_minimum']>=-1e-11,qa=qa)
        for r in records:
            sub=r.get('subset_absolute_discrepancy',r['subset_relative_discrepancy']) if r['coefficient_norm']<1e-12 else r['subset_relative_discrepancy']
            self.check('coefficient_tomography',r['rank']==3 and r['subset_ranks']==[3,3] and r['condition']<=30 and
                       r['reconstruction_relative_l2']<=1e-10 and sub<=1e-8,point_id=r['point_id'])
        return points,coefficients

    def tomography(self): self.measure(('train','validation'),'train_validation_tomography')

    def training_tables(self):
        path=WORK/'train_validation_tomography.npz'; assert sha(path)==self.m['train_validation_tomography_sha256']
        with np.load(path,allow_pickle=False) as data: ids=data['point_ids']; coordinates=data['spectral']; coefficients=data['coefficients']
        points={p['point_id']:p for p in self.manifest()['points']}; result={}
        for j,name in enumerate(self.cfg['coefficient_names']):
            result[name]={}
            for role in ('train','validation'):
                mask=np.array([points[int(i)]['coefficient']==name and points[int(i)]['split']==role for i in ids])
                result[name][role]=dict(spectral={n:coordinates[mask,k] for k,n in enumerate(self.cfg['spectral_names'])},coefficients=coefficients[mask,j])
        return result

    def fit(self):
        tables=self.training_tables(); components={}; parameters={}; validation_predictions={}
        for name in self.cfg['coefficient_names']:
            dep=self.cfg['dependencies'][name]; data=tables[name]
            cfg=dict(domains=self.cfg['domains'],warp_scale=.18,degree=3,
                counts=[24] if len(dep)==1 else [20,20],lambda_s=self.cfg['lambda_s'],tau=1e-6,max_condition=1e5,
                validation_relative_max=.005,validation_q95_max=.02)
            result=fit_coefficient_function(data['train']['spectral'],data['train']['coefficients'],dep,self.cfg['target_transforms'],cfg,data['validation'],
                name=name,constraints=self.cfg['coverage_constraints'] if len(dep)==2 else [])
            self.m['candidate_records']+=result['candidates']; parameters[name]=result['parameters']
            selected=result['selected']; self.m['selection'].append(selected if selected else dict(coefficient=name,selected=False,reason='NO_PASSING_CONTINUOUS_CANDIDATE'))
            if selected: components[name]=result['specification']
        table(WORK/'transform_smoothness_candidates.csv',self.m['candidate_records']); table(WORK/'coefficient_validation.csv',self.m['selection'])
        write(WORK/'candidate_parameters.json',parameters); self.flush()
        self.check('continuous_validation',len(components)==3,selection=self.m['selection'])
        model=ContinuousCoefficientModel(self.cfg['spectral_names'],self.cfg['coefficient_names'],components); model.save(WORK/'frozen_continuous_model.json')
        for name,data in tables.items():
            validation_predictions[name]=dict(prediction=model.coefficient(name,**data['validation']['spectral']).tolist(),target=data['validation']['coefficients'].tolist())
        write(WORK/'validation_predictions.json',validation_predictions)
        frozen=dict(task_id=TASK,utc=datetime.now(timezone.utc).isoformat(),model=model.to_dict(),model_sha256=sha(WORK/'frozen_continuous_model.json'),
            selection=self.m['selection'],point_manifest_sha256=self.m['point_manifest_sha256'],data_sha256=self.m['train_validation_tomography_sha256'],
            sources=read(WORK/'source_manifest.json'),config_sha256=self.plan['config_sha256'],
            dependency_parent_sha256=self.plan['reused_files']['DEPENDENCY_SELECTION_FREEZE.json']['sha256'],reserved_targets_used=False)
        write(WORK/'CONTINUOUS_SELECTION_FREEZE.json',frozen); self.m['selection_freeze_sha256']=sha(WORK/'CONTINUOUS_SELECTION_FREEZE.json')
        self.event('CONTINUOUS_SELECTION_FROZEN',sha256=self.m['selection_freeze_sha256'])

    def spectral_test(self):
        require_freeze(WORK/'CONTINUOUS_SELECTION_FREEZE.json')
        self.event('CONTINUOUS_SPECTRAL_FINAL_EXPOSURE_START',selection_freeze_sha256=self.m['selection_freeze_sha256']); self.flush()
        points,values=self.measure(('spectral_final',),'spectral_final_tomography')
        model=ContinuousCoefficientModel.load(WORK/'frozen_continuous_model.json'); predictions={}
        for j,name in enumerate(self.cfg['coefficient_names']):
            mask=np.array([p['coefficient']==name for p in points]); chosen=[p for p in points if p['coefficient']==name]
            spectral={n:np.array([p[n] for p in chosen]) for n in self.cfg['spectral_names']}
            prediction=model.coefficient(name,**spectral); target=values[mask,j]
            er=continuous_metrics(prediction,target,model.components[name]['physical_training_rms'])
            er.update(coefficient=name,passed=bool(er['finite'] and er['relative_l2']<.01 and er['pointwise_q95']<.03),
                      nearest_training_support=model.functions[name].guard.nearest(spectral))
            self.m['spectral_final_metrics'].append(er); predictions[name]=dict(prediction=prediction.tolist(),target=target.tolist())
        table(WORK/'continuous_spectral_final_metrics.csv',self.m['spectral_final_metrics']); write(WORK/'spectral_final_predictions.json',predictions)
        self.flush(); self.check('continuous_spectral_final',all(r['passed'] for r in self.m['spectral_final_metrics']),coefficients=self.m['spectral_final_metrics'])
        frozen=dict(task_id=TASK,utc=datetime.now(timezone.utc).isoformat(),model_sha256=sha(WORK/'frozen_continuous_model.json'),
            selection_freeze_sha256=self.m['selection_freeze_sha256'],point_manifest_sha256=self.m['point_manifest_sha256'],
            spectral_data_sha256=self.m['spectral_final_tomography_sha256'],spectral_errors=self.m['spectral_final_metrics'],global_response_features_used=False)
        write(WORK/'CONTINUOUS_COEFFICIENT_FREEZE.json',frozen); self.m['continuous_freeze_sha256']=sha(WORK/'CONTINUOUS_COEFFICIENT_FREEZE.json')
        self.event('CONTINUOUS_COEFFICIENT_FROZEN',sha256=self.m['continuous_freeze_sha256'])
        samples=[]
        for name,component in model.components.items():
            dep=self.cfg['dependencies'][name]
            if len(dep)==1:
                spectral={dep[0]:warped_interval(self.cfg['domains'][dep[0]],201,.18)}
            else:
                x,y=np.meshgrid(warped_interval(self.cfg['domains'][dep[0]],81,.18),warped_interval(self.cfg['domains'][dep[1]],81,.18),indexing='ij')
                valid=x-y>1; spectral={dep[0]:x[valid],dep[1]:y[valid]}
            prediction=model.coefficient(name,**spectral)
            for i,value in enumerate(prediction): samples.append(dict(coefficient=name,value=float(value),**{n:float(v[i]) for n,v in spectral.items()}))
        table(WORK/'frozen_coefficient_samples.csv',samples)

    def global_model(self,mid):
        require_freeze(WORK/'CONTINUOUS_COEFFICIENT_FREEZE.json')
        self.check('spectrum_only_gate',len(self.m['spectrum_only_checks'])==30 and all(r['passed'] for r in self.m['spectrum_only_checks']))
        assert sha(WORK/(mid+'_spectrum_only.npz'))==self.m['spectrum_files'][mid]
        model=ContinuousCoefficientModel.load(WORK/'frozen_continuous_model.json')
        with np.load(WORK/(mid+'_spectrum_only.npz'),allow_pickle=False) as data: spectrum=data['energies']
        for mu in self.cfg['mus']:
            spectral=dict(xi_plus=(spectrum[...,1]-mu).ravel(),xi_minus=(spectrum[...,0]-mu).ravel())
            for function in model.functions.values(): function.guard.coordinates(spectral)
        self.event('FINAL_TEST_EXPOSURE_START',model=mid,freeze_sha256=self.m['continuous_freeze_sha256']); self.flush()
        x,y=periodic_grid(64); p=next(p for p in self.cfg['final_models'] if p['id']==mid); mat=mits_dc_model.matrices(x,y,p)
        bands=band_geometry(mat['H'],mat['vx'],mat['vy'],metric_backend='spectral_projector')
        self.check('cached_spectrum_consistency',bool(np.max(np.abs(bands['energies']-spectrum))<=1e-12))
        structures=np.column_stack([bands['structures'][n].ravel() for n in self.cfg['structures']])
        np.savez_compressed(WORK/(mid+'_geometry.npz'),energies=bands['energies'],structures=structures)
        nodes,weights=EnergyQuadrature(160).nodes_weights()
        for mu in self.cfg['mus']:
            key=f'{mid}_G0.18_U{float(mu)}'; spectral=dict(xi_plus=(bands['energies'][...,1]-mu).ravel(),xi_minus=(bands['energies'][...,0]-mu).ravel())
            prediction=np.sum(model.predict(spectral)*structures,axis=1)
            target,qa=kubo.symmetric_dc_integrand(mat['H'],mat['vx'],nodes,weights,.15,mu,.18); target=target.real.ravel()
            self.m['new_global_blocks']+=1; delta=prediction-target; relative=float(np.linalg.norm(delta)/np.linalg.norm(target))
            row=dict(model=mid,mu=mu,N=64,relative_l2=relative,absolute_rms=float(np.sqrt(np.mean(delta**2))),passed=relative<.01)
            self.m['response_errors'].append(row); path=WORK/(key+'.npz'); assert not path.exists()
            np.savez_compressed(path,**spectral,structures=structures,target=target,prediction=prediction)
            self.m['blocks'][key]=dict(sha256=sha(path),qa=qa); table(WORK/'global_response_errors.csv',self.m['response_errors']); self.flush()
            self.check('global_label_quality',qa['label_imaginary_max']<=1e-10 and qa['label_minimum']>=-1e-11,block=key,qa=qa)
        if mid=='M10':
            rows=self.m['response_errors']; rms=float(np.sqrt(np.mean([r['relative_l2']**2 for r in rows])))
            self.m['final_summary']=dict(blocks=len(rows),equal_block_rms=rms,worst_block=max(r['relative_l2'] for r in rows),passed=len(rows)==10 and all(r['passed'] for r in rows) and rms<.005)
            self.flush(); self.check('fresh_global_response',self.m['final_summary']['passed'],summary=self.m['final_summary'])
            self.m['status']='READY_FOR_REVIEW'; self.m['complete']=True
    def test_m9(self): self.global_model('M9')
    def test_m10(self): self.global_model('M10')

    def run(self):
        try:
            self.integrity(); getattr(self,self.stage)(); self.m['completed_stages'].append(self.stage)
        except Exception as exc:
            self.m['stop_reason']=str(exc); self.m['traceback']=traceback.format_exc()
            self.m['status']='BLOCKED' if isinstance(exc,(PermissionError,CoverageError)) else 'FAILED'
            write(WORK/'STOP.json',dict(status=self.m['status'],reason=str(exc),traceback=self.m['traceback'])); print(self.m['traceback'],flush=True)
        self.flush(); return self.m
