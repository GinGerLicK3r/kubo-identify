"""T003 benchmark extraction, immutable caches and gated stage orchestration."""
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import traceback
import numpy as np
import qgeom.observables.kubo as kubo; import qgeom.geometry.projectors as geometry; import qgeom.benchmarks.mitscherling_dc.mits_dc_model as mits_dc_model
from qgeom.benchmarks.mitscherling_dc.features import band_geometry
from qgeom.core.domain import periodic_grid
from qgeom.core.quadrature import EnergyQuadrature
from qgeom.discovery.group_sparse import SmoothCoefficientModel, SpectralDomainError, fit_groups, refit
from qgeom.discovery.functional_discovery import smoothness_path, lambda_group_max, refit_and_select, response_error

ROOT=Path(__file__).resolve().parents[4];TASK='MITS_DC_T003';WORK=ROOT/'workflow/work'/TASK
SOURCE_FILES=['src/qgeom/'+n+'.py' for n in ('__init__','spline_basis','smooth_coeff','functional_discovery','mits_dc_smooth_run',
    'geometry','dc_features','kubo','spectral','quadrature','mits_dc_model','q1_discovery_model','q1_geometry','physics')]
SOURCE_FILES+=['tests/test_mits_dc_smooth.py','scripts/run_task.py','scripts/run_support.py','scripts/prepare_mits_dc_smooth.py',
    'configs/MITS_DC_T003.json','workflow/inbox/MITS_DC_T003.md','src/qgeom/q1_function_model.py']
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8');os.replace(tmp,p)
class ScientificStop(RuntimeError):pass

def require_frozen(role,path):
    if role in ('final_test','previously_exposed_diagnostic') and not Path(path).is_file():
        raise PermissionError('Response/features gated until SMOOTH_SELECTION_FREEZE.json exists')

class Experiment:
    def __init__(self,output,stage):
        self.output=Path(output);self.stage=stage;self.plan=read(WORK/'prepared_plan.json');self.cfg=self.plan['config']
        self.cache=WORK/'cache';self.cache.mkdir(exist_ok=True);self.models={p['id']:p for p in self.cfg['models']}
        self.parents={Path(r['path']).stem:r for r in self.plan['reused_labels']}
        self.m=read(WORK/'scientific_state.json') if (WORK/'scientific_state.json').exists() else dict(
            task_id=TASK,completed_stages=[],checks=[],required_failures=[],blocks={},spectral_ranges={},events=[],
            label_reuses=0,raw_label_evaluations=0,metric_checks=[],response_errors=[],smoothness_path=[],group_path=[],
            source_answer_comparison=False,source_blind_claim=False,versions=self.plan['versions'])

    def new_model(self):
        c=self.cfg
        return SmoothCoefficientModel(c['spectral_coordinates'],c['structures'],
            [c['spline']['degree'][n] for n in c['spectral_coordinates']],
            [c['spline']['n_basis'][n] for n in c['spectral_coordinates']],
            [c['spectral_domain'][n] for n in c['spectral_coordinates']])

    def flush(self):write(WORK/'scientific_state.json',self.m);write(self.output/'metrics.json',self.m)
    def event(self,event,**extra):
        r=dict(utc=datetime.now(timezone.utc).isoformat(),event=event,stage=self.stage,**extra)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(r)+'\n');f.flush();os.fsync(f.fileno())
        self.m['events'].append(r);print(event,extra,flush=True)
    def check(self,name,value,limit,**context):
        passed=bool(np.isfinite(value) and value<=limit)
        r=dict(stage=self.stage,name=name,value=float(value) if np.isfinite(value) else None,limit=limit,passed=passed,**context)
        self.m['checks'].append(r)
        if not passed:self.m['required_failures'].append(r);raise ScientificStop('Required check failed: '+name)

    def integrity(self):
        assert os.environ['QGEOM_TASK_ID']==TASK and os.environ['QGEOM_ACCOUNTED_RUN']
        assert self.stage not in self.m['completed_stages'],'Reuse valid completed stage'
        assert sha(ROOT/f'configs/{TASK}.json')==self.plan['config_sha256']
        for rel,h in self.plan['protected_sha256'].items():assert sha(ROOT/rel)==h,rel
        sources={rel:sha(ROOT/rel) for rel in SOURCE_FILES}
        if (WORK/'source_manifest.json').exists():assert sources==read(WORK/'source_manifest.json'),'Source changed after freeze'
        else:
            write(WORK/'source_manifest.json',sources)
            for rel in SOURCE_FILES:
                dst=WORK/'executed_source'/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/rel,dst)
            self.event('SOURCE_AND_CONFIGURATION_FROZEN',sha256=sha(WORK/'source_manifest.json'))
        for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_THREAD_LIMIT'):
            assert os.environ[name]=='2'
        if (WORK/'SMOOTH_SELECTION_FREEZE.json').exists():
            freeze=read(WORK/'SMOOTH_SELECTION_FREEZE.json')
            assert sha(WORK/'fitted_model.json')==freeze['fitted_model_sha256']
            assert sha(WORK/'SMOOTH_SELECTION_FREEZE.json')==self.m['selection_freeze_sha256']

    def metric_check(self,mid,bands,mat,x,y):
        if mid not in ('M1','M2','M4'):return
        e,v=bands['energies'],bands['vectors'];rng=np.random.default_rng(self.cfg['gauge_seed']+int(mid[1:]))
        vg=v*np.exp(1j*rng.uniform(-np.pi,np.pi,e.shape))[...,None,:]
        px=geometry.spectral_projector_derivative(e,vg,mat['vx'],0);py=geometry.spectral_projector_derivative(e,vg,mat['vy'],0)
        analytic=mits_dc_model.analytic_metric_diagnostic(x,y,self.models[mid])
        for component,ki,kj,pi,pj in [('gxx','vx','vx',px,px),('gyy','vy','vy',py,py),('gxy','vx','vy',px,py)]:
            exact=bands['structures'][component]
            inter=geometry.quantum_metric_from_interband_matrix_elements(e,v,mat[ki],mat[kj],0)
            interg=geometry.quantum_metric_from_interband_matrix_elements(e,vg,mat[ki],mat[kj],0)
            for name,a in [('interband',inter),('analytic',analytic[component]),('gauge_projector',geometry.quantum_metric_from_projector_derivatives(pi,pj)),('gauge_interband',interg)]:
                delta=a-exact;rel=float(np.linalg.norm(delta)/np.linalg.norm(exact))
                self.m['metric_checks'].append(dict(model=mid,component=component,comparison=name,relative_l2=rel,maximum_absolute=float(np.max(np.abs(delta)))))
                self.check('metric_'+name,rel,1e-10,model=mid,component=component)

    def build_model_data(self,mid):
        model=self.models[mid];role=model['role'];require_frozen(role,WORK/'SMOOTH_SELECTION_FREEZE.json')
        if role=='final_test':self.event('FINAL_TEST_EXPOSURE_START',model=mid,selection_sha256=self.m['selection_freeze_sha256'])
        elif role=='previously_exposed_diagnostic':self.event('PREVIOUSLY_EXPOSED_DIAGNOSTIC_START',model=mid)
        x,y=periodic_grid(self.cfg['grid_N']);mat=mits_dc_model.matrices(x,y,model)
        bands=band_geometry(mat['H'],mat['vx'],mat['vy'],metric_backend='spectral_projector')
        gap=bands['gap'];minimum=float(gap.min())
        self.check('gap_strictly_above_one',float(minimum<=1.),0,model=mid,minimum_gap=minimum)
        self.metric_check(mid,bands,mat,x,y)
        np.savez_compressed(self.cache/(mid+'_geometry.npz'),energies=bands['energies'],
            **{name:bands['structures'][name] for name in self.cfg['structures']})
        quadrature=EnergyQuadrature(160);nodes,weights=quadrature.nodes_weights();checker=self.new_model()
        for mu in self.cfg['chemical_potentials']:
            block=mid+'_G0.18_U'+str(float(mu));key=block+'_N64'
            spectral=dict(xi_bar=(bands['energies'].mean(axis=-1)-mu).ravel(),gap=gap.ravel())
            structures={n:bands['structures'][n].ravel() for n in self.cfg['structures']}
            ranges={n:[float(a.min()),float(a.max())] for n,a in spectral.items()};self.m['spectral_ranges'][block]=ranges
            try:checker.basis(spectral)
            except SpectralDomainError:
                self.flush();raise
            if key in self.parents:
                parent=self.parents[key];path=ROOT/parent['path'];assert sha(path)==parent['sha256']
                with np.load(path,allow_pickle=False) as a:label=a['y']
                qa=parent['qa'];reused=True;self.m['label_reuses']+=1
            else:
                assert role=='final_test' or mu in (-.8,.8),'Only prescribed missing conditions may be generated'
                label,qa=kubo.symmetric_dc_integrand(mat['H'],mat['vx'],nodes,weights,.15,mu,.18)
                label=label.real.ravel();parent=None;reused=False;self.m['raw_label_evaluations']+=1
            self.check('label_imaginary',qa['label_imaginary_max'],1e-10,block=block)
            self.check('label_nonnegative',max(-qa['label_minimum'],0.),1e-11,block=block)
            path=self.cache/(block+'.npz');assert not path.exists(),'Reuse existing block'
            np.savez_compressed(path,xi_bar=spectral['xi_bar'],gap=spectral['gap'],G=np.column_stack(list(structures.values())),target=label)
            self.m['blocks'][block]=dict(model=mid,role=role,mu=mu,N=64,rows=4096,
                path=path.relative_to(ROOT).as_posix(),sha256=sha(path),label_reused=reused,parent=parent,qa=qa,
                label_sha256=hashlib.sha256(label.tobytes()).hexdigest())
            self.flush()
        self.event('MODEL_DATA_COMPLETE',model=mid,role=role)

    def blocks(self,role):
        result={}
        for key,rec in self.m['blocks'].items():
            if rec['role']!=role:continue
            p=ROOT/rec['path'];assert sha(p)==rec['sha256']
            with np.load(p,allow_pickle=False) as a:
                result[key]=dict(spectral={n:a[n] for n in self.cfg['spectral_coordinates']},
                    structures={n:a['G'][:,i] for i,n in enumerate(self.cfg['structures'])},target=a['target'])
        return result

    def preflight(self):
        # Analytic parameter-only safety bound; no M7/M8 eigensystem or features.
        self.m['gap_lower_bounds']={mid:2*(p['m']-p['bx']-p['by']) for mid,p in self.models.items()}
        for mid,gap in self.m['gap_lower_bounds'].items():self.check('analytic_gap_bound',float(gap<=1.),0,model=mid,gap_bound=gap)
        self.event('PARENT_CACHE_AND_RESERVED_MANIFEST_VERIFIED',cached_blocks=len(self.parents),reserved_models=['M7','M8'])

    def data(self):
        for mid in ('M1','M2','M3','M4'):self.build_model_data(mid)

    def load_problem(self):
        assert sha(WORK/'quadratic_problem.npz')==self.m['quadratic_problem_sha256']
        with np.load(WORK/'quadratic_problem.npz',allow_pickle=False) as f:return {n:f[n] for n in f.files}

    def fit(self):
        train=self.blocks('train');validation=self.blocks('validation');model=self.new_model()
        spectral={n:np.concatenate([b['spectral'][n] for b in train.values()]) for n in self.cfg['spectral_coordinates']}
        structures={n:np.concatenate([b['structures'][n] for b in train.values()]) for n in self.cfg['structures']}
        target=np.concatenate([b['target'] for b in train.values()]);problem=model.prepare(spectral,structures,target)
        np.savez_compressed(WORK/'quadratic_problem.npz',**problem);model.save(WORK/'base_model.json')
        self.m['quadratic_problem_sha256']=sha(WORK/'quadratic_problem.npz')
        self.m['training_design']=dict(rows=len(target),columns=len(problem['rhs']),nnz=problem['design_nnz'],
            structural_scales=model.structure_scales.tolist(),target_scale=model.target_scale,
            group_weights=problem['weights'].tolist(),centering=False,intercept=False)
        def progress(records):self.m['smoothness_path']=records;self.flush()
        records,selected=smoothness_path(model,problem,validation,self.cfg['spline']['smoothness_lambdas'],
            self.cfg['selection']['tie_abs_error'],.01,progress)
        self.m['smoothness_path']=records;self.m['selected_lambda_s']=selected['lambda_s']
        self.m['lambda_group_max']=lambda_group_max(problem,model.size)
        write(WORK/'SMOOTHNESS_FREEZE.json',dict(lambda_s=selected['lambda_s'],stage_A_validation=selected['validation_aggregate'],
            config_sha256=self.plan['config_sha256'],problem_sha256=self.m['quadratic_problem_sha256']))
        self.event('SMOOTHNESS_FROZEN',lambda_s=selected['lambda_s'],validation=selected['validation_aggregate'])

    def groups(self,index):
        model=SmoothCoefficientModel.load(WORK/'base_model.json');problem=self.load_problem();lo,hi=self.cfg['group_batches'][index]
        assert len(self.m['group_path'])==lo
        warm=np.array(self.m['group_path'][-1]['theta']) if lo else None
        for j in range(lo,hi):
            lam=self.m['lambda_group_max']*10**(-5*j/16)
            rec=fit_groups(problem,self.m['selected_lambda_s'],lam,model.size,self.cfg['solver'],start=warm,
                progress=lambda v:write(self.output/'solver_progress.json',dict(path_index=j,**v)))
            rec['path_index']=j;self.m['group_path'].append(rec);self.flush()
            self.check('group_KKT',rec['kkt_normalized'],1e-8,path_index=j)
            warm=np.array(rec['theta']);self.event('GROUP_PATH_POINT_COMPLETE',index=j,support=rec['support'],iterations=rec['iterations'],kkt=rec['kkt_normalized'])

    def freeze(self):
        model=SmoothCoefficientModel.load(WORK/'base_model.json');problem=self.load_problem();validation=self.blocks('validation')
        assert len(self.m['group_path'])==17 and all(r['converged'] for r in self.m['group_path'])
        def progress(records):self.m['support_refits']=records;self.flush()
        records,selected=refit_and_select(model,problem,validation,self.m['group_path'],self.m['selected_lambda_s'],.01,
            self.cfg['selection']['tie_abs_error'],progress)
        self.m['support_refits']=records;self.m['selected']=selected
        if selected is None:raise ScientificStop('NO_ACCEPTABLE_VALIDATION_MODEL: preserve fixed path; no final exposure')
        reproduced=refit(self.load_problem(),selected['lambda_s'],selected['support'],model.size)
        delta=float(np.linalg.norm(np.array(reproduced['theta'])-selected['theta'])/max(np.linalg.norm(selected['theta']),1e-30))
        self.check('deterministic_refit_reproduction',delta,1e-10)
        write(self.output/'refit_reproduction.json',dict(relative_coefficient_norm_discrepancy=delta,kkt=reproduced['kkt_normalized']))
        model.set_fit(selected['theta'],selected['lambda_s'],selected['first_lambda_g']);model.save(WORK/'fitted_model.json')
        np.savez_compressed(WORK/'coefficient_blocks.npz',scaled=model.theta,physical=model.theta*(model.target_scale/model.structure_scales)[:,None])
        component_hash=lambda v:hashlib.sha256(np.asarray(v,dtype=np.float64).tobytes()).hexdigest()
        freeze=dict(task_id=TASK,config_sha256=self.plan['config_sha256'],source_manifest_sha256=sha(WORK/'source_manifest.json'),
            datasets={k:r['sha256'] for k,r in self.m['blocks'].items()},fitted_model_sha256=sha(WORK/'fitted_model.json'),
            coefficient_arrays_sha256=sha(WORK/'coefficient_blocks.npz'),structural_scales_sha256=component_hash(model.structure_scales),
            target_scale_sha256=component_hash(model.target_scale),knots_sha256=[component_hash(k) for k in model.knots],
            active_channels=list(model.active_channels),active_channels_sha256=hashlib.sha256(json.dumps(model.active_channels).encode()).hexdigest(),
            lambda_s=selected['lambda_s'],lambda_g=selected['first_lambda_g'],raw_inputs=self.cfg['spectral_coordinates'],
            final_exposure_before_freeze=False,source_answer_used=False)
        write(WORK/'SMOOTH_SELECTION_FREEZE.json',freeze);self.m['selection_freeze_sha256']=sha(WORK/'SMOOTH_SELECTION_FREEZE.json')
        self.event('SMOOTH_SELECTION_FROZEN',sha256=self.m['selection_freeze_sha256'],active_channels=list(model.active_channels))
        for role in ('train','validation'):self.evaluate(role,model)
        xi=np.linspace(*self.cfg['surface_grid']['xi_bar']);gap=np.linspace(*self.cfg['surface_grid']['gap'])
        xx,dd=np.meshgrid(xi,gap,indexing='ij');values=model.coefficients(dict(xi_bar=xx.ravel(),gap=dd.ravel()))
        np.savez_compressed(WORK/'coefficient_surfaces.npz',xi_bar=xi,gap=gap,
            **{'C_'+name:values[:,i].reshape(81,81) for i,name in enumerate(self.cfg['structures'])})
        # Numerical output only, no comparison against any source coefficient.
        import csv
        with (WORK/'coefficient_surface_samples.csv').open('w',newline='',encoding='utf-8') as f:
            writer=csv.writer(f);writer.writerow(['xi_bar','gap']+['C_'+n for n in self.cfg['structures']])
            writer.writerows(np.column_stack((xx.ravel(),dd.ravel(),values)))

    def evaluate(self,role,model,mid=None):
        for key,b in self.blocks(role).items():
            if mid is not None and not key.startswith(mid+'_'):continue
            er=response_error(model.predict(b['spectral'],b['structures']),b['target'])
            self.m['response_errors'].append(dict(role=role,block=key,**er))

    def diagnostics(self):
        for mid in ('M5','M6'):self.build_model_data(mid)
        self.evaluate('previously_exposed_diagnostic',SmoothCoefficientModel.load(WORK/'fitted_model.json'))

    def final_model(self,mid):
        self.build_model_data(mid);self.evaluate('final_test',SmoothCoefficientModel.load(WORK/'fitted_model.json'),mid)
        if mid=='M8':
            rows=[r for r in self.m['response_errors'] if r['role']=='final_test'];assert len(rows)==10
            rms=float(np.sqrt(np.mean([r['relative_l2']**2 for r in rows])));worst=max(r['relative_l2'] for r in rows)
            passed=all(r['relative_l2']<.01 for r in rows) and rms<.005
            self.m['final_summary']=dict(equal_block_rms=rms,worst_block=worst,blocks=10,passed=passed)
            self.m['complete']=True
            if not passed:raise ScientificStop('FINAL_TARGET_FAILED: preserve frozen coefficients and all exposed results')

    def run(self):
        try:
            self.integrity()
            if self.stage.startswith('groups_'):self.groups(int(self.stage[-1]))
            elif self.stage=='test_m7':self.final_model('M7')
            elif self.stage=='test_m8':self.final_model('M8')
            else:getattr(self,self.stage)()
            self.m['completed_stages'].append(self.stage)
        except Exception as exc:
            self.m['stop_reason']=str(exc);self.m['traceback']=traceback.format_exc()
            self.m['status']='BLOCKED' if isinstance(exc,(SpectralDomainError,PermissionError)) else 'FAILED'
            write(WORK/'STOP.json',dict(status=self.m['status'],reason=str(exc),traceback=self.m['traceback']))
            print(self.m['traceback'],flush=True)
        self.flush();return self.m
