"""MITS_DC_T002: change geometry only, with immutable cached response labels."""
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import traceback
import numpy as np
import qgeom.benchmarks.mitscherling_dc.features as dc_features; import qgeom.geometry.projectors as geometry; import qgeom.benchmarks.mitscherling_dc.mits_dc_model as mits_dc_model
from qgeom.benchmarks.mitscherling_dc.basis import CandidateLibrary
from qgeom.discovery.sparse_baseline import discover_formula, response_error
from qgeom.core.domain import periodic_grid
from qgeom.discovery.sparse_solvers import regress
from qgeom.core.quadrature import EnergyQuadrature

ROOT=Path(__file__).resolve().parents[4]
TASK='MITS_DC_T002';WORK=ROOT/'workflow/work'/TASK;PARENT=ROOT/'workflow/outbox/MITS_DC_T001'
SOURCE_FILES=['src/qgeom/'+n+'.py' for n in ('__init__','kubo','spectral','basis','quadrature',
    'dc_features','geometry','mits_dc_model','mits_dc_bias_run','discovery','q1_discovery_fit',
    'q1_discovery_model','q1_geometry','physics')]
SOURCE_FILES+=['tests/test_mits_dc_bias.py','scripts/run_task.py','scripts/run_support.py',
    'scripts/prepare_mits_dc_bias.py','configs/MITS_DC_T002.json','workflow/inbox/MITS_DC_T002.md']

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text(encoding='utf-8'))
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8');os.replace(tmp,p)

class Experiment:
    def __init__(self,output,stage):
        self.output=Path(output);self.stage=stage;self.plan=read(WORK/'prepared_plan.json');self.cfg=self.plan['config']
        self.cache=WORK/'cache';self.cache.mkdir(exist_ok=True)
        self.library=CandidateLibrary(self.cfg['candidates'],self.cfg['E0'])
        self.parents={Path(r['path']).stem:r for r in self.plan['reused_caches']}
        self.m=read(WORK/'scientific_state.json') if (WORK/'scientific_state.json').exists() else dict(
            task_id=TASK,completed_stages=[],checks=[],required_failures=[],metric_checks=[],nonmetric_checks=[],
            blocks={},events=[],raw_label_evaluations=0,source_answer_comparison=False,
            backend='spectral_projector',geometry_version=geometry.SPECTRAL_GEOMETRY_VERSION,versions=self.plan['versions'])

    def flush(self):
        write(WORK/'scientific_state.json',self.m);write(self.output/'metrics.json',self.m)

    def event(self,event,**extra):
        rec=dict(utc=datetime.now(timezone.utc).isoformat(),event=event,stage=self.stage,**extra)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(rec)+'\n');f.flush();os.fsync(f.fileno())
        self.m['events'].append(rec);print(event,extra,flush=True)

    def check(self,name,value,limit,**context):
        ok=bool(np.isfinite(value) and value<=limit)
        rec=dict(stage=self.stage,name=name,value=float(value) if np.isfinite(value) else None,
            limit=limit,passed=ok,**context)
        self.m['checks'].append(rec)
        if not ok:
            self.m['required_failures'].append(rec)
            raise ArithmeticError('Required check failed: '+name)

    def discrepancy(self,a,b):
        delta=np.asarray(a)-np.asarray(b);den=float(np.linalg.norm(b))
        return dict(relative_l2=float(np.linalg.norm(delta)/den) if den else float(np.linalg.norm(delta)),
            maximum_absolute=float(np.max(np.abs(delta))),reference_l2=den)

    def integrity(self):
        assert os.environ['QGEOM_TASK_ID']==TASK and os.environ['QGEOM_ACCOUNTED_RUN']
        assert self.stage not in self.m['completed_stages'],'Reuse completed stage'
        assert sha(ROOT/f'configs/{TASK}.json')==self.plan['config_sha256']
        for rel,h in self.plan['references'].items(): assert sha(ROOT/rel)==h, 'Parent changed: '+rel
        for rel,h in self.plan['protected_sha256'].items(): assert sha(ROOT/rel)==h, 'Protected evidence changed: '+rel
        sources={p:sha(ROOT/p) for p in SOURCE_FILES}
        if (WORK/'source_manifest.json').exists():
            assert sources==read(WORK/'source_manifest.json'),'Scientific source changed between stages'
        else:
            write(WORK/'source_manifest.json',sources)
            for rel in SOURCE_FILES:
                dst=WORK/'executed_source'/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/rel,dst)
            self.event('SOURCE_AND_CONFIGURATION_FROZEN',source_manifest_sha256=sha(WORK/'source_manifest.json'))
        for name in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
            assert os.environ[name]=='2'
        old=read(PARENT/'configuration.json')
        for key in ('conditions','candidates','E0','N','ridge','lasso','lasso_points','lasso_decades','selection'):
            assert self.cfg[key]==old[key], 'Frozen protocol changed: '+key
        for model,prior in zip(self.cfg['models'],old['models']):
            assert {k:v for k,v in model.items() if k!='role'}=={k:v for k,v in prior.items() if k!='role'}
            assert model['role']==(prior['role'] if model['id'] not in ('M5','M6') else 'previously_exposed_diagnostic')
        assert self.cfg['quadrature']==dict(order=160,interval=[-4.,4.])

    def load_parent(self,block):
        rec=self.parents[block+'_N64'];p=ROOT/rec['path']
        if not p.exists() or sha(p)!=rec['sha256']:
            raise ValueError('BLOCKED: cached label provenance invalid '+block)
        if block.startswith(('M5_','M6_')):
            assert self.stage=='final' and (WORK/'SELECTION_FREEZE_T002.json').exists()
            assert any(e['event']=='PREVIOUSLY_EXPOSED_DIAGNOSTIC_START' and e['model']==block[:2] for e in self.m['events'])
        with np.load(p,allow_pickle=False) as a:
            X,y=a['X'],a['y']
        assert X.shape==(4096,18) and y.shape==(4096,) and np.isfinite(X).all() and np.isfinite(y).all()
        return dict(X=X,y=y)

    def metric_diagnostics(self,model,bands,mat,x,y):
        mid=model['id'];v=bands['vectors'];e=bands['energies'];gap_tol=self.cfg['tolerance']['gap_tol']
        rng=np.random.default_rng(self.cfg['diagnostic']['gauge_seed']+int(mid[1:]))
        gauge=v*np.exp(1j*rng.uniform(-np.pi,np.pi,e.shape))[...,None,:]
        gx=geometry.spectral_projector_derivative(e,gauge,mat['vx'],0,gap_tol)
        gy=geometry.spectral_projector_derivative(e,gauge,mat['vy'],0,gap_tol)
        analytic=mits_dc_model.analytic_metric_diagnostic(x,y,model)
        fd=dc_features.band_geometry(mat['H'],mat['vx'],mat['vy'],2*np.pi/64,metric_backend='projector_fd')
        for component,ki,kj,pi,pj in [('gxx','vx','vx',gx,gx),('gyy','vy','vy',gy,gy),('gxy','vx','vy',gx,gy)]:
            production=bands['structures'][component]
            inter=geometry.quantum_metric_from_interband_matrix_elements(e,v,mat[ki],mat[kj],0,gap_tol)
            gauge_inter=geometry.quantum_metric_from_interband_matrix_elements(e,gauge,mat[ki],mat[kj],0,gap_tol)
            comparisons=[('projector_vs_interband',production,inter,1e-10),
                ('gauge_projector',geometry.quantum_metric_from_projector_derivatives(pi,pj),production,1e-10),
                ('gauge_interband',gauge_inter,inter,1e-10),('spectral_vs_analytic',production,analytic[component],1e-10),
                ('fd_vs_analytic',fd['structures'][component],analytic[component],None),
                ('fd_vs_spectral',fd['structures'][component],production,None)]
            for name,a,b,limit in comparisons:
                er=self.discrepancy(a,b)
                self.m['metric_checks'].append(dict(model=mid,N=64,component=component,comparison=name,
                    role=model['role'],**er,limit=limit,passed=er['relative_l2']<=limit if limit is not None else None))
                if limit is not None:self.check(name,er['relative_l2'],limit,model=mid,component=component)
        return fd

    def rebuild(self,model):
        mid=model['id'];x,y=periodic_grid(64);mat=mits_dc_model.matrices(x,y,model)
        bands=dc_features.band_geometry(mat['H'],mat['vx'],mat['vy'],metric_backend=self.cfg['metric_backend'],
            gap_tol=self.cfg['tolerance']['gap_tol'])
        fd=self.metric_diagnostics(model,bands,mat,x,y)
        quad=EnergyQuadrature(self.cfg['quadrature']['order'],*self.cfg['quadrature']['interval'])
        for condition in self.cfg['conditions']:
            block=mid+'_'+condition['id'];prior=self.load_parent(block)
            X,primitives=dc_features.design_matrix(bands,condition,quad,self.library);X=X.reshape(-1,18)
            fdX=self.library.evaluate(primitives,fd['structures'],fd['gap']).reshape(-1,18)
            self.check('FD_fallback_reproduces_parent_X',self.discrepancy(fdX,prior['X'])['relative_l2'],1e-12,block=block)
            for i in range(6):
                er=self.discrepancy(X[:,i],prior['X'][:,i])
                self.m['nonmetric_checks'].append(dict(block=block,candidate=self.library.names[i],**er,limit=1e-12,
                    passed=er['relative_l2']<=1e-12))
                self.check('nonmetric_column',er['relative_l2'],1e-12,block=block,column=i)
            assert np.isfinite(X).all()
            path=self.cache/(block+'_N64.npz');assert not path.exists(),'Reuse existing features'
            np.savez_compressed(path,X=X,y=prior['y'])
            self.m['blocks'][block]=dict(model=mid,condition=condition['id'],role=model['role'],N=64,
                path=path.relative_to(ROOT).as_posix(),sha256=sha(path),parent=self.parents[block+'_N64'],
                label_array_sha256=hashlib.sha256(prior['y'].tobytes()).hexdigest(),label_reused=True,
                backend='spectral_projector',geometry_version=geometry.SPECTRAL_GEOMETRY_VERSION,
                geometry_sha256=sha(ROOT/'src/qgeom/geometry.py'))
        self.event('FEATURES_BUILT_FROM_CACHED_LABELS',model=mid,blocks=6)
        self.flush()

    def blocks(self,role):
        result={}
        for key,rec in self.m['blocks'].items():
            if rec['role']!=role:continue
            p=ROOT/rec['path'];assert sha(p)==rec['sha256']
            with np.load(p,allow_pickle=False) as a:result[key]=dict(X=a['X'],y=a['y'])
        return result

    def preflight(self):
        self.event('PARENT_PROVENANCE_VERIFIED',cached_blocks=len(self.parents),raw_label_regeneration=False)

    def data(self):
        for model in self.cfg['models']:
            if model['role'] in ('train','validation'):self.rebuild(model)

    def fit(self):
        training,validation=self.blocks('train'),self.blocks('validation')
        assert len(training)==18 and len(validation)==6
        reg=discover_formula(training,validation,self.library,self.cfg,
            progress=lambda v:write(WORK/'selection_partial.json',v))
        self.m['regression']=reg;write(WORK/'selection_table.json',reg)
        if reg['selected'] is None:raise ArithmeticError('No acceptable support under unchanged rules')
        self.event('SELECTION_COMPLETED',support=reg['selected']['support'])
        freeze=dict(task_id=TASK,selected=reg['selected'],formula=reg['formula'],claim=reg['claim'],
            column_names=reg['column_names'],scales=reg['scales'],metric_backend='spectral_projector',
            geometry_version=geometry.SPECTRAL_GEOMETRY_VERSION,geometry_sha256=sha(ROOT/'src/qgeom/geometry.py'),
            config_sha256=self.plan['config_sha256'],parent_references=self.plan['references'],
            source_manifest_sha256=sha(WORK/'source_manifest.json'),blocks=self.m['blocks'].copy(),
            source_answer_comparison=False,previously_exposed_diagnostics_accessed=False,
            forced_old_support_refit_precedes_selection=False)
        write(WORK/'SELECTION_FREEZE_T002.json',freeze)
        self.m['selection_freeze_sha256']=sha(WORK/'SELECTION_FREEZE_T002.json')
        self.event('SELECTION_FROZEN',sha256=self.m['selection_freeze_sha256'])
        # This comparison occurs only after the independently selected formula is frozen.
        old=read(PARENT/'SELECTION_FREEZE.json')['selected']
        X=np.concatenate([b['X'] for b in training.values()]);y=np.concatenate([b['y'] for b in training.values()])
        scales=np.array(reg['scales']);forced=regress(X/scales,y,old['support'])
        beta=np.array(forced['scaled_coefficients'])/scales
        errors={k:response_error(b['X']@beta,b['y']) for k,b in validation.items()}
        forced.update(beta=beta.tolist(),validation_errors=errors,
            training_error=response_error(X@beta,y),validation_aggregate=float(np.sqrt(np.mean([r['relative_l2']**2 for r in errors.values()]))))
        idx=self.library.names.index('Ipm_D1_gxx');ratio=float(abs(beta[idx])/self.cfg['diagnostic']['D1_reference_denominator'])
        # The ticket compares sparse-model validation quality; it does not
        # require support cardinality to be no larger than in T001.
        good=reg['selected']['validation_aggregate']<=old['validation_aggregate']
        category='A' if ratio<=.1 and good else 'B' if ratio<.5 else 'C'
        comparison=dict(old_fd_fit_reused=True,old_fd_source='MITS_DC_T001/SELECTION_FREEZE.json',
            old_fd=old,spectral_old_support=forced,r_D1=ratio,
            denominator=self.cfg['diagnostic']['D1_reference_denominator'],category=category,
            equally_good_or_better_sparse_validation=good,used_for_selection=False)
        self.m['forced_old_support']=comparison
        write(WORK/'forced_old_support_refit.json',comparison)
        self.event('FORCED_OLD_SUPPORT_DIAGNOSTIC_COMPLETED',r_D1=ratio,category=category)
        oldX=np.concatenate([self.load_parent(k)['X'] for k in training])
        self.m['correlations']=dict(column_names=self.library.names,
            spectral_centered_pearson=np.corrcoef(X,rowvar=False).tolist(),fd_centered_pearson=np.corrcoef(oldX,rowvar=False).tolist(),
            spectral_uncentered_cosine=reg['scaled_gram'],
            fd_uncentered_cosine=read(PARENT/'selection_table.json')['scaled_gram'],
            note='Centered Pearson is a diagnostic only; regression columns are not centered.')
        self.m['response_errors']=[dict(role=role,block=k,**response_error(b['X']@np.array(reg['selected']['beta']),b['y']))
            for role,blocks in [('train',training),('validation',validation)] for k,b in blocks.items()]
        self.flush()

    def final(self):
        assert sha(WORK/'SELECTION_FREEZE_T002.json')==self.m['selection_freeze_sha256']
        selected=read(WORK/'SELECTION_FREEZE_T002.json')['selected'];beta=np.array(selected['beta'])
        for model in self.cfg['models']:
            if model['role']=='previously_exposed_diagnostic':
                self.event('PREVIOUSLY_EXPOSED_DIAGNOSTIC_START',model=model['id'],selection_sha256=self.m['selection_freeze_sha256'])
                self.rebuild(model)
        rows=[]
        for k,b in self.blocks('previously_exposed_diagnostic').items():
            rows.append(dict(role='previously_exposed_diagnostic',block=k,**response_error(b['X']@beta,b['y'])))
        self.m['response_errors'].extend(rows)
        self.m['previously_exposed_summary']=dict(blocks=len(rows),
            aggregate_relative_l2=float(np.sqrt(np.mean([r['relative_l2']**2 for r in rows]))),
            worst_relative_l2=max(r['relative_l2'] for r in rows),used_for_selection=False)
        self.m['complete']=True

    def run(self):
        try:
            self.integrity();getattr(self,self.stage)()
            self.m['completed_stages'].append(self.stage)
        except Exception as exc:
            self.m['stop_reason']=str(exc);self.m['traceback']=traceback.format_exc()
            self.m['status']='BLOCKED' if isinstance(exc,ValueError) else 'FAILED'
            write(WORK/'STOP.json',dict(status=self.m['status'],reason=str(exc),traceback=self.m['traceback']))
            print(self.m['traceback'],flush=True)
        self.flush();return self.m
