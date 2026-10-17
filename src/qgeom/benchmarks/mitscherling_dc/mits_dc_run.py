"""Bounded staged executor for the supplied source-restricted DC ticket."""
from datetime import datetime,timezone
import ast
import hashlib
import inspect
import json
import os
from pathlib import Path
import platform
import shutil
import time
import traceback
import numpy as np
import qgeom.observables.kubo as kubo; import qgeom.benchmarks.mitscherling_dc.spectral as spectral; import qgeom.benchmarks.mitscherling_dc.features as dc_features; import qgeom.benchmarks.mitscherling_dc.mits_dc_model as mits_dc_model
from qgeom.benchmarks.mitscherling_dc.basis import CandidateLibrary
from qgeom.observables.dc_conductivity import DCSymmetricConductivity
from qgeom.core.quadrature import EnergyQuadrature
from qgeom.discovery.sparse_baseline import discover_formula, response_error
from qgeom.core.domain import periodic_grid

ROOT=Path(__file__).resolve().parents[4];TASK='MITS_DC_T001';WORK=ROOT/'workflow/work'/TASK
SOURCE_FILES=['src/qgeom/'+n+'.py' for n in ('kubo','spectral','basis','observables','quadrature','dc_features',
    'mits_dc_model','mits_dc_run','discovery','q1_discovery_fit','q1_discovery_model','geometry','q1_geometry','physics')]
SOURCE_FILES+=['tests/test_mits_dc.py','scripts/run_task.py','scripts/run_support.py','scripts/prepare_mits_dc.py',
    'examples/mitscherling_dc_metric/run.py',
    'configs/MITS_DC_T001.json','examples/mitscherling_dc_metric/hamiltonian_condition_split.json',
    'examples/mitscherling_dc_metric/candidate_library.json','workflow/inbox/MITS_DC_T001.md']

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8');os.replace(tmp,p)

class ScientificStop(RuntimeError):pass

class Experiment:
    def __init__(self,output,stage):
        self.output=Path(output);self.stage=stage;self.plan=read(WORK/'prepared_plan.json');self.cfg=self.plan['config']
        self.cache=WORK/'cache';self.cache.mkdir(exist_ok=True)
        self.models={p['id']:p for p in self.cfg['models']};self.library=CandidateLibrary(self.cfg['candidates'])
        self.m=read(WORK/'scientific_state.json') if (WORK/'scientific_state.json').exists() else dict(
            task_id=TASK,completed_stages=[],checks=[],required_failures=[],gaps={},geometry={},blocks={},
            quadrature_rows=[],refinement={},events=[],label_maximum_imaginary=0.,label_minimum=None,
            source_final_formula_inspected=False,source_answer_comparison_performed=False,
            versions=dict(python=platform.python_version(),numpy=np.__version__,platform=platform.platform()))
        self.context={};self.bases={};self.start=time.perf_counter()

    def flush(self):
        write(WORK/'scientific_state.json',self.m);write(self.output/'metrics.json',self.m)

    def event(self,name,**extra):
        v=dict(utc=datetime.now(timezone.utc).isoformat(),event=name,stage=self.stage,**extra)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(v)+'\n');f.flush();os.fsync(f.fileno())
        self.m['events'].append(v);print(name,extra,flush=True)

    def check(self,name,value,limit,reason='NUMERICAL_QUALITY_STOP'):
        ok=bool(np.isfinite(value) and value<=limit)
        rec=dict(stage=self.stage,**self.context,name=name,value=float(value) if np.isfinite(value) else None,
            limit=float(limit),status='PASS' if ok else 'FAIL')
        self.m['checks'].append(rec)
        if not ok:self.m['required_failures'].append(rec);raise ScientificStop(reason+': '+name)

    def compare(self,name,a,b,limit=1e-10):
        self.check(name,float(np.max(np.abs(a-b)))/max(1.,float(np.max(np.abs(a))),float(np.max(np.abs(b)))),limit)

    def integrity(self):
        assert os.environ['QGEOM_TASK_ID']==TASK and os.environ['QGEOM_ACCOUNTED_RUN']
        assert self.stage not in self.m['completed_stages'],'Reuse completed stage'
        assert sha(ROOT/f'configs/{TASK}.json')==self.plan['config_sha256']
        assert sha(ROOT/'examples/mitscherling_dc_metric/candidate_library.json')==self.plan['library_sha256']
        assert sha(ROOT/'examples/mitscherling_dc_metric/hamiltonian_condition_split.json')==self.plan['split_sha256']
        for rel,h in self.plan['protected_sha256'].items():assert sha(ROOT/rel)==h,rel
        sources={p:sha(ROOT/p) for p in SOURCE_FILES}
        if (WORK/'source_manifest.json').exists():assert sources==read(WORK/'source_manifest.json'),'Scientific source changed after freeze'
        else:
            write(WORK/'source_manifest.json',sources)
            for rel in SOURCE_FILES:
                dst=WORK/'executed_source'/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/rel,dst)
            self.event('SOURCE_AND_MANIFESTS_FROZEN',source_sha256=sha(WORK/'source_manifest.json'),
                library_sha256=self.plan['library_sha256'],split_sha256=self.plan['split_sha256'])
        for name in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
            assert os.environ[name]=='2'
        if self.stage!='preflight':
            freeze=read(WORK/'QUADRATURE_FREEZE.json');self.quad=EnergyQuadrature(freeze['selected_order'])
        for module,forbidden in [(kubo,['dc_features','basis','spectral','q1_','eig','eigh','eigvalsh']),
            (dc_features,['kubo','observables','symmetric_dc_integrand']),
            (spectral,['kubo','basis','dc_features','observables'])]:
            tree=ast.parse(inspect.getsource(module))
            names=[]
            for node in ast.walk(tree):
                if isinstance(node,ast.Import):names.extend(a.name for a in node.names)
                elif isinstance(node,ast.ImportFrom):names.append(node.module or '')
                elif isinstance(node,ast.Call):
                    names.append(node.func.attr if isinstance(node.func,ast.Attribute) else node.func.id if isinstance(node.func,ast.Name) else '')
            violations=[name for name in names if any(name==f or (f.endswith('_') and name.startswith(f)) for f in forbidden)]
            self.check('dependency_direction_'+module.__name__,len(violations),0)

    def base(self,mid,n):
        if (mid,n) in self.bases:return self.bases[(mid,n)]
        if self.models[mid]['role']=='final_test':
            assert self.stage=='final' and (WORK/'SELECTION_FREEZE.json').exists(),'Reserved features gated by freeze'
        x,y=periodic_grid(n);p=self.models[mid];mat=mits_dc_model.matrices(x,y,p)
        self.context=dict(model=mid,N=n)
        for key,a in mat.items():self.compare(key+'_hermitian',a,np.swapaxes(a.conj(),-1,-2))
        bands=dc_features.band_geometry(mat['H'],mat['vx'],mat['vy'],2*np.pi/n,metric_backend='projector_fd')
        self.check('minimum_gap',1.-float(bands['gap'].min()),0,'UNSAFE_SPECTRUM_STOP')
        diag=mits_dc_model.analytic_metric_diagnostic(x,y,p)
        errors={k:response_error(bands['structures'][k],diag[k]) for k in ('gxx','gyy','gxy')}
        self.m['geometry'][mid+'_N'+str(n)]=dict(errors=errors,minimum_gap=float(bands['gap'].min()))
        for key,er in errors.items():self.check(key+'_FD_relative',er['relative_l2'],self.cfg['tolerance']['metric_relative_N64']*(64/n)**2)
        self.m['gaps'][mid]=dict(minimum_direct_gap=float(bands['gap'].min()),grid=n,stage=self.stage)
        b=dict(x=x,y=y,mat=mat,bands=bands);self.bases[(mid,n)]=b
        return b

    def observable(self,c,quad=None):
        return DCSymmetricConductivity(temperature=c['temperature'],gamma=c['gamma'],
            chemical_potential=c['chemical_potential'],quadrature=quad or self.quad)

    def label_checks(self,qa):
        self.check('green_inverse_residual',qa['inverse_residual_max'],1e-10)
        self.check('spectral_Hermitian',qa['spectral_hermitian_max'],1e-10)
        self.check('spectral_positive',-qa['spectral_min_eigenvalue'],1e-11)
        self.check('label_imaginary',qa['label_imaginary_max'],1e-10)
        self.check('label_nonnegative',-qa['label_minimum'],1e-11)
        self.m['label_maximum_imaginary']=max(self.m['label_maximum_imaginary'],qa['label_imaginary_max'])
        self.m['label_minimum']=min(self.m['label_minimum'] if self.m['label_minimum'] is not None else float('inf'),qa['label_minimum'])

    def preflight(self):
        self.event('PREFLIGHT_BEGIN')
        # All six prescribed safety gaps before fitting, without reserved response/features.
        # dz >= m-bx-by > 0 and equality with dx=dy=0 at k=0 proves this is the global minimum.
        for mid,p in self.models.items():
            at0=mits_dc_model.matrices(np.array([0.]),np.array([0.]),p)['H']
            energies=np.linalg.eigvalsh(at0);observed=float(energies[0,1]-energies[0,0])
            lower=2*(p['m']-p['bx']-p['by'])
            self.context=dict(model=mid,scope='spectrum_only_safety')
            self.compare('gap_bound_attained_at_origin',observed,lower)
            self.check('safe_direct_gap',1.-observed,0,'UNSAFE_SPECTRUM_STOP')
            self.m['gaps'][mid]=dict(minimum_direct_gap=observed,analytic_global_lower_bound=lower,
                stage='preflight',scope='one k=0 spectrum only, no label/feature evaluation')
        self.event('ALL_MINIMUM_GAPS_CHECKED_SPECTRUM_ONLY')
        for mid in self.cfg['geometry_diagnostic_models']:
            coarse=self.base(mid,32);fine=self.base(mid,64)
            for key in ('gxx','gyy','gxy'):
                ratio=self.m['geometry'][mid+'_N64']['errors'][key]['relative_l2']/self.m['geometry'][mid+'_N32']['errors'][key]['relative_l2']
                self.check(key+'_N32_N64_ratio',ratio,.35)
            u=coarse['bands']['vectors'];rng=np.random.default_rng(711)
            phased=u*np.exp(1j*rng.uniform(-np.pi,np.pi,u.shape[:-2]+(2,)))[...,None,:]
            gauge=dc_features.projector_metric(phased,2*np.pi/32)
            for key in gauge:self.compare('gauge_'+key,gauge[key],coarse['bands']['structures'][key])
        p=self.models['M1'];x=np.array([-.8,.2,1.1]);y=np.array([.3,-1.2,2.])
        mat=mits_dc_model.matrices(x,y,p);eps=1e-5
        plus=mits_dc_model.matrices(x+eps,y,p);minus=mits_dc_model.matrices(x-eps,y,p)
        self.compare('vertex_finite_difference',(plus['H']-minus['H'])/(2*eps),mat['vx'],1e-8)
        en=np.array([-.7,.1,.8]);gr,ga=kubo.green_functions(mat['H'],en,-1.5,.18)
        for sign,g in ((1,gr),(-1,ga)):
            ref=np.linalg.inv((en[:,None,None,None]-1.5+sign*.18j)*np.eye(2)-mat['H'][None])
            self.compare('inverse_vs_numpy_'+str(sign),g,ref)
        qcfg=self.cfg['quadrature'];orders=qcfg['orders'];computed={}
        for mid in qcfg['models']:
            b=self.base(mid,64);take=(slice(None,None,8),slice(None,None,8))
            for c in self.cfg['conditions']:
                for order in orders:
                    q=EnergyQuadrature(order);nodes,weights=q.nodes_weights()
                    yy,qa=self.observable(c,q).evaluate(b['mat']['H'][take],b['mat']['vx'][take])
                    self.context=dict(model=mid,condition=c['id'],order=order,scope='quadrature_subset');self.label_checks(qa)
                    pp=spectral.primitive_integrals(b['bands']['energies'][take],nodes,weights,c['temperature'],c['chemical_potential'],c['gamma'])
                    computed[(mid,c['id'],order)]=dict(y=yy.real,**pp)
        passed={order:True for order in orders[:-1]}
        for mid in qcfg['models']:
            for c in self.cfg['conditions']:
                for lo,hi in zip(orders[:-1],orders[1:]):
                    for name in ('y','Ipp','Imm','Ipm'):
                        a=computed[(mid,c['id'],lo)][name];b=computed[(mid,c['id'],hi)][name]
                        mask=np.abs(b)>qcfg['nonnegligible_absolute']
                        maximum=float(np.max(np.abs(a[mask]-b[mask])/np.abs(b[mask]))) if mask.any() else None
                        ok=maximum is None or maximum<qcfg['relative_limit'];passed[lo]&=ok
                        self.m['quadrature_rows'].append(dict(model=mid,condition=c['id'],quantity=name,low_order=lo,high_order=hi,
                            relative_l2=response_error(a,b)['relative_l2'],maximum_pointwise_relative=maximum,
                            retained_points=int(mask.sum()),total_points=int(mask.size),passed=bool(ok)))
        accepted=[order for order in orders[:-1] if passed[order]]
        if not accepted:raise ScientificStop('QUADRATURE_STOP: no prescribed adjacent-order pair passed')
        selected=min(accepted);self.m['quadrature_order']=selected
        self.m['fermi_derivative_omitted_mass']=float(2/(np.exp(4/.15)+1))
        write(WORK/'QUADRATURE_FREEZE.json',dict(selected_order=selected,orders_tested=orders,interval=[-4,4],
            selection_before_fit=True,config_sha256=self.plan['config_sha256'],all_pair_pass=passed))
        # Save valid preflight geometry and sampled labels; primary full-grid data are distinct.
        for (mid,n),b in self.bases.items():
            np.savez_compressed(self.cache/f'{mid}_N{n}_bands.npz',energies=b['bands']['energies'],vectors=b['bands']['vectors'],
                gap=b['bands']['gap'],**b['bands']['structures'])
        self.event('QUADRATURE_FROZEN',order=selected)

    def case(self,mid,n,conditions):
        self.event('MODEL_RESPONSE_BEGIN',model=mid,N=n,role=self.models[mid]['role'])
        key=(mid,n);path=self.cache/f'{mid}_N{n}_bands.npz'
        if path.exists():
            x,y=periodic_grid(n);mat=mits_dc_model.matrices(x,y,self.models[mid])
            with np.load(path,allow_pickle=False) as f:
                bands={k:f[k] for k in ('energies','vectors','gap')}
                bands['structures']={k:f[k] for k in f.files if k not in bands}
            b=dict(x=x,y=y,mat=mat,bands=bands);self.bases[key]=b
        else:b=self.base(mid,n)
        blocks={}
        for c in conditions:
            cid=mid+'_'+c['id'];self.context=dict(model=mid,N=n,condition=c['id'])
            yy,qa=self.observable(c).evaluate(b['mat']['H'],b['mat']['vx']);self.label_checks(qa)
            xx,primitives=dc_features.design_matrix(b['bands'],c,self.quad,self.library)
            record=dict(X=xx.reshape(-1,len(self.library.names)),y=yy.real.reshape(-1))
            file=self.cache/f'{cid}_N{n}.npz';assert not file.exists(),'Existing block must be reused'
            np.savez_compressed(file,**record)
            blocks[cid]=record
            self.m['blocks'][cid+'_N'+str(n)]=dict(model=mid,condition=c['id'],N=n,role=self.models[mid]['role'],
                qa=qa,rows=n*n,path=file.relative_to(ROOT).as_posix(),sha256=sha(file))
            self.flush()
        return blocks

    def data(self):
        for mid in ('M1','M2','M3','M4'):self.case(mid,64,self.cfg['conditions'])
        self.event('TRAIN_VALIDATION_DATA_COMPLETE',blocks=24)

    def load_blocks(self,ids):
        blocks={}
        for mid in ids:
            for c in self.cfg['conditions']:
                cid=mid+'_'+c['id'];path=self.cache/f'{cid}_N64.npz'
                assert sha(path)==self.m['blocks'][cid+'_N64']['sha256']
                with np.load(path,allow_pickle=False) as f:blocks[cid]={k:f[k] for k in f.files}
        return blocks

    def fit(self):
        train=self.load_blocks(['M1','M2','M3']);validation=self.load_blocks(['M4'])
        self.event('REGRESSION_BEGIN')
        result=discover_formula(train,validation,self.library,self.cfg,
            progress=lambda result:write(self.output/'partial_selection.json',result))
        write(WORK/'selection_table.json',result);self.m['regression']=result
        for name,rec in [('full_OLS',result['full_ols'])]+[('refit_'+str(i),r) for i,r in enumerate(result['refits'])]:
            self.context=dict(fit=name);self.check('OLS_stationarity',rec['stationarity'],1e-10)
        if result['selected'] is None:raise ScientificStop('VALIDATION_STOP: no acceptable fixed-path support')
        frozen=dict(task_id=TASK,selected=result['selected'],formula=result['formula'],claim=result['claim'],
            column_names=self.library.names,scales=result['scales'],library_sha256=self.plan['library_sha256'],
            split_sha256=self.plan['split_sha256'],config_sha256=self.plan['config_sha256'],
            quadrature_sha256=sha(WORK/'QUADRATURE_FREEZE.json'),source_manifest_sha256=sha(WORK/'source_manifest.json'),
            source_answer_comparison=False,test_exposure_before_freeze=False)
        write(WORK/'SELECTION_FREEZE.json',frozen)
        self.m['selection_freeze_sha256']=sha(WORK/'SELECTION_FREEZE.json')
        self.event('SELECTION_FROZEN',sha256=self.m['selection_freeze_sha256'],support=result['selected']['support'])

    def final(self):
        frozen=read(WORK/'SELECTION_FREEZE.json');assert sha(WORK/'SELECTION_FREEZE.json')==self.m['selection_freeze_sha256']
        beta=np.array(frozen['selected']['beta'])
        conditions=[c for c in self.cfg['conditions'] if c['id'] in self.cfg['refinement_conditions']]
        for mid in self.cfg['refinement_models']:
            blocks=self.case(mid,96,conditions)
            for cid,b in blocks.items():self.m['refinement'][cid]=response_error(b['X']@beta,b['y'])
        self.m['final_test_errors']={}
        for mid in ('M5','M6'):
            self.event('FINAL_TEST_EXPOSURE_START',model=mid,freeze_sha256=self.m['selection_freeze_sha256'])
            blocks=self.case(mid,64,self.cfg['conditions'])
            for cid,b in blocks.items():
                pred=b['X']@beta;er=response_error(pred,b['y'])
                self.m['final_test_errors'][cid]=dict(**er,goal_met=bool(er['relative_l2']<.01))
                np.savez_compressed(self.cache/(cid+'_prediction.npz'),prediction=pred)
        self.m['final_summary']=dict(equal_block_relative_l2=float(np.sqrt(np.mean([r['relative_l2']**2 for r in self.m['final_test_errors'].values()]))),
            maximum_block_relative_l2=max(r['relative_l2'] for r in self.m['final_test_errors'].values()),
            all_goals_met=all(r['goal_met'] for r in self.m['final_test_errors'].values()))
        self.check('freeze_unchanged',int(sha(WORK/'SELECTION_FREEZE.json')!=self.m['selection_freeze_sha256']),0)
        self.event('FINAL_TEST_COMPLETE',summary=self.m['final_summary'])

    def run(self):
        try:
            self.integrity();getattr(self,self.stage)()
            self.m['completed_stages'].append(self.stage)
            self.event('STAGE_COMPLETE',completed_stage=self.stage)
            self.m['complete']=self.m['completed_stages']==self.cfg['phases']
        except Exception as exc:
            self.m['stop_reason']=str(exc);self.m['traceback']=traceback.format_exc()
            if isinstance(exc,ScientificStop):write(WORK/'STOP.json',dict(reason=str(exc),stage=self.stage))
            print(self.m['traceback'],flush=True)
        self.m['last_stage_seconds']=time.perf_counter()-self.start;self.flush()
        return self.m
