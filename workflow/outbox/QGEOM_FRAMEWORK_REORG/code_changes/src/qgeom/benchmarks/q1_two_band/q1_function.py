"""One accounted NN002 experiment; fixed comparison and freeze-before-test."""
import copy
from datetime import datetime,timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import time
import traceback
import numpy as np
import scipy
import torch
from scipy.interpolate import BSpline
import qgeom.benchmarks.q1_two_band.q1_function_model as model
from qgeom.benchmarks.q1_two_band.q1_function_data import Data

ROOT=Path(__file__).resolve().parents[4];TASK='Q1_2B_NN002';WORK=ROOT/'workflow/work'/TASK
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,value):
    p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8');os.replace(tmp,p)
def error(pred,label):
    d=pred-label;den=float(np.linalg.norm(label))
    return dict(relative_l2=float(np.linalg.norm(d)/den) if den else None,absolute_rms=float(np.sqrt(np.mean(np.abs(d)**2))),
        maximum_absolute=float(np.max(np.abs(d))),reference_l2=den)
class Stop(RuntimeError):pass
class SeedTime(Exception):pass

class Evaluation:
    root=ROOT;work=WORK;sha=staticmethod(sha)
    def __init__(self,output):
        self.output=Path(output);self.plan=read(WORK/'prepared_plan.json');self.cfg=self.plan['config'];self.context={}
        self.started=time.perf_counter();self.models={};self.histories={}
        self.all_cases=self.cfg['reused_cases']+self.cfg['cases']
        self.m=dict(task_id=TASK,complete=False,stop_reason=None,required_failures=[],checks=[],families={},data_cases={},cases={},
            eigensolves=0,kubo_case_evaluations=0,cache_reuses=0,geometry_cache_reuses=0,gauge_diagnostics=0,
            formula_used_in_loss=False,coefficient_targets_used=False,analytic_geometry_used_for_training=False,
            versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,torch=torch.__version__),
            limits=self.cfg['limits'],prior_project_seconds=self.plan['prior_budget'],source_diagnostics_after_freeze=True)
    def event(self,event,**extra):
        rec=dict(utc=datetime.now(timezone.utc).isoformat(),elapsed_seconds=time.perf_counter()-self.started,event=event,**extra)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(rec)+'\n');f.flush();os.fsync(f.fileno())
        print(event,extra,flush=True)
    def check(self,name,value,limit,strict=False):
        ok=bool(np.isfinite(value) and (value<limit if strict else value<=limit))
        rec=dict(**self.context,name=name,value=float(value) if np.isfinite(value) else None,limit=float(limit),status='PASS' if ok else 'FAIL')
        self.m['checks'].append(rec)
        if not ok:self.m['required_failures'].append(rec);raise Stop('NUMERICAL_QUALITY_STOP: '+name)
    def budget(self):
        if time.perf_counter()-self.started>=self.cfg['limits']['science_soft_seconds']:raise Stop('BUDGET_STOP')
    def integrity(self):
        assert os.environ.get('QGEOM_ACCOUNTED_RUN') and os.environ.get('QGEOM_TASK_ID')==TASK
        assert not (WORK/'events.jsonl').exists(), 'Existing outcome access; inspect rather than replay'
        assert sha(ROOT/f'configs/{TASK}.json')==self.plan['config_sha256']
        for group in ('input_sha256','protected_sha256'):
            for rel,h in self.plan[group].items():assert sha(ROOT/rel)==h,rel
        torch.set_num_threads(2);torch.set_num_interop_threads(1)
        assert all(os.environ[k]=='2' for k in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'))
        self.m['threads']=dict(torch=2,interop=1,workers=1)
        sources=[p for p in (ROOT/'src/qgeom').glob('*.py')]+[ROOT/'tests/test_q1_function.py',ROOT/'scripts/run_task.py',ROOT/'scripts/run_support.py',ROOT/'scripts/prepare_q1_function.py',ROOT/f'configs/{TASK}.json',ROOT/f'workflow/inbox/{TASK}.md']
        source_hashes={p.relative_to(ROOT).as_posix():sha(p) for p in sources}
        write(self.output/'source_manifest.json',source_hashes)
        write(WORK/'evaluation_plan.json',dict(**self.plan,source_sha256=source_hashes))
        self.event('PLAN_FROZEN_BEFORE_DATA',plan_sha256=sha(WORK/'evaluation_plan.json'))
    def primitives(self):
        self.context=dict(stage='implementation')
        x=np.linspace(-1.,1.,31);k=model.knots(8)
        b=model.torch_basis(torch.tensor(x[:,None]),torch.tensor(k)).numpy()[:,0,:]
        reference=BSpline(k,np.eye(8),3)(x)
        self.check('torch_basis_vs_scipy',float(np.max(np.abs(b-reference))),2e-10)
        self.check('partition_of_unity',float(np.max(np.abs(b.sum(axis=1)-1))),1e-12)
        torch.manual_seed(777);net=model.MultKAN()
        z=torch.tensor([[.21,-.33,.17],[-.24,.41,-.28]],dtype=torch.float64,requires_grad=True)
        ok=torch.autograd.gradcheck(net,(z,),eps=1e-6,atol=1e-5,rtol=1e-4)
        self.check('multkan_autograd_gradcheck',int(not ok),0)
        # Test the physical head gradient independently of all physics labels.
        c=torch.tensor([[.2,.1,-.3,.4]],requires_grad=True,dtype=torch.float64)
        g=torch.tensor([[.4,-.2,.7,.3]],dtype=torch.float64);target=.12
        loss=((c*g).sum()-target)**2;grad=torch.autograd.grad(loss,c)[0]
        expected=2*((c*g).sum().detach()-target)*g
        self.check('head_gradient',float(torch.max(torch.abs(grad-expected))),1e-12)
    def dataset(self):
        self.data=Data(self)
        for c in self.cfg['reused_cases']:
            self.budget();self.event('CACHE_ACCESS',case_id=c['case_id'],role=c['role']);self.data.reused(c)
        for fam in self.cfg['families']:
            if fam['role']=='fresh_test':continue
            self.event('FAMILY_DATA_BEGIN',family_id=fam['family_id'],role=fam['role'])
            for c in self.cfg['cases']:
                if c['family_id']==fam['family_id']:self.budget();self.data.new(c,fam)
            if fam['family_id'] in self.cfg['refinement_families']:self.data.refine(fam)
        self.event('TRAIN_VALIDATION_DATA_COMPLETE',cases=len(self.data.samples))
    def score(self,weights,kind):
        records={}
        for c in self.all_cases:
            if c['role']!='validation':continue
            arr=self.data.samples[c['case_id']]
            coef=model.coefficients(weights,kind,arr['raw'],self.scales)
            pred=np.sum(coef*arr['geometry'],axis=1);records[c['case_id']]=error(pred,arr['label'])
        return float(np.sqrt(np.mean([r['relative_l2']**2 for r in records.values()]))),records
    def train(self):
        cases=[c for c in self.all_cases if c['role']=='training'];n=self.cfg['training_rows_per_case']
        self.scales=model.fit_scales(self.data.samples,cases,n);write(self.output/'training_scales.json',self.scales)
        pairs=model.pairs_for(cases,self.cfg['pair_names'])
        train=model.make_training(self.data.samples,cases,self.scales,n,pairs)
        self.m['training_design']=dict(cases=len(cases),rows=len(train['y']),paired_groups=len(pairs),paired_rows=len(train['plus']),
            case_loss='mean over cases of mean pointwise squared residual / case RMS squared',
            pair_loss='mean over opposite-tilt pairs of mean squared difference residual / pair-difference RMS squared',
            pair_weight=1.,source_law_in_training=False)
        self.event('SPLINE_FIT_BEGIN')
        spline_candidates,conditioning=model.fit_splines(train,self.cfg['spline']);self.m['spline_conditioning']=conditioning
        records=[]
        for candidate in spline_candidates:
            score,detail=self.score(candidate['weights'],'spline');candidate['validation_score']=score
            self.check('spline_stationarity',candidate['stationarity'],1e-7)
            records.append({k:v for k,v in candidate.items() if k!='weights'})
        chosen=min(spline_candidates,key=lambda c:c['validation_score']);self.models['spline']=('spline',chosen['weights'])
        np.savez_compressed(self.output/'spline_weights.npz',weights=chosen['weights'])
        self.m['spline_candidates']=records;self.m['spline_chosen_smoothness']=chosen['smoothness']
        self.event('SPLINE_FIT_COMPLETE',validation_score=chosen['validation_score'],rank=conditioning['unregularized_rank'])
        arrays={k:torch.from_numpy(np.ascontiguousarray(train[k])) for k in ('z','g','y','rms','plus','minus','pair_rms')}
        for seed in self.cfg['multkan']['seeds']:
            self.budget();self.train_seed(seed,arrays)
        # Freeze all models and selection before any fresh-test computation or source diagnostics.
        selected=min(self.m['neural_runs'],key=lambda r:r['best_validation_score'])['name']
        self.m['selected_neural_model']=selected
        freeze=dict(task_id=TASK,selected_neural_model=selected,scales=self.scales,config_sha256=self.plan['config_sha256'],
            weights={name:dict(path=('spline_weights.npz' if kind=='spline' else name+'_weights.npz'),
                sha256=sha(self.output/('spline_weights.npz' if kind=='spline' else name+'_weights.npz'))) for name,(kind,_) in self.models.items()},
            validation_selection_only=True,source_coefficients_used=False,geometry_basis=self.cfg['geometry'],raw_inputs=self.cfg['inputs'])
        write(self.output/'MODEL_FREEZE.json',freeze);write(WORK/'MODEL_FREEZE.json',freeze)
        self.m['model_freeze_sha256']=sha(WORK/'MODEL_FREEZE.json')
        self.event('ALL_MODELS_FROZEN',sha256=self.m['model_freeze_sha256'],selected_neural_model=selected)
    def train_seed(self,seed,a):
        cfg=self.cfg['multkan'];name='multkan_'+str(seed);torch.manual_seed(seed);net=model.MultKAN()
        optimizer=torch.optim.Adam(net.parameters(),lr=cfg['learning_rate']);rng=torch.Generator().manual_seed(seed)
        start=time.perf_counter();history=[];best=float('inf');best_state=None;best_stage=None;closures=0;steps=0
        self.event('MULTKAN_TRAIN_BEGIN',seed=seed)
        def loss_for(ids,pids,regularize=True):
            pred=(net(a['z'][ids])*a['g'][ids]).sum(dim=1)
            main=torch.mean(((pred-a['y'][ids])/a['rms'][ids])**2)
            pi=a['plus'][pids];mi=a['minus'][pids]
            cp=net(a['z'][pi]);cm=net(a['z'][mi])
            difference=(cp*a['g'][pi]).sum(dim=1)-(cm*a['g'][mi]).sum(dim=1)
            paired=torch.mean(((difference-(a['y'][pi]-a['y'][mi]))/a['pair_rms'][pids])**2)
            return main+paired+(net.regularization() if regularize else 0)
        def validate(stage,step,loss):
            nonlocal best,best_state,best_stage
            score,_=self.score(net,'multkan')
            history.append(dict(stage=stage,step=step,validation_score=score,training_batch_loss=loss,seconds=time.perf_counter()-start))
            if score<best:best=score;best_state=copy.deepcopy(net.state_dict());best_stage=stage
        validate('initial',0,None)
        for step in range(1,cfg['adam_steps']+1):
            if time.perf_counter()-start>=cfg['seconds_per_seed']-6:break
            lr=cfg['final_learning_rate']+.5*(cfg['learning_rate']-cfg['final_learning_rate'])*(1+math.cos(math.pi*(step-1)/cfg['adam_steps']))
            for group in optimizer.param_groups:group['lr']=lr
            ids=torch.randint(len(a['y']),(cfg['batch_size'],),generator=rng);pids=torch.randint(len(a['plus']),(cfg['batch_size'],),generator=rng)
            optimizer.zero_grad(set_to_none=True);loss=loss_for(ids,pids)
            if not torch.isfinite(loss):raise Stop('NONFINITE_TRAINING_STOP')
            loss.backward();optimizer.step();steps=step
            if step%cfg['validation_interval']==0:validate('adam',step,float(loss.detach()))
        validate('adam_final',steps,float(loss.detach()))
        net.load_state_dict(best_state)
        ids=torch.linspace(0,len(a['y'])-1,cfg['lbfgs_rows']).long();pids=torch.linspace(0,len(a['plus'])-1,cfg['lbfgs_rows']).long()
        lbfgs=torch.optim.LBFGS(net.parameters(),lr=1.,max_iter=cfg['lbfgs_max_iter'],max_eval=cfg['lbfgs_max_eval'],history_size=15,line_search_fn='strong_wolfe',tolerance_grad=1e-9,tolerance_change=1e-12)
        def closure():
            nonlocal closures
            if time.perf_counter()-start>=cfg['seconds_per_seed']:raise SeedTime()
            lbfgs.zero_grad(set_to_none=True);v=loss_for(ids,pids)
            if not torch.isfinite(v):raise Stop('NONFINITE_TRAINING_STOP')
            v.backward();closures+=1;return v
        stop='fixed_iteration_limit'
        try:lbfgs.step(closure);validate('lbfgs',steps,None)
        except SeedTime:stop='declared_seed_time_limit'
        net.load_state_dict(best_state);net.eval();self.models[name]=('multkan',net)
        model.save_network(self.output/(name+'_weights.npz'),net)
        self.histories[name]=history;write(self.output/(name+'_history.json'),history)
        run=dict(name=name,seed=seed,adam_steps=steps,lbfgs_closures=closures,seconds=time.perf_counter()-start,
            best_validation_score=best,best_stage=best_stage,stop=stop,parameters=sum(p.numel() for p in net.parameters()))
        self.m.setdefault('neural_runs',[]).append(run)
        self.event('MULTKAN_TRAIN_COMPLETE',**run)
    def final(self):
        self.event('SOURCE_DIAGNOSTICS_ENABLED_AFTER_FREEZE')
        from qgeom.benchmarks.q1_two_band.q1_function_post import evaluate_case, finish_diagnostics
        for fam in self.cfg['families']:
            if fam['role']!='fresh_test':continue
            self.event('FRESH_TEST_EXPOSURE_START',family_id=fam['family_id'],irreversible=True)
            for c in self.cfg['cases']:
                if c['family_id']==fam['family_id']:self.budget();self.data.new(c,fam)
            if fam['family_id'] in self.cfg['refinement_families']:self.data.refine(fam)
        samples=[]
        for c in self.all_cases:
            self.budget()
            arr=self.data.samples[c['case_id']] if c['role']=='training' else self.data.full(c)
            samples.extend(evaluate_case(self,c,arr))
        finish_diagnostics(self,samples)
        self.event('FINAL_EVALUATION_COMPLETE',cases=len(self.m['cases']))
    def run(self):
        try:
            self.integrity();self.primitives();self.dataset();self.train();self.final()
            self.context=dict(stage='preservation')
            for rel,h in self.plan['protected_sha256'].items():assert sha(ROOT/rel)==h,rel
            self.m['complete']=True
        except Exception as exc:
            self.m['stop_reason']=str(exc) if isinstance(exc,Stop) else 'IMPLEMENTATION_ERROR'
            self.m['traceback']=traceback.format_exc();print(self.m['traceback'],flush=True)
        self.m['elapsed_science_seconds']=time.perf_counter()-self.started
        self.m['histories']=self.histories
        write(self.output/'metrics.json',self.m)
        return self.m

def evaluate(output):return Evaluation(output).run()
