"""Bounded single-initialization neural pilot with freeze-before-test protocol."""
import copy
import csv
from datetime import datetime,timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import sys
import time
import traceback

import numpy as np
import torch
import qgeom.benchmarks.q1_two_band.q1_neural_data as data
from qgeom.benchmarks.q1_two_band.q1_neural_model import CoefficientNetwork, response, training_scales, original_coefficients, save_weights, load_weights

ROOT=Path(__file__).resolve().parents[4];TASK='Q1_2B_NN001';WORK=ROOT/'workflow/work'/TASK
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,value):
    temp=p.with_suffix(p.suffix+'.tmp');temp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8');os.replace(temp,p)
def exclusive(p,value):
    with p.open('x',encoding='utf-8') as f:
        json.dump(value,f,indent=2,allow_nan=False);f.write('\n');f.flush();os.fsync(f.fileno())


def spectral_error(pred,label):
    diff=pred-label;den=float(np.linalg.norm(label))
    return dict(relative_l2=float(np.linalg.norm(diff)/den) if den else None,absolute_l2=float(np.linalg.norm(diff)),
                absolute_rms=float(np.sqrt(np.mean(np.abs(diff)**2))),maximum_absolute=float(np.max(np.abs(diff))),
                reference_l2=den,mean_residual=[float(diff.real.mean()),float(diff.imag.mean())])


class TrainingWindow(Exception):pass


class Evaluation:
    def __init__(self,output):
        self.output=Path(output);self.plan=read(WORK/'prepared_plan.json');self.cfg=self.plan['config'];self.case=None
        self.m=dict(task_id=TASK,complete=False,stop_reason=None,required_failures=[],checks=[],datasets=[],
                    solver_calls=0,cache_reuses=0,adam_updates=0,lbfgs_closures=0,history=[],cases={},
                    network_initializations_for_training=1,hyperparameter_trials=1,trained_neural_network=False,
                    formula_used_in_loss=False,coefficient_targets_used=False,fresh_test_exposed=[],
                    versions=dict(python=platform.python_version(),numpy=np.__version__,torch=torch.__version__,platform=platform.platform()))
        self.arrays={}

    def event(self,event,**extra):
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),task_id=TASK,
                                   command_id=os.environ['QGEOM_ACCOUNTED_RUN'],event=event,case_id=self.case,**extra))+'\n')
            f.flush();os.fsync(f.fileno())

    def flush(self):write(self.output/'metrics.json',self.m)

    def check(self,name,value,limit=1e-10,strict=False):
        passed=bool(np.isfinite(value) and (value<limit if strict else value<=limit))
        item=dict(case_id=self.case,name=name,value=float(value) if np.isfinite(value) else None,
                  nonfinite=None if np.isfinite(value) else str(value),limit=limit,strict=strict,status='PASS' if passed else 'FAIL')
        self.m['checks'].append(item)
        if not passed:
            self.m['required_failures'].append(item);raise RuntimeError('NUMERICAL_QUALITY_STOP: '+name)

    def initialize(self):
        assert os.environ.get('QGEOM_TASK_ID')==TASK and os.environ.get('QGEOM_ACCOUNTED_RUN')
        state=read(ROOT/'workflow/state.json');assert state['active_task_id']==TASK and TASK in state['authorized_task_ids']
        for p,h in self.plan['input_sha256'].items():assert sha(ROOT/p)==h,p
        for p,h in self.plan['protected_sha256'].items():assert sha(ROOT/p)==h,p
        assert sha(ROOT/f'configs/{TASK}.json')==self.plan['config_sha256']
        assert sha(ROOT/f'workflow/inbox/{TASK}.md')==self.plan['ticket_sha256']
        torch.set_num_threads(2);torch.set_num_interop_threads(1);torch.use_deterministic_algorithms(True)
        self.m['threads']=dict(torch_intra=torch.get_num_threads(),torch_inter=torch.get_num_interop_threads(),
            environment={k:os.environ.get(k) for k in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')})
        assert all(v=='2' for v in self.m['threads']['environment'].values())
        paths=[p.relative_to(ROOT).as_posix() for p in (ROOT/'src/qgeom').glob('*.py')]
        paths += ['tests/test_q1_neural.py','scripts/run_task.py','scripts/run_support.py','scripts/prepare_q1_neural.py',f'configs/{TASK}.json',f'workflow/inbox/{TASK}.md']
        self.plan['executed_source_sha256']={p:sha(ROOT/p) for p in sorted(paths)}
        if (WORK/'evaluation_plan.json').exists():
            saved=read(WORK/'evaluation_plan.json')
            assert saved['config']==self.cfg and saved['input_sha256']==self.plan['input_sha256']
            assert not (WORK/'MODEL_FREEZE.json').exists(),'A frozen neural model cannot be retrained in this pilot'
            self.event('IMPLEMENTATION_REPAIR_PRESERVES_PLAN',current_source_sha256=self.plan['executed_source_sha256'])
        else:
            assert not (WORK/'events.jsonl').exists()
            exclusive(WORK/'evaluation_plan.json',self.plan)
            (WORK/'evaluation_plan.sha256').write_text(sha(WORK/'evaluation_plan.json')+'\n',encoding='utf-8')
            self.event('PLAN_FROZEN_BEFORE_DATA',sha256=sha(WORK/'evaluation_plan.json'),new_test_ids=self.cfg['splits']['fresh_test'])
        write(self.output/'source_manifest.json',self.plan['executed_source_sha256'])
        # Tiny implementation checks occur before any new physical outcome.
        torch.manual_seed(self.cfg['seed'])
        z=torch.randn(2,3,dtype=torch.float64,requires_grad=True)
        b=torch.randn(2,4,dtype=torch.float64);net=CoefficientNetwork()
        assert torch.autograd.gradcheck(lambda a:response(net(a),b),(z,),eps=1e-6,atol=1e-5,rtol=1e-4)
        self.check('head_autograd_gradcheck',0,0)
        c=torch.randn(2,4,dtype=torch.float64,requires_grad=True)
        response(c,b).sum().backward();self.check('head_gradient_equals_geometry',float(torch.max(torch.abs(c.grad-b))),1e-12)
        assert self.cfg['inputs']==['Delta','Sx','Sy'] and self.cfg['widths']==[3,32,32,4]
        assert set(self.cfg['splits']['fresh_test']).isdisjoint({f'H{i}' for i in range(1,9)})
        self.check('input_and_split_contract',0,0);self.flush()

    def dataset(self,p):
        cid=p['case_id'];self.case=cid
        role=next(k for k,v in self.cfg['splits'].items() if cid in v)
        if role=='fresh_test':
            assert (WORK/'MODEL_FREEZE.json').exists() and (WORK/'SYMBOLIC_FREEZE.json').exists()
        producing=['src/qgeom/q1_neural_data.py','src/qgeom/q1_kernel.py','src/qgeom/q1_geometry.py','src/qgeom/geometry.py','src/qgeom/physics.py','src/qgeom/q1_discovery_model.py']
        provenance=dict(parameters=p,N=256,producing_sha256={f:sha(ROOT/f) for f in producing})
        directory=WORK/'cache'/cid;ap=directory/'arrays.npz';mp=directory/'metadata.json'
        prior=[json.loads(line) for line in (WORK/'events.jsonl').read_text(encoding='utf-8').splitlines()]
        accessed=any(e['event']=='IMMINENT_DATA_ACCESS' and e['case_id']==cid for e in prior)
        if directory.exists():assert accessed and ap.exists() and mp.exists(),'Incomplete dataset; no automatic repeated solve'
        else:assert not accessed,'Previous solve exposure without valid cache'
        self.event('IMMINENT_DATA_ACCESS',role=role,source='task_cache' if directory.exists() else 'new_evaluation',
                   historically_exposed=role!='fresh_test',model_freeze_sha256=sha(WORK/'MODEL_FREEZE.json') if role=='fresh_test' else None)
        if role=='fresh_test':self.m['fresh_test_exposed'].append(cid)
        start=len(self.m['checks'])
        if directory.exists():
            meta=read(mp);assert meta['provenance']==provenance and meta['passed'] and sha(ap)==meta['sha256']
            with np.load(ap,allow_pickle=False) as f:arrays={k:f[k] for k in f.files}
            qa=meta['quality'];self.m['checks'].extend(meta['checks']);self.m['cache_reuses']+=1
        else:
            self.m['solver_calls']+=1
            arrays,qa=data.generate(p,self.check)
            if role!='fresh_test':
                # Stored witness values are independent audit evidence, not training targets.
                oldcfg=read(ROOT/'configs/Q1_2B_T005.json');ij=np.asarray(oldcfg['witness_indices']);ids=ij[:,0]*256+ij[:,1]
                with np.load(ROOT/f'workflow/outbox/Q1_2B_T005/witnesses/{cid}.npz',allow_pickle=False) as old:
                    self.check('saved_witness_label_match',float(np.max(np.abs(arrays['label'][ids]-old['Y_K']))),1e-12)
                    raw=arrays['raw'][ids];basis=arrays['geometry'][ids]
                    self.check('saved_witness_raw_match',float(np.max(np.abs(raw-np.column_stack((old['gap'],old['Sx'],old['Sy']))))),1e-12)
                    # Only this QA reconstructs the OLD library; it never reaches the NN.
                    legacy=np.column_stack([block*weight for block in (raw[:,1]*basis[:,0],raw[:,2]*basis[:,1],basis[:,2],basis[:,3]) for weight in (1/raw[:,0],np.ones(len(ids)),raw[:,0])])
                    self.check('saved_witness_geometry_match',float(np.max(np.abs(legacy-old['X_FD']))),1e-12)
            directory.mkdir(parents=True)
            np.savez_compressed(ap,**arrays)
            meta=dict(provenance=provenance,quality=qa,checks=self.m['checks'][start:],passed=True,sha256=sha(ap),
                      arrays={k:dict(shape=list(v.shape),dtype=str(v.dtype)) for k,v in arrays.items()})
            exclusive(mp,meta)
        self.arrays[cid]=arrays
        self.m['datasets'].append(dict(case_id=cid,role=role,rows=len(arrays['label']),cache_path=ap.relative_to(ROOT).as_posix(),
                                      sha256=sha(ap),metadata_path=mp.relative_to(ROOT).as_posix(),quality=qa,arrays=meta['arrays']))
        self.event('DATA_ACCESS_COMPLETED',role=role);self.case=None;self.flush()

    def validation(self,network,scales):
        errors={}
        for cid in self.cfg['splits']['validation']:
            a=self.arrays[cid];c=original_coefficients(network,a['raw'],scales)
            errors[cid]=spectral_error(np.sum(c*a['geometry'],axis=1),a['label'])
        score=float(np.sqrt(np.mean([e['relative_l2']**2 for e in errors.values()])))
        return score,errors

    def train(self):
        assert 'qgeom.q1_neural_post' not in sys.modules
        training=[self.arrays[c] for c in self.cfg['splits']['training']]
        raw=np.concatenate([a['raw'] for a in training]);basis=np.concatenate([a['geometry'] for a in training])
        label=np.concatenate([a['label'].real for a in training])
        scales=training_scales(raw,basis,label);self.scales=scales
        for name in ('input_std','geometry_rms'):
            self.check(name+'_positive',-float(min(scales[name])),0,strict=True)
        self.check('target_scale_positive',-scales['target_rms'],0,strict=True)
        write(self.output/'training_scales.json',dict(**scales,fitted_cases=self.cfg['splits']['training'],rows=len(raw)))
        z=torch.from_numpy((raw-np.asarray(scales['input_mean']))/np.asarray(scales['input_std']))
        g=torch.from_numpy(basis/np.asarray(scales['geometry_rms']));y=torch.from_numpy(label/scales['target_rms'])
        torch.manual_seed(self.cfg['seed']);network=CoefficientNetwork()
        rng=torch.Generator().manual_seed(self.cfg['seed'])
        cfg=self.cfg['optimizer'];optimizer=torch.optim.Adam(network.parameters(),lr=cfg['learning_rate'])
        best=float('inf');best_state=None;best_stage=None;best_update=0
        started=time.perf_counter();wall=cfg['training_wall_seconds']
        def validate(stage,update,loss):
            nonlocal best,best_state,best_stage,best_update
            score,errors=self.validation(network,scales)
            row=dict(stage=stage,update=update,batch_normalized_mse=loss,validation_score=score,validation_errors=errors,
                     training_elapsed_seconds=time.perf_counter()-started)
            self.m['history'].append(row)
            if score<best:
                best=score;best_state=copy.deepcopy(network.state_dict());best_stage=stage;best_update=update
                save_weights(WORK/'best_unfrozen_weights.npz',network)
                write(WORK/'best_unfrozen_record.json',row)
            self.flush()
            print(f'{stage} update={update} validation_R={score:.7g} elapsed={row["training_elapsed_seconds"]:.2f}s',flush=True)
        self.event('NEURAL_TRAINING_START',training_cases=self.cfg['splits']['training'],initializations=1)
        validate('initial',0,None)
        for step in range(1,cfg['adam_steps']+1):
            if time.perf_counter()-started>=wall:
                self.m['training_window_reached']=True;break
            ids=torch.randint(len(y),(cfg['batch_size'],),generator=rng)
            lr=cfg['final_learning_rate']+(cfg['learning_rate']-cfg['final_learning_rate'])*0.5*(1+math.cos(math.pi*(step-1)/cfg['adam_steps']))
            for group in optimizer.param_groups:group['lr']=lr
            optimizer.zero_grad(set_to_none=True)
            loss=torch.mean((response(network(z[ids]),g[ids])-y[ids])**2)
            if not torch.isfinite(loss):raise RuntimeError('Nonfinite neural training loss')
            loss.backward();optimizer.step();self.m['adam_updates']=step
            if step%cfg['validation_interval']==0 or step==cfg['adam_steps']:
                validate('adam',step,float(loss.detach()))
        # The fixed second phase starts from the best validation checkpoint.
        network.load_state_dict(best_state)
        count=cfg['lbfgs_rows']//len(training)
        ids=np.concatenate([np.linspace(i*65536,(i+1)*65536-1,count,dtype=int) for i in range(len(training))])
        zz,gg,yy=z[ids],g[ids],y[ids]
        lbfgs=torch.optim.LBFGS(network.parameters(),lr=1.,max_iter=cfg['lbfgs_max_iter'],max_eval=cfg['lbfgs_max_eval'],
                                history_size=cfg['lbfgs_history_size'],line_search_fn='strong_wolfe',tolerance_grad=1e-10,tolerance_change=1e-12)
        def closure():
            if time.perf_counter()-started>=wall:raise TrainingWindow()
            lbfgs.zero_grad(set_to_none=True)
            loss=torch.mean((response(network(zz),gg)-yy)**2)
            if not torch.isfinite(loss):raise RuntimeError('Nonfinite L-BFGS loss')
            loss.backward();self.m['lbfgs_closures']+=1
            return loss
        try:
            lbfgs.step(closure);validate('lbfgs',self.m['adam_updates'],None)
        except TrainingWindow:
            self.m['training_window_reached']=True
        network.load_state_dict(best_state);network.eval();self.network=network
        self.m.update(training_seconds=time.perf_counter()-started,best_validation_score=best,best_stage=best_stage,best_update=best_update,
                      trained_neural_network=True,parameter_count=sum(p.numel() for p in network.parameters()))
        save_weights(self.output/'neural_weights.npz',network)
        freeze=dict(task_id=TASK,weights_sha256=sha(self.output/'neural_weights.npz'),scales=scales,
            architecture=dict(widths=[3,32,32,4],activation='tanh',dtype='float64',inputs=self.cfg['inputs'],geometry=self.cfg['geometry']),
            best_stage=best_stage,best_update=best_update,validation_score=best,selection='lowest equal-H validation R only',
            history=self.m['history'],plan_sha256=sha(WORK/'evaluation_plan.json'),
            source_comparison_performed=False,fresh_test_outcomes_seen=False)
        exclusive(WORK/'MODEL_FREEZE.json',freeze);write(self.output/'MODEL_FREEZE.json',freeze)
        self.m['model_freeze_sha256']=sha(WORK/'MODEL_FREEZE.json')
        self.event('NEURAL_MODEL_FROZEN',sha256=self.m['model_freeze_sha256'],weights_sha256=freeze['weights_sha256'])
        loaded=load_weights(self.output/'neural_weights.npz')
        probe=raw[::4096]
        self.check('checkpoint_reload_exact',float(np.max(np.abs(original_coefficients(network,probe,scales)-original_coefficients(loaded,probe,scales)))),0)
        self.flush()

    def post_freeze(self):
        assert sha(WORK/'MODEL_FREEZE.json')==self.m['model_freeze_sha256']
        import qgeom.benchmarks.q1_two_band.q1_neural_post as post
        self.event('SYMBOLIC_DISTILLATION_AFTER_NEURAL_FREEZE')
        self.symbolic=post.distill(self.network,self.scales,[self.arrays[c] for c in self.cfg['splits']['training']],
                                   [self.arrays[c] for c in self.cfg['splits']['validation']],self.cfg['symbolic'])
        exclusive(WORK/'SYMBOLIC_FREEZE.json',self.symbolic);write(self.output/'SYMBOLIC_FREEZE.json',self.symbolic)
        self.m['symbolic_freeze_sha256']=sha(WORK/'SYMBOLIC_FREEZE.json')
        self.event('SYMBOLIC_CHOICES_FROZEN',sha256=self.m['symbolic_freeze_sha256'])
        self.event('SOURCE_DIAGNOSTICS_BEGIN_AFTER_FREEZES')
        for cid in self.cfg['splits']['training']+self.cfg['splits']['validation']:self.evaluate_case(cid,post)
        for p in self.cfg['models']:
            if p['case_id'] in self.cfg['splits']['fresh_test']:
                self.dataset(p);self.evaluate_case(p['case_id'],post)
        for field in ('model','symbolic'):
            assert sha(WORK/(field.upper()+'_FREEZE.json'))==self.m[field+'_freeze_sha256']
        self.m['validation_goal_met']=all(self.m['cases'][c]['neural']['relative_l2']<0.01 for c in self.cfg['splits']['validation'])
        self.m['fresh_test_goal_met']=all(self.m['cases'][c]['neural']['relative_l2']<0.01 for c in self.cfg['splits']['fresh_test'])
        self.m['distilled_test_goal_met']=all(self.m['cases'][c]['distilled']['relative_l2']<0.01 for c in self.cfg['splits']['fresh_test'])
        samples=np.concatenate(self.samples)
        with (self.output/'coefficient_samples.csv').open('w',encoding='utf-8',newline='') as f:
            writer=csv.writer(f);writer.writerow(['case_id','Delta','Sx','Sy']+[f'source_C{j}' for j in range(4)]+[f'neural_C{j}' for j in range(4)]+[f'distilled_C{j}' for j in range(4)])
            for cid,sample in self.sample_by_case:
                writer.writerows([[cid]+row.tolist() for row in sample])
        post.plots(self.output,self.m['history'],self.m['cases'],samples)

    def evaluate_case(self,cid,post):
        self.case=cid;self.event('FROZEN_PREDICTION_INSPECTION')
        a=self.arrays[cid];coef=original_coefficients(self.network,a['raw'],self.scales)
        dist=post.distilled_coefficients(a['raw'],self.symbolic);source=post.source_coefficients(a['raw'])
        predictions=dict(neural=np.sum(coef*a['geometry'],axis=1),distilled=np.sum(dist*a['geometry'],axis=1),source_FD=np.sum(source*a['geometry'],axis=1))
        record={name:spectral_error(pred,a['label']) for name,pred in predictions.items()}
        record['coefficient_diagnostics']=post.coefficient_diagnostic(a['raw'],a['geometry'],a['label'],coef)
        self.m['cases'][cid]=record
        indices=np.linspace(0,len(coef)-1,1024,dtype=int)
        sample=np.column_stack((a['raw'][indices],source[indices],coef[indices],dist[indices]))
        self.samples.append(sample);self.sample_by_case.append((cid,sample))
        np.savez_compressed(self.output/f'predictions_{cid}.npz',**predictions)
        self.case=None;self.flush()

    def run(self):
        self.samples=[];self.sample_by_case=[]
        try:
            self.initialize()
            for p in self.cfg['models']:
                if p['case_id'] not in self.cfg['splits']['fresh_test']:self.dataset(p)
            self.train();self.post_freeze()
            for p,h in self.plan['protected_sha256'].items():assert sha(ROOT/p)==h,p
            for p,h in self.plan['input_sha256'].items():assert sha(ROOT/p)==h,p
            self.check('exact_dataset_count',abs(len(self.m['datasets'])-8),0)
            self.m['complete']=True
            self.event('PILOT_COMPLETE',fresh_test_outcomes_now_exposed=self.m['fresh_test_exposed'],fresh_for_later_retuning=False)
        except Exception as exc:
            self.m.update(stop_reason='NUMERICAL_QUALITY_STOP' if self.m['required_failures'] else 'IMPLEMENTATION_ERROR',
                          exception=repr(exc),traceback=traceback.format_exc())
            if (WORK/'events.jsonl').exists():self.event('PILOT_STOPPED',reason=self.m['stop_reason'],error=repr(exc),exposure_permanent=True)
        finally:self.flush()
        return self.m


def evaluate(output):return Evaluation(output).run()
