"""Bounded, paired Q1 geometry-aware neural tuning with prospective tests."""
import copy
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
import numpy as np
import torch
from geometry_nn_tuning_data import prepare,make_tests
from geometry_nn_tuning_models import NAMES,create,native_coefficients,describe,load_frozen

SEEDS=(1202101,1202102)
ADAM_STEPS=1000
MODEL_SECONDS=10.


def write(path,x):
    Path(path).write_text(json.dumps(x,indent=2,allow_nan=False),encoding='utf-8')


def response_error(c,b):
    prediction=np.einsum('hnj,nj->hn',b['g'],c)
    per=np.linalg.norm(prediction-b['y'],axis=1)/np.linalg.norm(b['y'],axis=1)
    return float(np.sqrt(np.mean(per**2)))


def score(c,b):
    # This function is called only after the complete model-selection freeze.
    z=b['z'];d,sx,sy=z.T
    truth=np.column_stack((sx/d,-sy/d,-np.ones(len(d)),np.zeros(len(d))))
    delta=c-truth
    pred=np.einsum('hnj,nj->hn',b['g'],c)
    per=100*np.linalg.norm(pred-b['y'],axis=1)/np.linalg.norm(b['y'],axis=1)
    result=dict(response_pct=float(np.sqrt(np.mean(per**2))),worst_texture_pct=float(max(per)),
        coefficient_pct=float(100*np.linalg.norm(delta)/np.linalg.norm(truth)),
        tilt_coefficient_pct=float(100*np.linalg.norm(delta[:,:2])/np.linalg.norm(truth[:,:2])),
        c1_pct=float(100*np.linalg.norm(delta[:,0])/np.linalg.norm(truth[:,0])),
        c2_pct=float(100*np.linalg.norm(delta[:,1])/np.linalg.norm(truth[:,1])),
        c3_pct=float(100*np.linalg.norm(delta[:,2])/np.linalg.norm(truth[:,2])),
        c4_rms=float(np.sqrt(np.mean(delta[:,3]**2))),per_texture_pct=per.tolist())
    if 'g_analytic' in b:
        exact=np.einsum('hnj,nj->hn',b['g_analytic'],truth)
        numeric=np.einsum('hnj,nj->hn',b['g'],truth)
        result['reference_with_analytic_geometry_pct']=float(100*np.linalg.norm(exact-b['y'])/np.linalg.norm(b['y']))
        result['reference_with_numerical_geometry_pct']=float(100*np.linalg.norm(numeric-b['y'])/np.linalg.norm(b['y']))
    return result


def train_one(name,seed,data,mean,std,cscale,folder,frozen_original):
    started=time.perf_counter();deadline=started+MODEL_SECONDS
    folder.mkdir(parents=True)
    model=create(name,seed,mean,std,cscale)
    info=describe(model)
    if name.startswith('warm'):
        previous=frozen_original.predict(data['train']['z'])
        current=native_coefficients(model,data['train']['z'])
        discrepancy=float(np.max(np.abs(previous-current)))
        assert discrepancy<1e-11
        info['warm_reparameterization_max_error']=discrepancy
    train=data['train'];val=data['validation']
    z=torch.tensor((train['z']-mean)/std,dtype=torch.float64)
    scale=torch.tensor(cscale,dtype=torch.float64)
    rms=np.sqrt(np.mean(train['y']**2,axis=1))
    g=torch.tensor(train['g']/rms[:,None,None],dtype=torch.float64)
    y=torch.tensor(train['y']/rms[:,None],dtype=torch.float64)
    target=torch.tensor(train['c_hat']/cscale,dtype=torch.float64)
    def loss_on(ids=None):
        if ids is None:zz,gg,yy,tt=z,g,y,target
        else:zz,gg,yy,tt=z[ids],g[:,ids,:],y[:,ids],target[ids]
        c=model(zz)
        if name.endswith('tomography'):
            return torch.mean((c-tt)**2)
        prediction=torch.einsum('hnj,nj->hn',gg,c*scale)
        return torch.mean((prediction-yy)**2)
    best_score=response_error(native_coefficients(model,val['z']),val)
    best=copy.deepcopy(model.state_dict());history=[]
    def consider(stage,step):
        nonlocal best,best_score
        value=response_error(native_coefficients(model,val['z']),val)
        history.append(dict(stage=stage,step=step,validation_response_pct=100*value,
                            elapsed_seconds=time.perf_counter()-started))
        if math.isfinite(value) and value<best_score:
            best_score=value;best=copy.deepcopy(model.state_dict())
    consider('initial',0)
    optimizer=torch.optim.Adam(model.parameters(),lr=.003)
    rng=torch.Generator().manual_seed(seed+54)
    adam_done=0
    for step in range(ADAM_STEPS):
        if time.perf_counter()>=deadline:break
        ids=torch.randint(len(z),(64,),generator=rng)
        lr=.0003+.0027*.5*(1+math.cos(math.pi*step/ADAM_STEPS))
        optimizer.param_groups[0]['lr']=lr
        optimizer.zero_grad(set_to_none=True)
        loss=loss_on(ids)
        assert torch.isfinite(loss),'Nonfinite training loss'
        loss.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),5.);optimizer.step()
        adam_done=step+1
        if (step+1)%100==0:consider('Adam',step+1)
    consider('Adam',adam_done)
    # Full-batch quasi-Newton refinement uses the same predeclared training loss.
    # Validation determines which saved checkpoint survives, never source C.
    lbfgs_evals=0;lbfgs_blocks=0;budget_stopped=False
    opt=torch.optim.LBFGS(model.parameters(),lr=.8,max_iter=20,max_eval=28,
                         history_size=30,line_search_fn='strong_wolfe',
                         tolerance_grad=1e-10,tolerance_change=1e-12)
    def closure():
        nonlocal lbfgs_evals
        if time.perf_counter()>=deadline:raise TimeoutError('Declared per-model training cap')
        opt.zero_grad(set_to_none=True);value=loss_on()
        assert torch.isfinite(value),'Nonfinite L-BFGS loss'
        value.backward();lbfgs_evals+=1
        return value
    for block in range(4):
        if time.perf_counter()>=deadline:budget_stopped=True;break
        try:opt.step(closure)
        except TimeoutError:budget_stopped=True;break
        lbfgs_blocks+=1;consider('L-BFGS',lbfgs_evals)
    model.load_state_dict(best);model.eval()
    info.update(loss='data-derived coefficient tomography' if name.endswith('tomography') else 'equal-texture relative response MSE',
        validation_response_pct=100*best_score,training_seconds=time.perf_counter()-started,
        adam_steps=adam_done,lbfgs_evaluations=lbfgs_evals,lbfgs_blocks=lbfgs_blocks,
        per_model_cap_seconds=MODEL_SECONDS,budget_stopped=budget_stopped,
        checkpoint_selection='minimum validation Kubo response error; no source coefficients')
    path=folder/'checkpoint.pt';torch.save(model.state_dict(),path)
    info['checkpoint_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
    write(folder/'training.json',info);write(folder/'history.json',history)
    return model,info


def plot_results(rows,out,selected):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    names=list(NAMES)
    labels=['2×32 tanh','4×19 tanh','2×32 SiLU','2×64 tanh','Residual','Tomography','Fine-tuned']
    fig,axes=plt.subplots(1,2,figsize=(11.5,4.2),layout='constrained')
    for ax,metric,title in zip(axes,['response_pct','tilt_coefficient_pct'],['Response error','Tilt-coefficient error']):
        for split,marker in [('id','o'),('lower_scale','v'),('higher_scale','^')]:
            means=[];lo=[];hi=[]
            for name in names:
                vals=[r[metric] for r in rows if r['model']==name and r['split']==split]
                means.append(np.mean(vals));lo.append(np.mean(vals)-min(vals));hi.append(max(vals)-np.mean(vals))
            ax.errorbar(range(len(names)),means,yerr=np.array([lo,hi]),marker=marker,capsize=3,label=split.replace('_',' '))
        ax.set_yscale('log');ax.set_xticks(range(len(names)),labels,rotation=38,ha='right')
        ax.set_ylabel('Relative error (%)');ax.set_title(title);ax.grid(alpha=.25,which='both')
    axes[0].legend(fontsize=8)
    fig.suptitle('Geometry-aware networks: paired seeds, identical data\nError bars show the two-seed range; selection uses validation only',fontsize=11)
    fig.savefig(out/'comparison.png',dpi=170);plt.close(fig)


def main():
    assert os.environ.get('QGEOM_ACCOUNTED_RUN')
    out=Path(os.environ['QGEOM_OUTPUT_DIR']);start=time.perf_counter();torch.set_num_threads(2)
    data=prepare(out/'data')
    train=data['train'];mean=train['z'].mean(axis=0);std=train['z'].std(axis=0)
    rms=np.sqrt(np.mean(train['c_hat']**2,axis=0));cscale=np.maximum(rms,.05*max(rms))
    original=load_frozen('original_mlp')
    fitted={};metadata={}
    for name in NAMES:
        for seed in SEEDS:
            model,info=train_one(name,seed,data,mean,std,cscale,out/'models'/f'{name}_{seed}',original)
            fitted[name,seed]=model;metadata[f'{name}_{seed}']=info
            print(name,seed,'val_pct',info['validation_response_pct'],'seconds',info['training_seconds'],flush=True)
    selected_arch=min(NAMES,key=lambda name:np.mean([metadata[f'{name}_{seed}']['validation_response_pct'] for seed in SEEDS]))
    selected_seed=min(SEEDS,key=lambda seed:metadata[f'{selected_arch}_{seed}']['validation_response_pct'])
    freeze=dict(models=metadata,selected_architecture=selected_arch,selected_seed=selected_seed,
        selection='lowest mean validation relative response RMS across paired seeds, then lowest-validation seed',
        data_configuration_sha256=data['configuration_sha256'],analytic_source_coefficients_used=False,
        train_geometry='numeric N256 projector finite differences',test_labels_evaluated=False)
    write(out/'model_freeze.json',freeze)
    tests=make_tests(data,out/'tests',model_freeze_path=out/'model_freeze.json')
    rows=[];predictions={}
    for (name,seed),model in fitted.items():
        for split,b in tests.items():
            c=native_coefficients(model,b['z']);predictions[f'{name}_{seed}_{split}']=c
            rows.append(dict(model=name,seed=seed,split=split,**score(c,b)))
    references={}
    for name in ('original_mlp','multkan_2207','spline'):
        ref=load_frozen(name)
        references[name]=dict(provenance=ref.provenance,scores={})
        for split,b in tests.items():
            references[name]['scores'][split]=dict(**score(ref.predict(b['z']),b),domain=ref.domain_diagnostic(b['z']))
    np.savez_compressed(out/'coefficient_predictions.npz',**predictions)
    summary={}
    for name in NAMES:
        summary[name]={}
        for split in tests:
            rr=[r for r in rows if r['model']==name and r['split']==split]
            summary[name][split]={key:dict(mean=float(np.mean([r[key] for r in rr])),
                min=float(min(r[key] for r in rr)),max=float(max(r[key] for r in rr)))
                for key in ('response_pct','tilt_coefficient_pct','coefficient_pct','c1_pct','c2_pct','c3_pct','c4_rms')}
    result=dict(selected_architecture=selected_arch,selected_seed=selected_seed,
        summary=summary,all_seed_scores=rows,frozen_historical_references=references,
        dataset_metadata=data['metadata'],test_checks={k:v['checks'] for k,v in tests.items()},
        model_freeze_sha256=hashlib.sha256((out/'model_freeze.json').read_bytes()).hexdigest(),
        models=metadata,seconds=time.perf_counter()-start,
        limitations=['Two optimization seeds; no population significance claim.',
            'Each row uses independent spectral parameters at one momentum; this is pointwise response, not a BZ integrated observable.',
            'Smooth topologically trivial texture family and fixed reduced Q1 convention only.',
            'The geometry and inverse gap law remain distinct: no 1/Delta input or source coefficient targets are used for training.',
            'Tomography supervision is derived from the same independent Kubo labels and numerical geometry; it changes the training loss.',
            'Historical frozen references used different training distributions. Compare new architecture arms for controlled depth/activation claims.',
            'Analytic-weight numerical-geometry discrepancy is a discretization diagnostic, not a strict achievable-error lower bound.',
            'No symbolic formula is read out directly from generic neural weights.'])
    write(out/'results.json',result)
    fields=['model','seed','split','response_pct','tilt_coefficient_pct','coefficient_pct','c1_pct','c2_pct','c3_pct','c4_rms']
    with (out/'scores.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader();writer.writerows({k:r[k] for k in fields} for r in rows)
    plot_results(rows,out,selected_arch)
    print(json.dumps(dict(selected=selected_arch,seed=selected_seed,summary=summary),indent=2),flush=True)


if __name__=='__main__':main()
