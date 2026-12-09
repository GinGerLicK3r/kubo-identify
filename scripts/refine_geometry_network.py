"""Continue validation-improving quasi-Newton fits; reserve entirely new tests."""
import copy
import hashlib
import json
import os
from pathlib import Path
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
import numpy as np
import torch
from geometry_nn_tuning_models import NAMES,create,native_coefficients,describe,load_frozen
from geometry_nn_tuning_data import make_tests,_profiles,_textures,periodic_grid
from tune_geometry_network import response_error,score,write,plot_results,SEEDS

PREVIOUS=ROOT/'workflow/work/Q1_GEOMETRY_NN_TUNE/tune-01'


def fresh_design(out):
    old=json.loads((PREVIOUS/'data/freeze_all_test_configuration.json').read_text())
    cfg=json.loads((ROOT/'configs/Q1_2B_SELECTION001.json').read_text())
    grid=periodic_grid(256)
    indices=np.random.default_rng(1202004).permutation(256**2)[1280:1792]
    assert not set(indices).intersection(sum(old['momentum_indices'].values(),[]))
    old['momentum_indices']['test']=indices.tolist()
    old['texture_seeds']['test']=1202203
    old['textures']['test']=_textures(1202203,8,'TN_FINAL_')
    x,y=(a.ravel()[indices] for a in grid)
    for name,bounds,seed in [('in_domain',(.65,1.35),1202213),('lower_gap',(.4,.55),1202214),('higher_gap',(1.6,1.9),1202215)]:
        old['profiles'][name]=_profiles(x,y,bounds,seed,cfg['r_coefficients'])
    old['source_module_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    old['test_policy']='Fresh final textures, momenta and profiles after first tuning test exposure; frozen before continuation and generated only after all new checkpoints freeze.'
    path=out/'fresh_test_configuration.json';write(path,old)
    data={'configuration':old,'configuration_path':str(path),'configuration_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'base_config':cfg}
    for role in ('train','validation'):
        with np.load(PREVIOUS/f'data/{role}_arrays.npz') as f:data[role]={k:f[k].copy() for k in f.files}
    return data


def restore(record,path):
    model=create(record['name'],record['seed'],record['input_mean'],record['input_std'],record['output_scale'])
    model.load_state_dict(torch.load(path,map_location='cpu',weights_only=True))
    return model


def polish(model,data,record,out):
    started=time.perf_counter();deadline=started+8.
    train=data['train'];val=data['validation']
    mean=model.input_mean.numpy();std=model.input_std.numpy();scale=model.output_scale
    z=torch.tensor((train['z']-mean)/std,dtype=torch.float64)
    rms=np.sqrt(np.mean(train['y']**2,axis=1))
    g=torch.tensor(train['g']/rms[:,None,None],dtype=torch.float64)
    y=torch.tensor(train['y']/rms[:,None],dtype=torch.float64)
    targets=torch.tensor(train['c_hat']/scale.numpy(),dtype=torch.float64)
    initial=response_error(native_coefficients(model,val['z']),val)
    best_score=initial;best=copy.deepcopy(model.state_dict())
    optimizer=torch.optim.LBFGS(model.parameters(),lr=.8,max_iter=20,max_eval=28,
        history_size=50,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-14)
    evaluations=0;history=[];stale=0
    def closure():
        nonlocal evaluations
        if time.perf_counter()>deadline:raise TimeoutError('Predeclared per-model cap')
        optimizer.zero_grad(set_to_none=True);c=model(z)
        if record['name'].endswith('tomography'):loss=torch.mean((c-targets)**2)
        else:loss=torch.mean((torch.einsum('hnj,nj->hn',g,c*scale)-y)**2)
        assert torch.isfinite(loss)
        loss.backward();evaluations+=1
        return loss
    for block in range(50):
        try:optimizer.step(closure)
        except TimeoutError:break
        value=response_error(native_coefficients(model,val['z']),val)
        history.append(dict(evaluations=evaluations,validation_response_pct=100*value))
        if value<best_score:
            improvement=(best_score-value)/max(best_score,1e-12)
            best_score=value;best=copy.deepcopy(model.state_dict())
            stale=0 if improvement>1e-4 else stale+1
        else:stale+=1
        if stale>=8:break
    model.load_state_dict(best);model.eval();out.mkdir(parents=True)
    path=out/'checkpoint.pt';torch.save(model.state_dict(),path)
    result=dict(**describe(model),initial_validation_response_pct=100*initial,
        validation_response_pct=100*best_score,lbfgs_evaluations=evaluations,
        training_seconds=time.perf_counter()-started,checkpoint_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        selection='validation Kubo response only; 8 stale20-iteration blocks or1000 iterations or8sec cap',
        source_checkpoint=record['checkpoint_sha256'])
    write(out/'training.json',result);write(out/'history.json',history)
    return result


def main():
    assert os.environ.get('QGEOM_ACCOUNTED_RUN')
    torch.set_num_threads(2);out=Path(os.environ['QGEOM_OUTPUT_DIR']);start=time.perf_counter()
    data=fresh_design(out)
    old=json.loads((PREVIOUS/'model_freeze.json').read_text())
    models={};records={}
    for name in NAMES:
        for seed in SEEDS:
            key=f'{name}_{seed}';record=old['models'][key]
            model=restore(record,PREVIOUS/f'models/{key}/checkpoint.pt')
            records[key]=polish(model,data,record,out/'models'/key);models[name,seed]=model
            print(key,'validation',records[key]['validation_response_pct'],'evaluations',records[key]['lbfgs_evaluations'],flush=True)
    selected=min(NAMES,key=lambda n:np.mean([records[f'{n}_{s}']['validation_response_pct'] for s in SEEDS]))
    seed=min(SEEDS,key=lambda s:records[f'{selected}_{s}']['validation_response_pct'])
    write(out/'model_freeze.json',dict(selected_architecture=selected,selected_seed=seed,models=records,
        data_configuration_sha256=data['configuration_sha256'],analytic_teacher_used=False,
        selection='mean validation response across paired seeds; then lowest-validation seed'))
    tests=make_tests(data,out/'tests',out/'model_freeze.json')
    rows=[];predictions={};before={}
    for (name,ss),model in models.items():
        key=f'{name}_{ss}';previous=restore(old['models'][key],PREVIOUS/f'models/{key}/checkpoint.pt')
        before[key]={}
        for split,b in tests.items():
            c=native_coefficients(model,b['z']);predictions[f'{key}_{split}']=c
            rows.append(dict(model=name,seed=ss,split=split,**score(c,b)))
            before[key][split]=score(native_coefficients(previous,b['z']),b)
    references={}
    for name in ('original_mlp','multkan_2207','spline'):
        ref=load_frozen(name);references[name]={split:dict(**score(ref.predict(b['z']),b),domain=ref.domain_diagnostic(b['z'])) for split,b in tests.items()}
    summary={n:{split:{key:dict(mean=float(np.mean([r[key] for r in rows if r['model']==n and r['split']==split])),
         min=float(min(r[key] for r in rows if r['model']==n and r['split']==split)),
         max=float(max(r[key] for r in rows if r['model']==n and r['split']==split)))
         for key in ('response_pct','tilt_coefficient_pct','coefficient_pct','c1_pct','c2_pct','c3_pct','c4_rms')}
         for split in tests} for n in NAMES}
    result=dict(selected_architecture=selected,selected_seed=seed,summary=summary,
        all_seed_scores=rows,pre_refinement_on_same_fresh_tests=before,historical_references=references,
        models=records,test_checks={name:b['checks'] for name,b in tests.items()},
        seconds=time.perf_counter()-start,scope='Same train/validation data and all7 architectures; longer quasi-Newton refinement prompted by still-decreasing validation histories; entirely fresh final tests.',
        source_first_run=str(PREVIOUS),no_test_based_selection=True)
    write(out/'results.json',result);np.savez_compressed(out/'coefficient_predictions.npz',**predictions)
    plot_results(rows,out,selected)
    print(json.dumps(dict(selected=selected,seed=seed,summary=summary),indent=2),flush=True)


if __name__=='__main__':main()
