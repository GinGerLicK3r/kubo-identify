"""Frozen-network symbolic distillation; no analytical targets enter selection."""
import os, sys, json, hashlib, itertools
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
import numpy as np
import torch
from geometry_nn_tuning_models import create,native_coefficients
from geometry_nn_tuning_data import make_tests,_profiles,_textures,periodic_grid
from tune_geometry_network import score

def write(p,x): p.write_text(json.dumps(x,indent=2,allow_nan=False),encoding='utf-8')
def load(p):
    with np.load(p) as f:return {k:f[k].copy() for k in f.files}
def features(z,exps): return np.column_stack([np.prod(z**e,axis=1) for e in exps])
def predict(z,models):
    ans=[]
    for m in models:
        ans.append(features(z,np.array(m['powers']))@np.array(m['weights']))
    return np.array(ans).T

def main():
    assert os.environ.get('QGEOM_ACCOUNTED_RUN')
    torch.set_num_threads(2)
    out=Path(os.environ['QGEOM_OUTPUT_DIR'])
    old=ROOT/'workflow/work/Q1_GEOMETRY_NN_REFINE/refine-01'
    first=ROOT/'workflow/work/Q1_GEOMETRY_NN_TUNE/tune-01'
    freeze=json.loads((old/'model_freeze.json').read_text())
    key=f"{freeze['selected_architecture']}_{freeze['selected_seed']}"
    rec=freeze['models'][key]; checkpoint=old/f'models/{key}/checkpoint.pt'
    digest=hashlib.sha256(checkpoint.read_bytes()).hexdigest()
    model=create(rec['name'],rec['seed'],rec['input_mean'],rec['input_std'],rec['output_scale'])
    model.load_state_dict(torch.load(checkpoint,map_location='cpu',weights_only=True));model.eval()
    for p in model.parameters():p.requires_grad_(False)
    data={r:load(first/f'data/{r}_arrays.npz') for r in ('train','validation')}
    z=data['train']['z']; zv=data['validation']['z']
    ct=native_coefficients(model,z);cv=native_coefficients(model,zv)
    # Prospective fresh tests, disjoint momentum positions and new texture/spectral seeds.
    cfg=json.loads((old/'fresh_test_configuration.json').read_text())
    ids=np.random.default_rng(1202004).permutation(256**2)[1792:2304]
    assert not set(ids).intersection(sum(cfg['momentum_indices'].values(),[]))
    cfg['momentum_indices']['test']=ids.tolist()
    cfg['textures']['test']=_textures(1203303,8,'DISTILL_FINAL_')
    cfg['texture_seeds']['test']=1203303
    grid=periodic_grid(256); x,y=(v.ravel()[ids] for v in grid)
    base=json.loads((ROOT/'configs/Q1_2B_SELECTION001.json').read_text())
    for name,bounds,seed in [('in_domain',(.65,1.35),1203313),('lower_gap',(.4,.55),1203314),('higher_gap',(1.6,1.9),1203315)]:
        cfg['profiles'][name]=_profiles(x,y,bounds,seed,base['r_coefficients'])
    cfg['test_policy']='Fresh test labels generated only after symbolic model freeze. Known benchmark is exposed; not answer-blind research.'
    path=out/'fresh_test_configuration.json';write(path,cfg)
    data.update(configuration=cfg,configuration_path=str(path),configuration_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),base_config=base)
    # Fixed grammar: degree <=2 polynomial numerator / one input to power 0,1,2.
    # Reject denominators crossing zero anywhere in train/validation.
    models=[];all_candidates=[]
    for j in range(4):
        scale=max(float(np.sqrt(np.mean(ct[:,j]**2))),.1)
        candidates=[dict(powers=[[0,0,0]],weights=[0.],complexity=0,validation_fidelity=float(np.sqrt(np.mean(cv[:,j]**2))/scale))]
        for degree in (0,1,2):
            numerator=[e for e in itertools.product(range(3),repeat=3) if sum(e)<=degree]
            denoms=[(0,0,0)]+[tuple(p if k==a else 0 for k in range(3)) for a in range(3) for p in (1,2)]
            for den in denoms:
                if any(den[a] and (min(z[:,a].min(),zv[:,a].min())<=0<=max(z[:,a].max(),zv[:,a].max())) for a in range(3)):continue
                exps=np.array(numerator)-np.array(den)
                f=features(z,exps);fv=features(zv,exps);rms=np.sqrt(np.mean(f*f,axis=0))
                initial=np.linalg.lstsq(f/rms,ct[:,j],rcond=1e-12)[0]
                for cutoff in (0.,1e-4,1e-3,1e-2,.05):
                    keep=np.abs(initial)>=cutoff*max(np.max(np.abs(initial)),1e-30)
                    w=np.zeros(len(exps));w[keep]=np.linalg.lstsq(f[:,keep],ct[:,j],rcond=1e-12)[0]
                    powers=exps[keep];weights=w[keep]
                    fidelity=float(np.sqrt(np.mean((fv@w-cv[:,j])**2))/scale)
                    complexity=int(sum(1+sum(abs(e)) for e in powers))
                    candidates.append(dict(powers=powers.tolist(),weights=weights.tolist(),complexity=complexity,validation_fidelity=fidelity))
        passing=[c for c in candidates if c['validation_fidelity']<=.005]
        chosen=min(passing,key=lambda c:(c['complexity'],c['validation_fidelity'])) if passing else min(candidates,key=lambda c:c['validation_fidelity'])
        models.append(chosen);all_candidates.append(candidates)
    write(out/'candidates.json',all_candidates)
    # Rational rounding is an explicitly additional simplicity hypothesis.
    rounded=json.loads(json.dumps(models))
    for m in rounded:
        m['weights']=[float(round(w)) if abs(w-round(w))<=.005 else w for w in m['weights']]
    write(out/'model_freeze.json',dict(models=models,rounded_hypothesis=rounded,checkpoint_sha256=digest,
          criterion='Per channel simplest expression with <=0.5% validation network fidelity; scale=max(training channel RMS,0.1). Otherwise lowest fidelity error.',
          labels_used_for_fit='Frozen network outputs only. No Kubo or analytical coefficients.',
          rounding='Within 0.005 of an integer; hypothesis, not an exactness certificate.'))
    tests=make_tests(data,out/'tests',out/'model_freeze.json')
    results={}
    for name,b in tests.items():
        neural=native_coefficients(model,b['z']);symbolic=predict(b['z'],models);roundpred=predict(b['z'],rounded)
        results[name]={label:score(c,b) for label,c in [('network',neural),('symbolic',symbolic),('rounded_hypothesis',roundpred)]}
        results[name]['network_vs_symbolic_tilt_pct']=float(100*np.linalg.norm(neural[:,:2]-symbolic[:,:2])/np.linalg.norm(neural[:,:2]))
        np.savez_compressed(out/f'{name}_predictions.npz',network=neural,symbolic=symbolic,rounded=roundpred)
    assert hashlib.sha256(checkpoint.read_bytes()).hexdigest()==digest
    assert np.isfinite(predict(z,models)).all()
    write(out/'results.json',dict(models=models,rounded=rounded,tests=results,checkpoint_unchanged=True))
    print(json.dumps(dict(models=models,tests=results),indent=2))

if __name__=='__main__':main()
