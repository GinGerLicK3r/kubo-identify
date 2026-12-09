"""Paired gap-scale experiment; freeze design and all models before the common test."""
import itertools
import json
import numpy as np
from run_staged_energy import cfg, out, data, fit, STAGES, CHANNELS, TOL_PP, rel

arms={"fixed":[1.0],"three":[.78,1,1.32],"five":[.62,.78,1,1.32,1.55]}
ids=np.random.default_rng(431910).permutation(128**2)
train_ids=ids[:600]

def training(scales):
    # Same 600 momenta, same 12 textures, one scale assignment per momentum in each arm.
    cols,pairs,g,ys,truth=data(scales,12,431911,train_ids)
    rows=np.arange(600)+(np.arange(600)%len(scales))*600
    return ({n:(x[rows],s) for n,(x,s) in cols.items()},pairs,g[rows],
            [ys[0].reshape(-1,12)[rows].ravel()],[truth[0][rows]])

def matrix(d,groups):
    return np.column_stack([sum(d[0][name][0][:,None]*d[2][:,:,CHANNELS.index(geom)]
                                for name,geom in group).ravel() for group in groups])

def refit(train,val,groups):
    x=matrix(train,groups)
    w=np.linalg.lstsq(x,train[3][0],rcond=1e-10)[0]
    return dict(groups=groups,weights=w.tolist(),validation=rel(matrix(val,groups)@w,val[3][0]))

def prune(train,val,terms):
    groups=[[(name,geom)] for name,geom,_ in terms]
    model=refit(train,val,groups)
    limit=model["validation"]+TOL_PP
    while len(groups)>1:
        trials=[groups[:i]+groups[i+1:] for i in range(len(groups))]
        # Test a shared scalar for any pair on the same geometric object.
        for i,j in itertools.combinations(range(len(groups)),2):
            if groups[i][0][1]==groups[j][0][1]:
                trials.append([g for k,g in enumerate(groups) if k not in (i,j)]+[groups[i]+groups[j]])
        options=[refit(train,val,trial) for trial in trials]
        candidate=min(options,key=lambda m:m["validation"])
        if candidate["validation"]>limit:
            break
        model=candidate
        groups=model["groups"]
    return model

val=data([.9,1.19],8,431912,ids[600:760])
models={}
for key,scales in arms.items():
    train=training(scales)
    stages=[fit(train,val,i)["models"][0] for i in range(len(STAGES))]
    best=min(m["error"] for m in stages)
    i=next(i for i,m in enumerate(stages) if m["error"]<=best+TOL_PP)
    models[key]=dict(scales=scales,stage=i,errors=[m["error"] for m in stages],
                     original=stages[i],pruned=prune(train,val,stages[i]["terms"]))
# Pick the training design by validation, before exposing test data.
pick=min(models,key=lambda k:models[k]["pruned"]["validation"])
(out/"frozen.json").write_text(json.dumps(dict(models=models,pick=pick),indent=2))
conf=dict(cfg,spectrum=dict(cfg["spectrum"],tilt=[.155,-.175,.072]),r_coefficients=[1.81,-.14,.16,.09])
test=data([.51,1.76],6,431913,ids[760:1272],conf)
def score(groups,weights):
    c=np.zeros_like(test[4][0])
    for group,w in zip(groups,weights):
        for name,geom in group:
            c[:,CHANNELS.index(geom)]+=w*test[0][name][0]
    y=np.einsum("mga,ma->mg",test[2],c)
    return {"response_pct":rel(y.ravel(),test[3][0]),"weight_pct":rel(c,test[4][0])}
scores={}
for key,m in models.items():
    p=m["pruned"]
    t=m["original"]["terms"]
    scores[key]={"before":score([[(n,g)] for n,g,_ in t],[w for _,_,w in t]),
                 "after":score(p["groups"],p["weights"])}
    print(key,m["stage"],m["errors"],p,scores[key])
print("validation pick",pick)
(out/"scores.json").write_text(json.dumps(scores,indent=2))
