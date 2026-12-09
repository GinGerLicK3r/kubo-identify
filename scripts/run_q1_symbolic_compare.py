"""Matched-budget pilot. Fixed search grammar, splits and selection rules below."""
from itertools import product
import json
import os
from pathlib import Path
import numpy as np
from qgeom.benchmarks.q1_two_band.q1_selection_data import (
    periodic_grid, _geometry, _textures, _spectral_inputs, _labels,
)

assert os.environ['QGEOM_TASK_ID']=='Q1_SYMBOLIC_COMPARE'
out=Path(os.environ['QGEOM_OUTPUT_DIR'])
config=json.loads(Path('configs/Q1_2B_SELECTION001.json').read_text())
grid=periodic_grid(128)
momenta=np.random.default_rng(84971).permutation(128**2)


def sample(scales, count, seed, ids):
    textures=_textures(seed,count,'M')
    g=np.stack([_geometry(*grid,t,ids) for t in textures],axis=1)
    x,y=(v.ravel()[ids] for v in grid)
    batches=[]
    for scale in scales:
        cfg=dict(config,spectrum=dict(config['spectrum'],scale=scale))
        z=_spectral_inputs(x,y,cfg)
        labels=np.stack([_labels(x,y,t,z,cfg) for t in textures],axis=1)
        batches.append((z,g,labels))
    return tuple(map(np.concatenate,zip(*batches)))


def basis(z,powers):
    gap,sx,sy=z.T
    base=np.column_stack((sx,sy,np.ones(len(z)),np.ones(len(z))))
    return base[:,:,None]*np.stack([gap**p for p in powers],axis=1)[:,None,:]


def ridge(data,powers):
    z,g,y=data
    x=(g[:,:,:,None]*basis(z,powers)[:,None]).reshape(y.size,-1)
    rms=np.sqrt(np.mean(x*x,axis=0))
    scaled=x/rms
    weights=np.linalg.solve(scaled.T@scaled/y.size+1e-6*np.eye(len(rms)),scaled.T@y.ravel()/y.size)
    return (weights/rms).reshape(4,-1)


def table(data):
    _,g,y=data
    return np.stack([np.linalg.lstsq(a,b,rcond=None)[0] for a,b in zip(g,y)])


# Each tree has at most two binary operations. Signed leaves/expressions
# come from a scalar amplitude (integer or fitted real), with zero separate.
leaves=('1','D','X','Y')
trees=[list(leaves),[],[]]
for size in (1,2):
    for left_size in range(size):
        for l,r in product(trees[left_size],trees[size-1-left_size]):
            for op in '+-*/':
                if op in '+*' and repr(l)>repr(r):
                    continue
                trees[size].append((op,l,r))


def evaluate(tree,z):
    if isinstance(tree,str):
        return np.ones(len(z)) if tree=='1' else z[:,leaves.index(tree)-1]
    op,l,r=tree
    a,b=evaluate(l,z),evaluate(r,z)
    if op=='+': return a+b
    if op=='-': return a-b
    if op=='*': return a*b
    with np.errstate(divide='ignore',invalid='ignore'):
        return np.divide(a,b,out=np.full_like(a,np.nan),where=np.abs(b)>1e-10)


train=sample([.78,1.,1.32],12,85211,momenta[:192])
val=sample([.92,1.18],8,85212,momenta[192:320])
z=np.concatenate((train[0],val[0]))
n=len(train[0])
ct,cv=table(train),table(val)
var=np.mean(ct**2)
# Fixed complexity cost per operation or free coefficient, in global RMS units.
penalty=.002**2*var
best=np.mean(cv**2,axis=0)
selected=[(0.,'1')]*4
seen=set()
for size,group in enumerate(trees):
    for tree in group:
        v=evaluate(tree,z)
        if not np.isfinite(v).all() or np.max(abs(v))==0: continue
        key=np.round(v/np.max(abs(v)),10).tobytes()
        if key in seen: continue
        seen.add(key)
        a=v[:n]@ct/(v[:n]@v[:n])
        for weights,extra in ((np.rint(a),0),(a,1)):
            err=np.mean((v[n:,None]*weights-cv)**2,axis=0)+(size+extra)*penalty
            for j in np.flatnonzero(err<best):
                best[j]=err[j]
                selected[j]=(float(weights[j]),tree)

powersets={'full':[-1,0,1],'reduced':[0,1]}
fits={k:ridge(train,p) for k,p in powersets.items()}
(out/'frozen_models.json').write_text(json.dumps(dict(symbolic=selected,ridge={k:v.tolist() for k,v in fits.items()},unique_train_validation_candidates=len(seen)),indent=2))
z,g,y=sample([.51,1.76],6,85213,momenta[320:832])
d,x,ytilt=z.T
truth=np.column_stack((x/d,-ytilt/d,-np.ones(len(z)),np.zeros(len(z))))
models={k:np.sum(basis(z,powersets[k])*w,axis=2) for k,w in fits.items()}
models['symbolic']=np.column_stack([a*evaluate(t,z) for a,t in selected])
scores={}
for k,c in models.items():
    pred=np.sum(g*c[:,None],axis=2)
    scores[k]=dict(response_pct=100*np.linalg.norm(pred-y)/np.linalg.norm(y),
                   coefficient_pct=100*np.linalg.norm(c-truth)/np.linalg.norm(truth))
    assert np.isfinite(list(scores[k].values())).all()
(out/'scores.json').write_text(json.dumps(scores,indent=2))
print(scores,selected,{k:w.round(4).tolist() for k,w in fits.items()})
