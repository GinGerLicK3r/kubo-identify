"""Raw-energy search. Geometry and microscopic labels use the existing benchmark."""
import json
import os
from pathlib import Path
import numpy as np
from qgeom.benchmarks.q1_two_band.q1_selection_data import (
    _textures, _geometry, _labels, _spectral_inputs, periodic_grid, q1_isospectral_model as model)

out = Path(os.environ["QGEOM_OUTPUT_DIR"])
cfg = json.loads(Path("configs/Q1_2B_SELECTION001.json").read_text())
grid = periodic_grid(128)
order = np.random.default_rng(84971).permutation(128**2)

def atoms(v, c, ids):
    # Same grammar for both bands and both axes. Differentiate on the full periodic grid.
    base = {"1": np.ones_like(v), "v": v, "c": c}
    fields = dict(base)
    for left in ("v", "c"):
        for right in ("v", "c"):
            for op in "+-":
                fields[f"({left}{op}{right})"] = (base[left]+base[right] if op=="+" else base[left]-base[right])
    result = {}
    for name, field in fields.items():
        cost = int(len(name)>1)
        result[name] = (field.ravel()[ids],cost)
        for axis, label in enumerate("xy"):
            k = np.fft.fftfreq(128,1/128).reshape((-1,1) if axis==0 else (1,-1))
            derivative = np.fft.ifft(1j*k*np.fft.fft(field,axis=axis),axis=axis).real
            result[f"d{label}{name}"] = (derivative.ravel()[ids],cost+1)
    return result

def sample(scales,count,seed,ids,config=None):
    config = cfg if config is None else config
    textures=_textures(seed,count,"R")
    g=np.stack([_geometry(*grid,t,ids) for t in textures],axis=1)
    x,y=(v.ravel()[ids] for v in grid)
    blocks=[]; labels=[]; truth=[]
    for scale in scales:
        conf=dict(config,spectrum=dict(config["spectrum"],scale=scale))
        b=model.spectral(*grid,conf["spectrum"],conf["r_coefficients"])
        blocks.append(atoms(b["d0"]-b["r"],b["d0"]+b["r"],ids))
        z=_spectral_inputs(x,y,conf)
        np.testing.assert_allclose(blocks[-1]["c"][0]-blocks[-1]["v"][0],z[:,0],rtol=1e-12)
        labels.append(np.stack([_labels(x,y,t,z,conf) for t in textures],axis=1))
        truth.append(z)
    features={k:(np.concatenate([b[k][0] for b in blocks]),cost) for k,(_,cost) in blocks[0].items()}
    return features,np.tile(g,(len(scales),1,1)),np.concatenate(labels),np.concatenate(truth)

def coefficient_table(g,y):
    return np.stack([np.linalg.lstsq(a,b,rcond=None)[0] for a,b in zip(g,y)])

def candidates(features):
    for a,(x,cost) in features.items():
        yield (a,),cost,x
        for b,(y,other) in features.items():
            if cost+other+1>4: continue
            yield (a,"*",b),cost+other+1,x*y
            if np.min(abs(y))>1e-9:
                yield (a,"/",b),cost+other+1,x/y

def main():
    ft,g,y,_=sample([.78,1,1.32],12,85211,order[:192])
    ct=coefficient_table(g,y)
    fv,g,y,_=sample([.92,1.18],8,85212,order[192:320])
    cv=coefficient_table(g,y)
    features={k:(np.r_[v,fv[k][0]],cost) for k,(v,cost) in ft.items()}
    penalty=.002**2*np.mean(ct**2)
    best=np.mean(cv**2,axis=0)
    selected=[(0.,("1",))]*4
    for key,cost,v in candidates(features):
        a,b=np.split(v,[len(ct)])
        if np.max(abs(a))<1e-9: continue
        amplitude=a@ct/(a@a)
        for weights,extra in ((np.rint(amplitude),0),(amplitude,1)):
            loss=np.mean((b[:,None]*weights-cv)**2,axis=0)+(cost+extra)*penalty
            for j in np.flatnonzero(loss<best-1e-14):
                best[j]=loss[j]; selected[j]=(float(weights[j]),key)
    (out/"frozen.json").write_text(json.dumps(selected,indent=2))
    f,g,y,z=sample([.51,1.76],6,913802,order[320:832])
    values={k:v for k,_,v in candidates(f) if k in {key for _,key in selected}}
    c=np.column_stack([a*values[key] for a,key in selected])
    pred=np.einsum("mta,ma->mt",g,c)
    d,x,t=z.T
    ref=np.column_stack((x/d,-t/d,-np.ones_like(d),np.zeros_like(d)))
    def errors(i):
        return dict(response_pct=100*np.linalg.norm((pred-y)[i])/np.linalg.norm(y[i]),weight_pct=100*np.linalg.norm((c-ref)[i])/np.linalg.norm(ref[i]))
    scores={k:errors(i) for k,i in [("pooled",slice(None)),("0.51",slice(512)),("1.76",slice(512,None))]}
    (out/"scores.json").write_text(json.dumps(scores,indent=2))
    print(selected,scores)


if __name__ == "__main__":
    main()
