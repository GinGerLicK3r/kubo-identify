"""Finite symbolic dictionary, grouped forward least squares, validation-only stage choice."""
import json
import numpy as np
from run_raw_energy import cfg, out, sample

STAGES = ["raw energies", "products and ratios", "first derivatives",
          "derivatives / single bands", "derivatives / sums and differences",
          "derivatives / quadratic denominators"]
CHANNELS = ["gxy", "gxx", "dx_gxy", "dy_gxx"]
TOL_PP = 0.01
order = np.random.default_rng(730186).permutation(128**2)


def library(features):
    v, c, one = (features[k][0] for k in ("v", "c", "1"))
    columns = {}
    pairs = []

    def column(name, value, stage):
        columns[name] = (value, stage)

    def pair(names, values, stage):
        for n, x in zip(names, values):
            column(n, x, stage)
        pairs.append(names)

    column("1", one, 0)
    pair(("v", "c"), (v, c), 0)
    column("(v+c)", v+c, 0)
    column("(c-v)", c-v, 0)
    for name, value in [("v*v",v*v), ("c*c",c*c), ("v*c",v*c),
                        ("v/c",v/c), ("c/v",c/v)]:
        column(name, value, 1)
    for axis in "xy":
        names = [f"d{axis}{b}" for b in "vc"]
        vals = [features[n][0] for n in names]
        pair(tuple(names), vals, 2)
        for denom, value, stage in [("v",v,3), ("c",c,3), ("(c-v)",c-v,4),
                                    ("(v+c)",v+c,4), ("v*v",v*v,5),
                                    ("v*c",v*c,5), ("c*c",c*c,5),
                                    ("(c-v)^2",(c-v)**2,5)]:
            if np.min(abs(value)) <= 1e-9:
                continue
            pair(tuple(n+"/"+denom for n in names), [x/value for x in vals], stage)
    return columns, pairs


def data(scales,count,seed,ids,config=None):
    f,g,y,z=sample(scales,count,seed,ids,config)
    cols,pairs=library(f)
    truth=np.column_stack((z[:,1]/z[:,0],-z[:,2]/z[:,0],-np.ones(len(z)),np.zeros(len(z))))
    planted=np.zeros_like(truth)
    planted[:,0]=(4*f["dxv"][0]+3*f["dxc"][0])/z[:,0]
    targets=[y.ravel(),np.einsum("mga,ma->mg",g,planted).ravel()]
    return cols,pairs,g,targets,[truth,planted]


def independent(cols,stage):
    basis=[]
    names=[]
    for name,(x,cost) in sorted(cols.items(),key=lambda entry:entry[1][1]):
        if cost>stage: continue
        u=x/np.linalg.norm(x)
        if basis:
            q=np.column_stack(basis)
            for _ in range(2):
                u=u-q@(q.T@u)
        norm=np.linalg.norm(u)
        if norm>1e-9:
            basis.append(u/norm)
            names.append(name)
    return names


def design(data,names):
    cols,_,g,_,_=data
    return np.column_stack([(cols[n][0][:,None]*g[:,:,i]).ravel()
                            for i in range(4) for n in names])


def rel(pred,target):
    return float(100*np.linalg.norm(pred-target)/np.linalg.norm(target))


def fit(train,val,stage):
    names=independent(train[0],stage)
    x=design(train,names)
    xv=design(val,names)
    norms=np.linalg.norm(x,axis=0)
    xn=x/norms
    gram=xn.T@xn
    groups=[(i,) for i in range(x.shape[1])]
    for a,b in train[1]:
        if a in names and b in names:
            groups.extend((i*len(names)+names.index(a),i*len(names)+names.index(b)) for i in range(4))
    flat=[(name,geom) for geom in CHANNELS for name in names]
    results=[]
    for y,yv in zip(train[3],val[3]):
        base=xn.T@y
        selected=[]
        path=[]
        while len(selected)<16:
            rem=gram.copy()
            corr=base.copy()
            if selected:
                cross=gram[:,selected]
                sub=cross[selected,:]
                rem-=cross@np.linalg.solve(sub,cross.T)
                corr-=cross@np.linalg.solve(sub,base[selected])
            gains=[]
            for group in groups:
                idx=list(group)
                if any(i in selected for i in idx): continue
                block=rem[np.ix_(idx,idx)]
                if np.linalg.eigvalsh(block)[0]<1e-10: continue
                gain=corr[idx]@np.linalg.solve(block,corr[idx])
                gains.append((float(gain),idx))
            if not gains: break
            gain,idx=max(gains,key=lambda item:item[0])
            if gain < 1e-20*(y@y): break
            selected.extend(idx)
            weights=np.linalg.lstsq(x[:,selected],y,rcond=1e-10)[0]
            path.append(dict(error=rel(xv[:,selected]@weights,yv),
                             terms=[[*flat[j],float(w)] for j,w in zip(selected,weights)]))
        lowest=min(p["error"] for p in path)
        results.append(next(p for p in path if p["error"]<=lowest+TOL_PP))
    return dict(stage=STAGES[stage],raw=sum(v[1]<=stage for v in train[0].values()),
                independent=len(names),models=results)


def train_stages():
    train=data([.78,1,1.32],12,87091,order[:192])
    val=data([.92,1.18],8,87092,order[192:320])
    stages=[fit(train,val,i) for i in range(len(STAGES))]
    chosen=[]
    for j in range(2):
        best=min(s["models"][j]["error"] for s in stages)
        chosen.append(next(i for i,s in enumerate(stages) if s["models"][j]["error"]<=best+TOL_PP))
    (out/"frozen.json").write_text(json.dumps(dict(stages=stages,chosen=chosen,tolerance_pp=TOL_PP),indent=2))
    return stages,chosen


def score(test,stages,chosen):
    scores=[]
    for j,i in enumerate(chosen):
        terms=stages[i]["models"][j]["terms"]
        c=np.zeros_like(test[4][j])
        for name,geom,w in terms:
            c[:,CHANNELS.index(geom)]+=w*test[0][name][0]
        pred=np.einsum("mga,ma->mg",test[2],c).ravel()
        scores.append(dict(response_pct=rel(pred,test[3][j]),weight_pct=rel(c,test[4][j])))
    return scores


if __name__ == "__main__":
    stages,chosen=train_stages()
    # Held-out new spectrum shape, gap scales, textures and momenta.
    config=dict(cfg,spectrum=dict(cfg["spectrum"],tilt=[.19,-.11,.065]),
                r_coefficients=[1.72,.12,.19,-.06])
    test=data([.51,1.76],6,87093,order[320:832],config)
    scores=score(test,stages,chosen)
    (out/"scores.json").write_text(json.dumps(scores,indent=2))
    for s in stages:
        print(s["stage"],s["independent"],[(m["error"],len(m["terms"])) for m in s["models"]])
    for j,i in enumerate(chosen): print(j,i,stages[i]["models"][j],scores[j])
