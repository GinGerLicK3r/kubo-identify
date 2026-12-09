"""Paired label-acquisition experiment on independent two-band Q1 Kubo labels."""
import os,sys,json,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
import numpy as np
from qgeom.core.two_band import matrix
from qgeom.benchmarks.q1_two_band import q1_isospectral_model as model,q1_kernel as kernel
from qgeom.benchmarks.q1_two_band.q1_selection_data import _textures
OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
POWERS=[(p,q) for p in (-1,0,1,2,3) for q in (-1,0,1,2,3)]
MAX_LABELS=24;REPLICATES=12
def geometry(x,y,p,h=.003):
    def P(dx,dy):
        n=model.texture(x+dx,y+dy,p)['n'];H=matrix(np.zeros_like(x),*np.moveaxis(n,-1,0))
        _,v=np.linalg.eigh(H);u=v[...,0];return u[..., :,None]*u[...,None,:].conj()
    first={-3:-1/60,-2:3/20,-1:-3/4,1:3/4,2:-3/20,3:1/60}
    second={-3:1/90,-2:-3/20,-1:1.5,0:-49/18,1:1.5,2:-3/20,3:1/90}
    px=sum(a*P(i*h,0) for i,a in first.items())/h
    py=sum(a*P(0,i*h) for i,a in first.items())/h
    pxx=sum(a*P(i*h,0) for i,a in second.items())/h**2
    pxy=sum(a*b*P(i*h,j*h) for i,a in first.items() for j,b in first.items())/h**2
    tr=lambda a:np.trace(a,axis1=-2,axis2=-1).real
    return np.column_stack([.5*tr(px@py),.5*tr(px@px),.5*tr(pxx@py+px@pxy),tr(px@pxy)])
def pool(seed,regime,test=False):
    rng=np.random.default_rng(seed);textures=_textures(seed+1,12,'A');records=[];gs=[]
    for p in textures:
        x=rng.uniform(-np.pi,np.pi,16);y=rng.uniform(-np.pi,np.pi,16);gs.append(geometry(x,y,p))
        for xx,yy in zip(x,y):
            gap=float(rng.uniform(2.8,4.5) if test else rng.uniform(.8,2.5))
            if regime=='redundant' and not test and rng.random()<.9:gap=1.6
            tilt=rng.uniform(-.1,.1,3);tilt[2]*=.2
            spec={'scale':gap/2,'tilt':tilt.tolist()}
            s=model.spectral(np.array([xx]),np.array([yy]),spec,[1,0,0,0])
            records.append({'x':float(xx),'y':float(yy),'texture':p,'spectrum':spec,'gap':gap,'sx':float(2*s['d0x'][0]),'sy':float(2*s['d0y'][0])})
    G=np.vstack(gs);d=np.array([r['gap'] for r in records]);sx=np.array([r['sx'] for r in records]);sy=np.array([r['sy'] for r in records])
    F=np.stack([np.column_stack([sx/d**p*G[:,0],sy/d**q*G[:,1],G[:,2],G[:,3]]) for p,q in POWERS])
    return records,G,F
def label(r):
    b=model.matrices(np.array([r['x']]),np.array([r['y']]),r['texture'],r['spectrum'],[1,0,0,0])
    b['energies'],b['vectors']=np.linalg.eigh(b['H'])
    return float(kernel.direct_derivative(b)['Y_K'][0].real)
def fits(F,ids,y):
    ys=max(np.linalg.norm(y),1e-12);ww=[];errors=[]
    for A in F[:,ids,:]:
        norms=np.linalg.norm(A,axis=0);norms[norms<1e-15]=1
        w=np.linalg.lstsq(A/norms,y,rcond=1e-10)[0]/norms
        ww.append(w);errors.append(np.linalg.norm(A@w-y)/ys)
    errors=np.array(errors);best=errors.min();accepted=errors<=max(1e-6,best*2)
    indices=np.flatnonzero(accepted)
    # No reference answer in model selection; favor simplest compatible exponents.
    chosen=min(indices,key=lambda j:(abs(POWERS[j][0])+abs(POWERS[j][1]),errors[j],j))
    weights=np.exp(-.5*(errors/max(1e-6,best*2))**2);weights/=weights.sum()
    return np.array(ww),errors,weights,chosen
def dopt(B,ids):
    gram=B[ids].T@B[ids]+1e-6*np.eye(B.shape[1]);inv=np.linalg.inv(gram)
    return np.einsum('ni,ij,nj->n',B,inv,B)
def main():
    records=[];cost={'training_actual_unique_scalar_labels':0,'test_scalar_labels':0};frozen=[]
    # Geometry finite-difference calibration, no Kubo labels or analytic geometry.
    p=_textures(995001,1,'C')[0];x=np.array([.2,.7,1.2]);y=np.array([-.4,.3,.8])
    g1,g2=geometry(x,y,p,.003),geometry(x,y,p,.006)
    fd=float(np.linalg.norm(g1-g2)/np.linalg.norm(g1));assert fd<1e-6
    for regime in ('broad','redundant'):
        for rep in range(REPLICATES):
            seed=995100+rep*100+(0 if regime=='broad' else 10000)
            candidates,G,F=pool(seed,regime);cache={}
            def acquire(i):
                if i not in cache:cache[i]=label(candidates[i]);cost['training_actual_unique_scalar_labels']+=1
                return cache[i]
            initial=np.random.default_rng(seed+2).choice(len(G),4,replace=False).tolist()
            B=G/np.maximum(np.sqrt(np.mean(G**2,axis=0)),1e-12)
            full=np.concatenate(list(F),axis=1);scale=np.maximum(np.sqrt(np.mean(full**2,axis=0)),1e-12)
            # SVD removes exactly redundant candidate columns, using no labels.
            u,s,_=np.linalg.svd(full/scale,full_matrices=False);BF=u[:,s>1e-10*s[0]]*s[s>1e-10*s[0]]
            for strategy in ('random','geometry','adaptive','full_feature_dopt'):
                rng=np.random.default_rng(seed+3);ids=list(initial);yvals=[acquire(i) for i in ids];history=[];start=time.monotonic()
                while True:
                    w,errors,weights,j=fits(F,ids,np.array(yvals))
                    history.append({'labels':len(ids),'model':int(j),'coefficients':w[j].tolist(),'training_rel':float(errors[j]),'candidate_indices':list(ids),'consistent_models':int(np.sum(errors<=max(1e-6,errors.min()*2)))})
                    if len(ids)==MAX_LABELS:break
                    available=np.ones(len(G),bool);available[ids]=False
                    if strategy=='random':i=int(rng.choice(np.flatnonzero(available)))
                    else:
                        if strategy=='geometry':score=dopt(B,ids)
                        elif strategy=='full_feature_dopt':score=dopt(BF,ids)
                        else:
                            preds=np.einsum('mni,mi->mn',F,w);mean=weights@preds
                            score=weights@((preds-mean)**2)
                            if np.max(score)<1e-22:score=dopt(BF,ids)
                        score[~available]=-np.inf;i=int(np.argmax(score))
                    ids.append(i);yvals.append(acquire(i))
                frozen.append({'regime':regime,'replicate':rep,'strategy':strategy,'initial':initial,'history':history,'selection_fit_seconds':time.monotonic()-start})
            print(regime,rep,'unique labeled',len(cache),flush=True)
    (OUT/'frozen.json').write_text(json.dumps(frozen,indent=2))
    # Held-out labels and analytic coefficient target only after every acquisition/model frozen.
    test,Gt,Ft=pool(999801,'broad',True);yt=np.array([label(r) for r in test]);cost['test_scalar_labels']=len(yt)
    truth=np.array([1.,-1.,-1.,0.]);truth_index=POWERS.index((1,1))
    diagnostic=float(np.linalg.norm(Ft[truth_index]@truth-yt)/np.linalg.norm(yt))
    for run in frozen:
        scores=[]
        for h in run['history']:
            w=np.array(h['coefficients']);j=h['model'];response=float(np.linalg.norm(Ft[j]@w-yt)/np.linalg.norm(yt))
            ce=float(np.linalg.norm(w-truth)/np.linalg.norm(truth)) if j==truth_index else None
            success=j==truth_index and ce<1e-4 and response<1e-5
            scores.append({**h,'response_rel':response,'coefficient_rel':ce,'correct_formula':bool(success)})
        stable=next((h['labels'] for k,h in enumerate(scores) if all(s['correct_formula'] for s in scores[k:])),None)
        records.append({k:v for k,v in run.items() if k!='history'}|{'curve':scores,'stable_recovery_labels':stable,'max_training_labels':MAX_LABELS})
    summary=[]
    for regime in ('broad','redundant'):
        for strategy in ('random','geometry','adaptive','full_feature_dopt'):
            rr=[r for r in records if r['regime']==regime and r['strategy']==strategy];n=[r['stable_recovery_labels'] for r in rr];found=[v for v in n if v is not None]
            summary.append({'regime':regime,'strategy':strategy,'successes':len(found),'runs':len(rr),'median_labels_if_success':float(np.median(found)) if found else None,
                'range_if_success':[min(found),max(found)] if found else None,'restricted_mean_labels':float(np.mean([v if v is not None else MAX_LABELS+1 for v in n])),
                'recovery_labels':n,'median_final_response_rel':float(np.median([r['curve'][-1]['response_rel'] for r in rr]))})
    (OUT/'results.json').write_text(json.dumps({'summary':summary,'runs':records,'cost':cost,'fd_calibration_rel':fd,'heldout_reference_discrepancy':diagnostic,'scope':'Q1 pointwise scalar Kubo labels; fixed25candidate energy-power models, not open-ended expression search'},indent=2))
    print(json.dumps(summary),flush=True)
if __name__=='__main__':main()
