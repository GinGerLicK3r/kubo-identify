"""Sparse acquisition for451 columns in the five-band Q2 zero-energy-jet sector."""
import os,json,time
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.linalg import lstsq,svd
from run_q2_named_energy_search import pjets,spectra,target,geometries,PH
from prepare_physo_separated import swap
OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
BUDGETS=[32,48,64,80,96,128,160,192,256];REPS=4;NPOOL=512
def make_pool(seed,regime,n=NPOOL,test=False):
    P=pjets(n,seed);e=spectra(n,seed+1)
    if test:
        rng=np.random.default_rng(seed+2);o=rng.uniform(-4,4,(1,n));e=np.vstack([o,o+np.cumsum(rng.uniform(2.8,4.5,(4,n)),axis=0)])
    elif regime=='redundant':
        rng=np.random.default_rng(seed+2);mask=rng.random(n)<.9;e[:,mask]=e[0,mask]+np.arange(5)[:,None]
    G0=geometries(P,0);Gs=[geometries(swap(P,b),1) for b in (2,3,4)]
    D=e[1]-e[0];X=np.column_stack([G0,sum((e[b]-e[0])[:,None]*Gs[b-2] for b in (2,3,4))/D[:,None]])
    G=np.column_stack([G0,*Gs]);return P,e,X,G
def acquire(P,e,i):
    return float(target({k:v[i:i+1] for k,v in P.items()},e[:,i:i+1],{})[0,0])
def fit(A,y):
    # Common greedy sparse fitter; no reference support or coefficients supplied.
    norms=np.linalg.norm(A,axis=0);norms[norms<1e-14]=1
    Z=A/norms;res=y.copy();support=[];coeff=np.zeros(A.shape[1]);scale=max(np.linalg.norm(y),1e-15)
    for _ in range(min(60,len(y)-3)):
        corr=np.abs(Z.T@res);corr[support]=-np.inf;j=int(np.argmax(corr));support.append(j)
        w=lstsq(Z[:,support],y,cond=1e-10,lapack_driver='gelsy')[0];res=y-Z[:,support]@w
        if np.linalg.norm(res)<1e-9*scale:break
    coeff[support]=w/norms[support]
    # Remove only numerical tails, then refit original columns.
    keep=np.flatnonzero(abs(coeff)>1e-7*max(np.max(abs(coeff)),1e-15))
    coeff[:]=0
    if len(keep):coeff[keep]=lstsq(A[:,keep],y,cond=1e-10,lapack_driver='gelsy')[0]
    return coeff,float(np.linalg.norm(A@coeff-y)/scale)
class Design:
    def __init__(self,X):
        X=X/np.maximum(np.sqrt(np.mean(X**2,axis=0)),1e-12)
        u,s,_=svd(X,full_matrices=False,check_finite=False);self.B=u[:,s>1e-10*s[0]]*s[s>1e-10*s[0]]
        self.inv=np.eye(self.B.shape[1])/1e-5;self.score=np.sum(self.B*self.B,axis=1)/1e-5
    def add(self,i):
        v=self.inv@self.B[i];den=1+self.B[i]@v;self.score-=np.square(self.B@v)/den;self.inv-=np.outer(v,v)/den
def main():
    runs=[];cost=0;start=time.monotonic()
    for regime in ('broad','redundant'):
        for rep in range(REPS):
            seed=1000100+rep*100+(0 if regime=='broad' else 10000)
            P,e,X,G=make_pool(seed,regime);cache={}
            initial=np.random.default_rng(seed+3).choice(NPOOL,32,replace=False).tolist()
            for strategy in ('random','geometry','adaptive','full_feature_dopt'):
                ids=list(initial);rng=np.random.default_rng(seed+4);design=Design(G if strategy=='geometry' else X)
                for i in ids:design.add(i)
                history=[]
                for budget in BUDGETS:
                    if len(ids)<budget:
                        batch=budget-len(ids)
                        if strategy=='adaptive':
                            yy=np.array([cache[i] for i in ids]);committee=[]
                            for b in range(6):
                                sub=rng.choice(len(ids),max(16,int(.8*len(ids))),replace=False)
                                w,_=fit(X[np.array(ids)[sub]],yy[sub]);committee.append(X@w)
                            variance=np.var(committee,axis=0);available=np.ones(NPOOL,bool);available[ids]=False
                            # Greedy diverse batch: variance prioritized, D-opt score breaks redundant predictions.
                            vscale=max(np.max(variance),1e-30)
                        for _ in range(batch):
                            available=np.ones(NPOOL,bool);available[ids]=False
                            if strategy=='random':i=int(rng.choice(np.flatnonzero(available)))
                            else:
                                score=design.score.copy()
                                if strategy=='adaptive':score=(variance/vscale)*(np.maximum(score,0)/max(np.max(score),1e-30))**.25
                                score[~available]=-np.inf;i=int(np.argmax(score))
                            ids.append(i);design.add(i)
                    for i in ids:
                        if i not in cache:cache[i]=acquire(P,e,i);cost+=1
                    w,err=fit(X[ids],np.array([cache[i] for i in ids]))
                    history.append({'labels':budget,'coefficients':w.tolist(),'train_rel':err,'support_size':int(np.sum(w!=0)),'indices':list(ids)})
                runs.append({'regime':regime,'replicate':rep,'strategy':strategy,'history':history})
                (OUT/'progress.json').write_text(json.dumps({'regime':regime,'replicate':rep,'strategy':strategy,'elapsed':time.monotonic()-start}))
            print(regime,rep,'done',time.monotonic()-start,flush=True)
    (OUT/'frozen.json').write_text(json.dumps(runs))
    # Reference and fresh test labels only after all selection/fit decisions frozen.
    ref=np.zeros(451)
    for t in json.loads((PH/'phase5/results/f_fit.json').read_text())['least_squares']['terms']:
        if t['index']<451:ref[t['index']]=float(Fraction(t['fraction']))
    Pt,et,Xt,_=make_pool(1029801,'broad',128,True);yt=np.array([acquire(Pt,et,i) for i in range(128)])
    reference_rel=float(np.linalg.norm(Xt@ref-yt)/np.linalg.norm(yt));summary=[]
    for r in runs:
        for h in r['history']:
            w=np.array(h['coefficients']);h['response_rel']=float(np.linalg.norm(Xt@w-yt)/np.linalg.norm(yt));h['coefficient_rel']=float(np.linalg.norm(w-ref)/np.linalg.norm(ref))
            h['support_exact']=bool(np.array_equal(w!=0,ref!=0));h['correct_formula']=bool(h['support_exact'] and h['coefficient_rel']<1e-5 and h['response_rel']<1e-6)
        r['stable_recovery_labels']=next((h['labels'] for k,h in enumerate(r['history']) if all(x['correct_formula'] for x in r['history'][k:])),None)
    for regime in ('broad','redundant'):
        for strategy in ('random','geometry','adaptive','full_feature_dopt'):
            rr=[r for r in runs if r['regime']==regime and r['strategy']==strategy];n=[r['stable_recovery_labels'] for r in rr]
            summary.append({'regime':regime,'strategy':strategy,'recovery_labels':n,'successes':sum(x is not None for x in n),
                'median_final_response_rel':float(np.median([r['history'][-1]['response_rel'] for r in rr])),
                'median_final_coefficient_rel':float(np.median([r['history'][-1]['coefficient_rel'] for r in rr]))})
    (OUT/'results.json').write_text(json.dumps({'summary':summary,'runs':runs,'reference_support':int(np.sum(ref!=0)),'reference_heldout_rel':reference_rel,'actual_cached_train_labels':cost,'test_labels':128,'scope':'451columns, five-band local polarized Q2 zero-energy-derivative sector; retrospective curves, not full47 or online stops'}))
    print(json.dumps(summary),flush=True)
if __name__=='__main__':main()
