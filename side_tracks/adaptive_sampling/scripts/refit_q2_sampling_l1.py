"""Diagnostic minimum-L1 refit of frozen OMP-guided acquisition sequences."""
import os,json,time,warnings
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog,OptimizeWarning
from scipy.linalg import lstsq
from adaptive_q2_sampling import make_pool,acquire,PH
ROOT=Path(__file__).resolve().parents[1];OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
BUDGETS=[64,96,128,192,256]
def solve(A,y):
    norms=np.linalg.norm(A,axis=0);norms[norms<1e-14]=1;Z=A/norms
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        result=linprog(np.ones(2*A.shape[1]),A_eq=np.column_stack([Z,-Z]),b_eq=y,
            bounds=(0,None),method='highs',options={'time_limit':2.0,'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9,'threads':2})
    if not result.success:return None,result.message
    w=(result.x[:A.shape[1]]-result.x[A.shape[1]:])/norms
    ix=np.flatnonzero(abs(w)>1e-7*max(np.max(abs(w)),1e-15));w[:]=0
    if len(ix):w[ix]=lstsq(A[:,ix],y,cond=1e-10,lapack_driver='gelsy')[0]
    return w,'optimal'
def main():
    previous=json.loads((ROOT/'workflow/work/ADAPTIVE_Q2_SAMPLING/compare-01/frozen.json').read_text());frozen=[];labels_recomputed=0;start=time.monotonic()
    for regime in ('broad','redundant'):
        for rep in range(4):
            seed=1000100+rep*100+(0 if regime=='broad' else 10000);P,e,X,G=make_pool(seed,regime);cache={}
            for run in [r for r in previous if r['regime']==regime and r['replicate']==rep]:
                rows=[]
                for old in run['history']:
                    if old['labels'] not in BUDGETS:continue
                    ids=old['indices']
                    for i in ids:
                        if i not in cache:cache[i]=acquire(P,e,i);labels_recomputed+=1
                    y=np.array([cache[i] for i in ids]);w,status=solve(X[ids],y)
                    rows.append({'labels':old['labels'],'solver_status':status,'coefficients':w.tolist() if w is not None else None})
                frozen.append({'regime':regime,'replicate':rep,'strategy':run['strategy'],'history':rows})
            (OUT/'frozen_partial.json').write_text(json.dumps(frozen));print(regime,rep,'L1 refit',time.monotonic()-start,flush=True)
    (OUT/'frozen.json').write_text(json.dumps(frozen))
    ref=np.zeros(451)
    for t in json.loads((PH/'phase5/results/f_fit.json').read_text())['least_squares']['terms']:
        if t['index']<451:ref[t['index']]=float(Fraction(t['fraction']))
    Pt,et,Xt,_=make_pool(1029901,'broad',128,True);yt=np.array([acquire(Pt,et,i) for i in range(128)])
    for r in frozen:
        for h in r['history']:
            if h['coefficients'] is None:h.update(response_rel=None,coefficient_rel=None,correct_formula=False);continue
            w=np.array(h['coefficients']);h['response_rel']=float(np.linalg.norm(Xt@w-yt)/np.linalg.norm(yt));h['coefficient_rel']=float(np.linalg.norm(w-ref)/np.linalg.norm(ref))
            h['support_exact']=bool(np.array_equal(w!=0,ref!=0));h['support_size']=int(np.sum(w!=0));h['correct_formula']=bool(h['support_exact'] and h['coefficient_rel']<1e-5 and h['response_rel']<1e-6)
        r['stable_recovery_labels']=next((h['labels'] for k,h in enumerate(r['history']) if all(x['correct_formula'] for x in r['history'][k:])),None)
    summary=[]
    for regime in ('broad','redundant'):
        for strategy in ('random','geometry','adaptive','full_feature_dopt'):
            rr=[r for r in frozen if r['regime']==regime and r['strategy']==strategy];errors=[r['history'][-1]['response_rel'] for r in rr if r['history'][-1]['response_rel'] is not None]
            summary.append({'regime':regime,'strategy':strategy,'recovery_labels':[r['stable_recovery_labels'] for r in rr],'successes':sum(r['stable_recovery_labels'] is not None for r in rr),'median_final_response_rel':float(np.median(errors)) if errors else None})
    (OUT/'results.json').write_text(json.dumps({'summary':summary,'runs':frozen,'recomputed_training_labels':labels_recomputed,'test_labels':128,'reference_rel':float(np.linalg.norm(Xt@ref-yt)/np.linalg.norm(yt)),'scope':'DiagnosticL1refit of alreadyfrozenOMPbasedselection; notL1adaptiveacquisition; freshtest, noonlinecostclaim'}))
    print(json.dumps(summary),flush=True)
if __name__=='__main__':main()
