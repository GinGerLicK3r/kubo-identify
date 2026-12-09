"""Fresh prospective stopping audit, using no answer or test labels to stop."""
import os,json,time
from pathlib import Path
import numpy as np
from adaptive_kubo_sampling import pool,label,fits,dopt,POWERS,MAX_LABELS,REPLICATES
OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
def main():
    frozen=[];actual_train=0
    for regime in ('broad','redundant'):
        for rep in range(REPLICATES):
            seed=997100+rep*100+(0 if regime=='broad' else 10000)
            candidates,G,F=pool(seed,regime);cache={}
            def acquire(i):
                nonlocal actual_train
                if i not in cache:cache[i]=label(candidates[i]);actual_train+=1
                return cache[i]
            initial=np.random.default_rng(seed+2).choice(len(G),4,replace=False).tolist()
            B=G/np.maximum(np.sqrt(np.mean(G**2,axis=0)),1e-12)
            full=np.concatenate(list(F),axis=1);scale=np.maximum(np.sqrt(np.mean(full**2,axis=0)),1e-12)
            u,s,_=np.linalg.svd(full/scale,full_matrices=False);BF=u[:,s>1e-10*s[0]]*s[s>1e-10*s[0]]
            for strategy in ('random','geometry','adaptive','full_feature_dopt'):
                rng=np.random.default_rng(seed+3);ids=list(initial);ys=[acquire(i) for i in ids];history=[]
                while True:
                    w,errors,weights,j=fits(F,ids,np.array(ys))
                    consistent=int(np.sum(errors<=max(1e-6,errors.min()*2)))
                    # Same answer-free online criterion for every strategy.
                    stop=len(ids)>=5 and consistent==1 and errors[j]<1e-6 and np.linalg.matrix_rank(F[j,ids])==4
                    history.append({'labels':len(ids),'consistent_models':consistent,'training_rel':float(errors[j])})
                    if stop or len(ids)==MAX_LABELS:break
                    available=np.ones(len(G),bool);available[ids]=False
                    if strategy=='random':i=int(rng.choice(np.flatnonzero(available)))
                    else:
                        if strategy=='geometry':score=dopt(B,ids)
                        elif strategy=='full_feature_dopt':score=dopt(BF,ids)
                        else:
                            pred=np.einsum('mni,mi->mn',F,w);mean=weights@pred;score=weights@((pred-mean)**2)
                            if np.max(score)<1e-22:score=dopt(BF,ids)
                        score[~available]=-np.inf;i=int(np.argmax(score))
                    ids.append(i);ys.append(acquire(i))
                frozen.append({'regime':regime,'replicate':rep,'strategy':strategy,'labels':len(ids),'stopped':bool(stop),'model':int(j),
                               'coefficients':w[j].tolist(),'candidate_indices':ids,'initial':initial,'history':history})
    (OUT/'frozen.json').write_text(json.dumps(frozen,indent=2))
    test,Gt,Ft=pool(999901,'broad',True);yt=np.array([label(r) for r in test]);truth=np.array([1.,-1.,-1.,0.]);jtrue=POWERS.index((1,1))
    for r in frozen:
        w=np.array(r['coefficients']);j=r['model'];r['response_rel']=float(np.linalg.norm(Ft[j]@w-yt)/np.linalg.norm(yt))
        r['coefficient_rel']=float(np.linalg.norm(w-truth)/np.linalg.norm(truth)) if j==jtrue else None
        r['verified_success']=bool(r['stopped'] and j==jtrue and r['response_rel']<1e-5 and r['coefficient_rel']<1e-4)
    summary=[]
    for regime in ('broad','redundant'):
        for strategy in ('random','geometry','adaptive','full_feature_dopt'):
            rr=[r for r in frozen if r['regime']==regime and r['strategy']==strategy]
            summary.append({'regime':regime,'strategy':strategy,'successes':sum(r['verified_success'] for r in rr),'false_stops':sum(r['stopped'] and not r['verified_success'] for r in rr),
                'capped':sum(not r['stopped'] for r in rr),'labels':[r['labels'] for r in rr],
                'median_labels_spent':float(np.median([r['labels'] for r in rr])),'total_labels_spent':sum(r['labels'] for r in rr),
                'median_response_rel':float(np.median([r['response_rel'] for r in rr])),'worst_response_rel':max(r['response_rel'] for r in rr)})
    (OUT/'results.json').write_text(json.dumps({'summary':summary,'runs':frozen,'actual_unique_train_labels':actual_train,'test_labels':len(yt),'scope':'fresh-pool prospective stopping audit of fixed25model comparison'},indent=2))
    print(json.dumps(summary),flush=True)
if __name__=='__main__':main()
