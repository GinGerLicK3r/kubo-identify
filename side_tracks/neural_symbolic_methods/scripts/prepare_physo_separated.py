"""Extract coefficient tables in a numerical independent named geometric basis."""
import os,json
from pathlib import Path
import numpy as np
from scipy.linalg import qr,lstsq
from run_q2_named_energy_search import pjets,spectra,target,dy,geometries,BLOCKS
OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
def swap(P,b):
    ix=list(range(5));ix[2],ix[b]=ix[b],ix[2]
    return {(n,m):P[ix[n],m][:,ix,:][:,:,ix] for n in range(5) for m in range(16)}
def design(P,kind):
    if kind=='hessian':return geometries(P,8)
    if kind=='slope':return geometries(P,2)
    return np.column_stack([geometries(P,0)]+[geometries(swap(P,b),1) for b in (2,3,4)])
def labels(P,e,kind):
    return dy(P,e,target(P,e,{}),{'base':'base','hessian':(1,'hi'),'slope':(1,'h')}[kind])
def main():
    et=spectra(100,991802);ev=spectra(80,991803)
    # Test data remain unopened by symbolic training.
    rng=np.random.default_rng(991804);o=rng.uniform(-4,4,(1,140))
    ex=np.vstack([o,o+np.cumsum(rng.uniform(2.8,4.5,(4,140)),axis=0)])
    records=[]; candidates=[]
    for kind in ('hessian','slope','base'):
        P=pjets(1170 if kind=='base' else 80,991810+len(records))
        X=design(P,kind);norm=np.linalg.norm(X,axis=0);norm[norm==0]=1
        q,r,piv=qr(X/norm,mode='economic',pivoting=True)
        rank=int(np.sum(abs(np.diag(r))>1e-10*abs(r[0,0])))
        ix=piv[:rank];A=X[:,ix];Y=labels(P,et,kind)
        C=lstsq(A,Y,cond=1e-11,lapack_driver='gelsy')[0]
        CV=lstsq(A,labels(P,ev,kind),cond=1e-11,lapack_driver='gelsy')[0]
        CX=lstsq(A,labels(P,ex,kind),cond=1e-11,lapack_driver='gelsy')[0]
        names=BLOCKS[8 if kind=='hessian' else 2]['kept_columns'] if kind!='base' else BLOCKS[0]['kept_columns']+[f'spectator={b}: '+n for b in (2,3,4) for n in BLOCKS[1]['kept_columns']]
        norms=np.linalg.norm(C,axis=1);active=np.flatnonzero(norms>1e-8*max(norms))
        groups=[]
        for j in sorted(active,key=lambda j:-norms[j]):
            found=False
            for g in groups:
                v=C[g['representative']];a=float(C[j]@v/(v@v))
                if np.linalg.norm(C[j]-a*v)<1e-8*norms[j]:g['members'].append([int(j),a]);found=True;break
            if not found:groups.append({'representative':int(j),'members':[[int(j),1.]]})
        Ptest=pjets(24,991850+len(records));Xt=design(Ptest,kind)[:,ix]
        yt=labels(Ptest,ex,kind)
        reconstruction=float(np.linalg.norm(Xt@CX-yt)/np.linalg.norm(yt))
        np.savez(OUT/(kind+'.npz'),et=et,ev=ev,ex=ex,C=C,CV=CV,CX=CX,Xtest=Xt,Ytest=yt)
        record={'kind':kind,'rank':rank,'columns':len(norm),'active':len(active),'groups':groups,
                'names':[names[i] for i in ix],'geometry_test_rel':reconstruction,
                'train_reconstruction_rel':float(np.linalg.norm(A@C-Y)/np.linalg.norm(Y))}
        records.append(record)
        # One derivative shape per channel, plus two dominant base shapes.
        for g in groups[:2 if kind=='base' else 1]:candidates.append({'kind':kind,**g})
        print(kind,rank,len(active),len(groups),reconstruction,flush=True)
    (OUT/'decomposition.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
    (OUT/'selected.json').write_text(json.dumps(candidates,indent=2))
if __name__=='__main__':main()
