import itertools, time, json, sys
import numpy as np
from compare_methods import s2_model, random_model, exact_dP, grid, rel, H1, IDX1, IDX2, IDX3

def subsets(I):
    I=list(I);n=len(I)
    for mask in range(1,2**n):
        A=tuple(I[i] for i in range(n) if mask>>i&1);B=tuple(I[i] for i in range(n) if not mask>>i&1)
        yield A,B

def recursive_dP(model,kx,ky,n,idx_list):
    """Recursion from P^2=P and [H,P]=0, all in the eigenbasis (block form)."""
    E,U=np.linalg.eigh(model.jet(kx,ky));Ud=np.swapaxes(U.conj(),-1,-2);nb=E.shape[-1]
    Hj={};D={():np.zeros(E.shape[:-1]+(nb,nb),complex)};D[()][...,n,n]=1
    inP=np.zeros(nb,bool);inP[n]=True
    denom=E[...,:,None]-E[...,None,:]   # E_a - E_b
    mask_off=inP[:,None]^inP[None,:]
    safe=np.where(mask_off,denom,1.0)
    def H(A):
        key=tuple(sorted(A))
        if key not in Hj:Hj[key]=Ud@model.jet(kx,ky,key)@U
        return Hj[key]
    def X(I):
        key=tuple(sorted(I))
        if key in D:return D[key]
        S=sum(X(A)@X(B) for A,B in subsets(key) if B)            # nonempty proper splits
        R=sum(H(A)@X(B)-X(B)@H(A) for A,B in subsets(key))         # includes B=() term
        out=np.where(mask_off,-R/safe,0)
        PP=np.outer(inP,inP);QQ=np.outer(~inP,~inP)
        out=out+np.where(PP,-S,0)+np.where(QQ,S,0)
        D[key]=out;return out
    return {I:U@X(I)@Ud for I in idx_list}

def contour_dP(model,kx,ky,n,idx_list,M=48):
    """Trapezoid rule on circle around E_n of radius half the nearest gap; resolvent products."""
    from compare_methods import ordered_set_partitions
    H0=model.jet(kx,ky);E=np.linalg.eigvalsh(H0);nb=E.shape[-1]
    others=np.delete(E,n,axis=-1);rad=0.5*np.min(np.abs(others-E[...,n,None]),axis=-1)
    jets={}
    def J(B):
        key=tuple(sorted(B))
        if key not in jets:jets[key]=model.jet(kx,ky,key)
        return jets[key]
    out={I:0 for I in idx_list}
    I_=np.eye(nb)
    for t in range(M):
        w=np.exp(2j*np.pi*t/M);z=E[...,n]+rad*w;dz=rad*w*(2j*np.pi/M)
        R=np.linalg.inv(z[...,None,None]*I_-H0)
        for I in idx_list:
            tot=0
            for blocks in ordered_set_partitions(I):
                prod=R
                for B in blocks:prod=prod@J(B)@R
                tot=tot+prod
            out[I]=out[I]+tot*(dz/(2j*np.pi))[...,None,None]
    return out

res={}
for name,mod in (('H1',s2_model(H1)),('H1_Chern',s2_model(dict(H1,m=1.0))),('rand3',random_model(3,10,2.5)),('rand4',random_model(4,11,2.5))):
    N=64;x,y=grid(N);idx=IDX1+IDX2+IDX3+[(0,0,0,1),(0,0,1,1)]
    t=time.perf_counter();_,dd,_=exact_dP(mod,x,y,0,idx);t0=time.perf_counter()-t
    t=time.perf_counter();rr=recursive_dP(mod,x,y,0,idx);t1=time.perf_counter()-t
    t=time.perf_counter();cc=contour_dP(mod,x,y,0,idx);t2=time.perf_counter()-t
    res[name]=dict(recursion_vs_divdiff=max(rel(rr[i],dd[i]) for i in idx),contour48_vs_divdiff=max(rel(cc[i],dd[i]) for i in idx),
                   t_divdiff=t0,t_recursion=t1,t_contour=t2)
    print(name,res[name])
json.dump(res,open('compare_exact_variants_results.json','w'),indent=1)
