"""Three-dimensional arbitrary-index finite-q discovery with explicit projector-jet ansatz.

The generating function is a Hermitian cubic Taylor Hamiltonian at each point.
Kubo labels use the two literal current vertices with rediagonalization at finite q.
Geometry candidates use ordered band projectors at q=0 and do not read Kubo labels.
"""
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import factorial
from pathlib import Path
import json
import os
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def indices(d,n):
    return [k for size in range(n+1) for k in combinations_with_replacement(range(d),size)]


def subsets(key):
    for mask in range(1<<len(key)):
        yield tuple(x for u,x in enumerate(key) if mask>>u&1),tuple(x for u,x in enumerate(key) if not mask>>u&1)


def adj(a):
    return a.conj().swapaxes(-2,-1)


def random_context(n,N,seed,d=3):
    rng=np.random.default_rng(seed)
    keys=indices(d,4)
    eye=np.broadcast_to(np.eye(n),(N,n,n))
    powers={():eye}
    u=dict(powers)
    K={}
    for k in keys[1:]:
        raw=rng.normal(size=eye.shape)+1j*rng.normal(size=eye.shape)
        K[k]=(raw-adj(raw))/(np.sqrt(6*n)*np.prod([factorial(k.count(i)) for i in range(d)]))
    for m in range(1,5):
        nxt={}
        for k in keys:
            # Coefficients in a Taylor polynomial, hence no Leibniz multiplicities here.
            pieces=[powers[a]@K[b] for a,b in set(subsets(k)) if a in powers and b in K]
            if pieces:
                nxt[k]=sum(pieces)
                u[k]=u.get(k,0)+nxt[k]/factorial(m)
        powers=nxt
    P=[{k:sum(u[a][...,:,b,None]*u[c][...,None,:,b].conj() for a,c in set(subsets(k)))*
            np.prod([factorial(k.count(i)) for i in range(d)]) for k in keys} for b in range(n)]
    base=rng.normal(size=(N,1))
    e=np.concatenate((base,base+np.cumsum(rng.uniform(.65,2.2,size=(N,n-1)),axis=1)),axis=1)
    eps=[{k:e[:,b] if not k else rng.normal(scale=.55,size=N) for k in keys} for b in range(n)]
    H={k:sum(eb[a][:,None,None]*pb[c] for eb,pb in zip(eps,P) for a,c in subsets(k)) for k in keys}
    return dict(P=P,eps=eps,H=H,dimension=d,bands=n,order=3,energies=e,vectors=eye)


def literal_labels(ctx,steps=(.04,.02,.01)):
    """Second-order Hall correction, all point/pair/tensor indices, no jet-response formula."""
    d,n=ctx["dimension"],ctx["bands"]
    H,e,u=ctx["H"],ctx["energies"],ctx["vectors"]
    I=adj(u)[:,None]
    def along(direction):
        nz=np.flatnonzero(direction)
        def contract(k,m):
            return sum(H[tuple(sorted(k+axes))] for axes in product(nz,repeat=m))
        hs=[contract((),m)/factorial(m) for m in range(4)]
        js=[np.stack([contract((i,),m)/factorial(m) for i in range(d)],axis=1) for m in range(3)]
        def one(q):
            eq,uq=np.linalg.eigh(sum(h*q**m for m,h in enumerate(hs)))
            delta=eq[:,None,:]-e[:,:,None]
            delta[:,np.arange(n),np.arange(n)]=1
            def numerator(conserved):
                # Integral over t in [0,1] of t^m versus midpoint t=1/2.
                j=sum(x*q**m*(1/(m+1) if conserved else .5**m) for m,x in enumerate(js))
                mtx=I@j@uq[:,None]
                return (mtx[:,:,None]*mtx[:,None,:].conj()).imag
            return (numerator(True)-numerator(False))/delta[:,None,None]**2
        v=[(one(h)+one(-h))/h**2 for h in steps]
        r0=(4*v[1]-v[0])/3
        r1=(4*v[2]-v[1])/3
        return (16*r1-r0)/15
    unit=np.eye(d,dtype=int)
    diag=[along(a) for a in unit]
    Y=np.empty((*diag[0].shape,d,d))
    for h in range(d):
        Y[...,h,h]=diag[h]
        for k in range(h+1,d):
            Y[...,h,k]=Y[...,k,h]=(along(unit[h]+unit[k])-diag[h]-diag[k])/2
    return Y.transpose(0,3,4,1,2,5,6)


def init_library(ctx):
    e=ctx["energies"]
    u=ctx["vectors"]
    p=ctx["P"]
    keys=indices(ctx["dimension"],3)
    return dict(e=e,idx={k:a for a,k in enumerate(keys)},keys=keys,
        proj=np.stack([np.stack([adj(u)@b[k]@u for b in p],axis=1) for k in keys]),
        eps=np.stack([np.stack([b[k] for b in ctx["eps"]],axis=-1) for k in keys]))


# p=1 if the derivative on i falls on an energy; r counts q-derivatives on energy.
ORBITS=[(p,r) for p in range(2) for r in range(3) if p+r<3]
ROLES=["all","nu","ga","spectators"]
DENOMS=["one","gap","gap2","spectator"]
TERMS=[(p,r,role,den) for role in ROLES for den in DENOMS for p,r in ORBITS
       if den!="spectator" or role=="spectators"]


def dictionary(lib,rows,terms):
    a,n,g,i,j,h,k=rows.T
    nb=lib["e"].shape[1]
    d=max(max(ax,default=-1) for ax in lib["keys"])+1
    which=np.arange(nb)[None,:]
    nu=n[:,None]; ga=g[:,None]; sid=a[:,None]
    spectator=(which!=nu)&(which!=ga)
    gap=lib["e"][a,g]-lib["e"][a,n]
    gap_n=lib["e"][a]-lib["e"][a,n,None]
    one=np.ones_like(gap_n)
    safe=np.where(spectator,gap_n,1)
    # Look up symmetric multiindices without a Python loop over observation rows.
    tables={0:np.array(lib["idx"][()])}
    for width in range(1,4):
        tables[width]=np.array([lib["idx"][tuple(sorted(ax))] for ax in product(range(d),repeat=width)]).reshape((d,)*width)
    def key(axes):
        return tables[len(axes)][tuple(axes)] if axes else np.zeros(len(a),dtype=int)
    contracted={}
    needs={(p,r) for p,r,_,_ in terms}
    for left,right,sign in [(i,j,1),(j,i,-1)]:
        dj=lib["proj"][key([right]),a,n,g,n]
        for mask in range(7):
            p,r=(mask&1),((mask>>1)&1)+((mask>>2)&1)
            if (p,r) not in needs: continue
            axes=[left,h,k]
            de=key([x for l,x in enumerate(axes) if mask>>l&1])
            dp=key([x for l,x in enumerate(axes) if not(mask>>l&1)])
            entry=lib["proj"][dp[:,None],sid,which,nu,ga]
            eb=lib["eps"][de,a,:]
            prod=sign*eb*(entry*dj[:,None]).imag
            contracted[p,r]=contracted.get((p,r),0)+prod
    weights={("all","one"):one,("nu","one"):(which==nu),("ga","one"):(which==ga),
             ("spectators","one"):spectator}
    for role in ROLES:
        for den,powr in [("gap",1),("gap2",2)]:
            weights[role,den]=weights[role,"one"]/gap[:,None]**powr
    weights["spectators","spectator"]=spectator/safe
    return np.column_stack([np.sum(contracted[p,r]*weights[role,den],axis=1) for p,r,role,den in terms])


def predict(ctx,nu,ga,i,j,h,k,model):
    N=len(ctx["energies"])
    rows=np.column_stack((np.arange(N),*[np.broadcast_to(x,(N,)) for x in (nu,ga,i,j,h,k)]))
    terms=[tuple(t["feature"]) for t in model["terms"]]
    return dictionary(init_library(ctx),rows,terms)@np.array([t["weight"] for t in model["terms"]])


def allrows(ctx):
    N,n=ctx["energies"].shape
    d=ctx["dimension"]
    return np.array([(a,b,c,i,j,h,k) for a,b,c,i,j,h,k in product(range(N),range(n),range(n),*([range(d)]*4))
                     if b!=c and i<j and h<=k],dtype=int)


def reference_errors(ctx,y):
    from third_party.phu_phase5.runtime import correction as cr
    small={**ctx,"P":[{k:x[:2] for k,x in b.items()} for b in ctx["P"]],
           "eps":[{k:x[:2] for k,x in b.items()} for b in ctx["eps"]],
           "H":{k:x[:2] for k,x in ctx["H"].items()},"energies":ctx["energies"][:2]}
    ga=ctx["bands"]-1
    ref=cr.pair_coefficients(small,0,ga,"difference",2)[2]
    est=np.stack([y[:2,0,ga,:,:,h,k] for h,k in combinations_with_replacement(range(3),2)],axis=-1)
    return float(np.linalg.norm(est-ref)/np.linalg.norm(ref))


def main():
    out=Path(os.environ["QGEOM_OUTPUT_DIR"])
    rng=np.random.default_rng(137119)
    xs,ys=[],[]
    for n in (4,5):
        ctx=random_context(n,6,4917350+n)
        labels=literal_labels(ctx)
        rows=allrows(ctx)
        rows=rows[rng.choice(len(rows),size=500,replace=False)]
        xs.append(dictionary(init_library(ctx),rows,TERMS))
        ys.append(labels[tuple(rows.T)])
    X,y=np.vstack(xs),np.concatenate(ys)
    # Remove vanishing and dependent columns in declared precedence order (band sums first).
    scales=np.linalg.norm(X,axis=0)
    basis=[]
    keep=[]
    for j,s in enumerate(scales):
        if s<1e-10: continue
        u=X[:,j]/s
        if basis:
            q=np.column_stack(basis)
            for _ in range(2):
                u-=q@(q.T@u)
        norm=np.linalg.norm(u)
        if norm>1e-9:
            basis.append(u/norm); keep.append(j)
    A=X[:,keep]/scales[keep]
    a=np.linalg.lstsq(A,y,rcond=1e-10)[0]
    active=np.array(keep)[abs(a)>1e-7*max(abs(a))]
    w=np.linalg.lstsq(X[:,active],y,rcond=1e-11)[0]
    # Tight coefficient rounding is frozen before held-out sets are created.
    terms=[]
    for j,b in zip(active,w):
        rat=Fraction(float(b)).limit_denominator(480)
        weight=float(rat) if abs(float(rat)-b)<1e-8 else float(b)
        terms.append(dict(feature=list(TERMS[j]),weight=weight,fit=float(b)))
    model=dict(terms=terms,raw=len(TERMS),rank=len(keep),train_rows=len(y))
    (out/"frozen.json").write_text(json.dumps(model,indent=2))
    scores={}
    for n in (4,5,6):
        ctx=random_context(n,4,859304+n)
        rows=allrows(ctx)
        labels=literal_labels(ctx)
        ref=labels[tuple(rows.T)]
        est=dictionary(init_library(ctx),rows,[tuple(t["feature"]) for t in terms])@np.array([t["weight"] for t in terms])
        scores[n]=dict(rows=len(rows),relative=float(np.linalg.norm(ref-est)/np.linalg.norm(ref)),
                       maxabs=float(np.max(abs(ref-est))),finite_q_vs_series=reference_errors(ctx,labels))
        if n==5:
            from q2_reference_compare import reference_y
            pairs,components,reference=reference_y(ctx,[(0,1),(2,4)])
            compare_rows=np.array([(a,b,c,i,j,h,k) for b,c in pairs for i,j,h,k in components for a in range(len(ctx["energies"]))])
            other=dictionary(init_library(ctx),compare_rows,[tuple(t["feature"]) for t in terms])@np.array([t["weight"] for t in terms])
            scores[n]["comparison47"] = dict(points=len(ctx["energies"]),pairs=pairs,components=len(components),
                 relative=float(np.linalg.norm(other-reference.ravel())/np.linalg.norm(reference)),
                 maxabs=float(np.max(abs(other-reference.ravel()))))
    (out/"scores.json").write_text(json.dumps(scores,indent=2))
    print(model,scores)
    if max(r["finite_q_vs_series"] for r in scores.values())>3e-7:
        raise RuntimeError("Finite-q and independent jet labels disagree")


if __name__=="__main__":
    main()
