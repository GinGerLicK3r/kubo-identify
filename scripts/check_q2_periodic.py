"""Independent pointwise verification of the learned 47 terms on periodic five-band crystals."""
import json
import os
from itertools import combinations_with_replacement, permutations
from pathlib import Path

import numpy as np
from q2_reference_compare import reference_y, upstream


VECTORS=np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,0],[1,0,-1],[0,1,1],[1,-1,1],[2,0,1]])
STEPS=(.04,.02,.01)
SEEDS=(354601,354602)


def adj(a):
    return a.conj().swapaxes(-2,-1)


def crystal(seed):
    rng=np.random.default_rng(seed)
    n=5
    onsite=np.diag(np.array([-3.3,-1.7,-.15,1.5,3.2])+rng.uniform(-.09,.09,size=n))
    T=rng.normal(size=(len(VECTORS),n,n))+1j*rng.normal(size=(len(VECTORS),n,n))
    # A small hopping bound guarantees all bands are isolated everywhere in the BZ.
    T*=rng.uniform(.022,.034,size=len(T))[:,None,None]/np.linalg.norm(T,ord=2,axis=(1,2))[:,None,None]
    lower=float(np.min(np.diff(np.diag(onsite)))-4*np.sum(np.linalg.norm(T,ord=2,axis=(1,2))))
    if lower<=0: raise ValueError("No uniform band isolation certificate")
    k=rng.uniform(-np.pi,np.pi,size=(3,3))
    return onsite,T,k,lower


def jet(onsite,T,k,axes=()):
    factor=np.prod(1j*VECTORS[:,list(axes)],axis=1)
    positive=np.einsum("pr,r,rab->pab",np.exp(1j*k@VECTORS.T),factor,T)
    return positive+adj(positive)+(0 if axes else onsite)


def microscopic(onsite,T,k):
    """Literal pair summands; the uniform line-integral vertex uses each harmonic's sinc."""
    e0,u0=np.linalg.eigh(jet(onsite,T,k))
    def side(q):
        e,u=np.linalg.eigh(jet(onsite,T,k+q))
        delta=e[:,None,:]-e0[:,:,None]
        delta[:,np.arange(5),np.arange(5)]=1.
        phase=np.exp(1j*(k+q/2)@VECTORS.T)
        def corr(weight):
            part=np.einsum("pr,ri,r,rab->piab",phase,1j*VECTORS,weight,T)
            m=adj(u0)[:,None]@(part+adj(part))@u[:,None]
            return (m[:,:,None]*m[:,None,:].conj()).imag/delta[:,None,None]**2
        return corr(np.sinc((VECTORS@q)/(2*np.pi)))-corr(np.ones(len(T)))
    def along(v):
        terms=[(side(h*v)+side(-h*v))/h**2 for h in STEPS]
        r0=(4*terms[1]-terms[0])/3
        r1=(4*terms[2]-terms[1])/3
        return (16*r1-r0)/15,r1
    dirs=np.eye(3)
    diag=[along(v) for v in dirs]
    values=np.empty((*diag[0][0].shape,3,3))
    coarse=np.empty_like(values)
    for h in range(3):
        values[...,h,h],coarse[...,h,h]=diag[h]
        for b in range(h+1,3):
            v,r=along(dirs[h]+dirs[b])
            values[...,b,h]=values[...,h,b]=(v-diag[h][0]-diag[b][0])/2
            coarse[...,b,h]=coarse[...,h,b]=(r-diag[h][1]-diag[b][1])/2
    return [a.transpose(0,3,4,1,2,5,6) for a in (values,coarse)]


def main():
    from q2_reference_compare import ROOT
    file=ROOT/"workflow/work/Q2_NAMED_SEARCH/search-01/frozen.json"
    learned=json.loads(file.read_text())
    if not json.loads(file.with_name("comparison.json").read_text())["full_spectral_match"]:
        raise ValueError("Recovered spectral law does not equal the catalog mapping")
    keys=[v for order in range(4) for v in combinations_with_replacement(range(3),order)]
    models=[crystal(seed) for seed in SEEDS]
    H={key:np.concatenate([jet(onsite,T,k,key) for onsite,T,k,_ in models]) for key in keys}
    e,u=np.linalg.eigh(H[()])
    upstream()
    from third_party.phu_phase5.runtime.geometry.multiband_jets import band_jets
    ctx=band_jets(H,e,u,3,3)
    pairs=list(permutations(range(5),2))
    _,axes,pred=reference_y(ctx,pairs=pairs,named_coefficients=learned["terms"])
    exact,coarse=[np.concatenate(v) for v in zip(*[microscopic(onsite,T,k) for onsite,T,k,_ in models])]
    def gather(a):
        return np.array([[a[:,nu,ga,i,j,h,k] for i,j,h,k in axes] for nu,ga in pairs])
    truth=gather(exact)
    residual=pred-truth
    info={"model_seeds":SEEDS,"points":[m[2].tolist() for m in models],
          "uniform_band_gap_lower_bounds":[m[3] for m in models],"q_steps":STEPS,
          "source":str(file),"models":2,"n_values":int(truth.size),"n_nonzero_coefficients":len(learned["terms"]),
          "tested":"pointwise, all 20 ordered pairs and 18 independent components, six BZ momenta across two crystals",
          "relative":float(np.linalg.norm(residual)/np.linalg.norm(truth)),
          "max_abs":float(np.max(abs(residual))),"max_abs_label":float(np.max(abs(truth))),
          "relative_final_extrapolation_change":float(np.linalg.norm(truth-gather(coarse))/np.linalg.norm(truth))}
    (Path(os.environ["QGEOM_OUTPUT_DIR"])/"periodic.json").write_text(json.dumps(info,indent=2))
    print(info)
    if info["relative"]>3e-7: raise RuntimeError("Periodic model pointwise validation failed")


if __name__=="__main__":
    main()
