"""Refit all 655 independent Phase-5 candidates, using microscopic energy perturbations.

Four independent tangent directions polarize the multilinear tensor, and a random
five-band unitary jet at each sample supplies all the geometry. All energies (and
their local slopes/Hessians) may be perturbed while keeping eigengeometry fixed.
The supplied 12 spectral blocks are deliberately reused to make column-by-column
comparison meaningful. f_fit.json is first read after coefficients are frozen.
"""
import itertools
import os
import json
import sys
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.linalg import lstsq

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from third_party.phu_phase5 import SNAPSHOT as REF, STUDY as PH
from third_party.phu_phase5.runtime import named_columns as nc

OUT=Path(os.environ["QGEOM_OUTPUT_DIR"])
BLOCKS=json.loads((PH/"phase5/f_library_frozen.json").read_text())["blocks"]
LET="ijhk"
GROUP=[("ijhk",1),("jihk",-1),("ijkh",1),("jikh",-1)]
META=[(None,None),("mu",None),("ga","h"),("ga","i"),("mu","h"),("mu","i"),("nu","h"),("nu","i"),("ga","hi"),("ga","hk"),("nu","hi"),("nu","hk")]
B={"nu":0,"ga":1,"mu":2}


def pjets(count,seed,n=5):
    """Square-free Taylor coefficients (four independent polarizing directions)."""
    rng=np.random.default_rng(seed)
    sh=(count,n,n)
    K={}
    for m in range(1,16):
        z=rng.normal(size=sh)+1j*rng.normal(size=sh)
        K[m]=(z-z.conj().swapaxes(-1,-2))/np.sqrt(4*n)
    eye=np.broadcast_to(np.eye(n),sh)
    power={0:eye}; U={0:eye}
    for k,fac in enumerate((1,2,6,24)):
        new={}
        for a,A in power.items():
            for b,M in K.items():
                if a&b: continue
                m=a|b
                if m in new: new[m]+=A@M
                else: new[m]=A@M
        for m,M in new.items(): U[m]=U.get(m,0)+M/fac
        power=new
    P={}
    for m in range(16):
        for n0 in range(n):
            P[n0,m]=sum(U[a][:,:,n0,None]*U[m^a][:,None,:,n0].conj()
                        for a in range(16) if a&m==a)
    return P


def microscopic(P,b):
    """Independent polarized current pair for energies eps^b(k), gap=1."""
    def h(mask,i,j):
        return sum(energy*P[band,mask^a][:,i,j] for (band,a),energy in b.items() if a&mask==a)
    return (h(13,0,1)*h(2,1,0)+h(1,0,1)*h(14,1,0)).imag/12


def geometries(P,block_id):
    role,der= META[block_id]
    fixed=("nu","ga","mu") if role=="mu" else ("nu","ga")
    letters=tuple(c for c in LET if c not in (der or ""))
    cols=nc.columns(fixed,letters,5,2-(role=="mu"))[0]
    raw={c.display():c for c in cols}
    names=BLOCKS[block_id]["kept_columns"]
    cols=[raw[n] for n in names]
    permutations=[(dict(zip(LET,p)),sgn) for p,sgn in GROUP
                  if sorted(p[LET.index(x)] for x in (der or ""))==sorted(der or "")]
    free=sorted(set(range(5))-{B[b] for b in fixed})
    trace_cache={}
    # Reduce matrix traces using exact rank-one zeroth-order projectors P_b(0)=|b><b|.
    def trace(factors):
        if not factors: return 5.
        key=min(factors[k:]+factors[:k] for k in range(len(factors)))
        if key in trace_cache: return trace_cache[key]
        cuts=[k for k,(_,m) in enumerate(key) if not m]
        if cuts:
            z=1
            for k,start in enumerate(cuts):
                end=cuts[(k+1)%len(cuts)]
                left=key[start][0];right=key[end][0]
                middle=key[start+1:end] if start<end else key[start+1:]+key[:end]
                if not middle: z=z*(left==right)
                elif len(middle)==1: z=z*P[middle[0]][:,left,right]
                else:
                    v=P[middle[0]][:,left:left+1,:]
                    for atom in middle[1:-1]: v=v@P[atom]
                    z=z*(v@P[middle[-1]][:,:,right:right+1])[:,0,0]
        else:
            M=P[key[0]]
            for a in key[1:]: M=M@P[a]
            z=np.trace(M,axis1=1,axis2=2)
        trace_cache[key]=z
        return z
    def proj(z,part):
        return np.imag(z) if part=="im" else np.real(z) if part=="re" else z
    def evalcol(col):
        avg=0.
        for perm,sign in permutations:
            lookup={c:1<<LET.index(perm[c]) for c in LET}
            for choice in itertools.permutations(free,len(col.summed)):
                bands=dict(B,**dict(zip(col.summed,choice)))
                value=0.
                for coeff,factors in col.terms:
                    v=coeff
                    for part,expr in factors:
                        z=sum(a*trace(tuple((bands[s],sum(lookup[i] for i in inds)) for s,inds in w if s!="I"))
                              for a,w in expr)
                        v=v*proj(z,part)
                    value+=v
                avg+=sign*proj(value,col.part)
        return np.broadcast_to(avg/len(permutations),(len(P[0,0]),))
    return np.column_stack([evalcol(c) for c in cols])


def blocktarget(P,k):
    spec={(b,0):v for b,v in enumerate([-.4,.6,1.42,2.32,4.08])}
    base=microscopic(P,spec)
    if k==0:
        return base-sum((spec[b,0]-spec[0,0])*(microscopic(P,{**spec,(b,0):spec[b,0]+.25})-base)/.25 for b in (2,3,4))
    role,axis=META[k]
    b=B[role]
    if not axis:return (microscopic(P,{**spec,(b,0):spec[b,0]+.25})-base)/.25
    mask=sum(1<<LET.index(i) for i in axis)
    return (microscopic(P,{**spec,(b,mask):.25})-base)/.25


def run():
    cache=ROOT/"workflow/work/Q2_NAMED_FULL/block_cache"
    cache.mkdir(exist_ok=True,parents=True)
    records=[]
    # Largest block last to retain checkpoints on a time-limited run.
    for k in sorted(range(len(BLOCKS)),key=lambda i:len(BLOCKS[i]["kept"])):
        fname=cache/f"block_{k:02d}.json"
        if fname.exists():
            records.append(json.loads(fname.read_text())); continue
        ncand=len(BLOCKS[k]["kept"])
        ntrain=max(ncand+26,40);ntest=14
        P=pjets(ntrain+ntest,306620+k)
        X=geometries(P,k); y=blocktarget(P,k)
        x=X[:ntrain]; norm=np.linalg.norm(x,axis=0); norm[norm==0]=1.
        coeff,_,rank,_=lstsq(x/norm,y[:ntrain],cond=1e-11,lapack_driver="gelsy")
        support=np.flatnonzero(abs(coeff)>1e-9*max(1e-12,np.linalg.norm(y[:ntrain])))
        fr=[]
        if len(support):
            w=np.linalg.lstsq(x[:,support],y[:ntrain],rcond=1e-12)[0]
            fr=[str(Fraction(float(v)).limit_denominator(4000)) for v in w]
        pred=X[ntrain:,support]@np.array([float(Fraction(s)) for s in fr])
        res=np.linalg.norm(pred-y[ntrain:])/max(np.linalg.norm(y[ntrain:]),1e-12)
        row=dict(block=k,rank=int(rank),candidates=ncand,ntrain=ntrain,ntest=ntest,max_abs=float(np.max(abs(pred-y[ntrain:]))),
                 relative=float(res),terms={str(j):v for j,v in zip(support,fr)})
        fname.write_text(json.dumps(row,indent=2));records.append(row)
        print(k,ncand,rank,len(support),row["max_abs"],flush=True)
    records.sort(key=lambda r:r["block"])
    terms={};offset=0
    for record in records:
        terms.update({str(offset+int(key)):v for key,v in record["terms"].items()})
        offset+=record["candidates"]
    (OUT/"frozen_named.json").write_text(json.dumps(dict(blocks=records,terms=terms),indent=2))
    original=json.loads((PH/"phase5/results/f_fit.json").read_text())["least_squares"]["terms"]
    ref={str(t["index"]):t["fraction"] for t in original}
    result=dict(all47_exact=terms==ref,fit_nonzero=len(terms),reference_nonzero=len(ref),agreement=sum(ref.get(k)==v for k,v in terms.items()),
                ranks=[r["rank"] for r in records],max_abs=max(r["max_abs"] for r in records))
    (OUT/"comparison.json").write_text(json.dumps(result,indent=2));print(result,flush=True)

if __name__=="__main__":run()
