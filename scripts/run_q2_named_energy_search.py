"""Blind spectral-law selection and five-band support recovery in a fixed named dictionary.

The supplied geometric dictionary identifies tensor slots and band roles. For a
numerical spectrum, probe the response to perturbations of each energy jet.
For each sensitivity test 31 candidate scalar denominators against fresh Kubo
data; every denominator can carry any affine function of the five raw energies.
Fit projected geometry on fresh models only after freezing the spectral laws.
"""
from fractions import Fraction
import json
import numpy as np
from scipy.linalg import lstsq
from run_q2_named_full import OUT, PH, LET, META, BLOCKS, B, pjets, geometries


def spectra(n,seed):
    rng=np.random.default_rng(seed)
    e0=rng.uniform(-.9,.9,(1,n))
    return np.vstack((e0,e0+np.cumsum(rng.uniform(.35,2.7,(4,n)),axis=0)))


def target(P,e,jets):
    # Polarized microscopic q^2 pair label. Zero-mode projectors fix the local eigenframe.
    def h(s,i,j):
        a=sum(np.outer(P[b,s][:,i,j],e[b]) for b in range(5))
        for (b,k),v in jets.items():
            if k&s==k:
                a+=np.outer(P[b,s^k][:,i,j],v)
        return a
    return (h(13,0,1)*h(2,1,0)+h(1,0,1)*h(14,1,0)).imag/(12*(e[1]-e[0])**2)


def candidates(e):
    d=[("1",np.ones(e.shape[1]))]
    raw=[(f"E{b}",e[b]) for b in range(5)]
    gaps=[(f"(E{b}-E{a})",e[b]-e[a]) for a in range(5) for b in range(a+1,5)]
    for name,v in raw+gaps:
        d.extend(((name,v),(name+"^2",v**2)))
    num=np.vstack((np.ones(e.shape[1]),e[0],e[1:]-e[0])).T
    return {name:num/v[:,None] for name,v in d}


def dy(P,e,base,key):
    if key=="base": return base
    band,letters=key
    mask=sum(1<<LET.index(c) for c in letters)
    # Finite nonzero probes of actual energy derivatives of the local Hamiltonian.
    v=np.linspace(.4,.9,e.shape[1])
    return (target(P,e,{(band,mask):v})-base)/v


def rel(a,b):return np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-13)


def search():
    p=pjets(19,4306001)
    et,ev=spectra(60,4306002),spectra(56,4306003)
    bt,bv=target(p,et,{}),target(p,ev,{})
    t,v=candidates(et),candidates(ev)
    pinv={n:np.linalg.pinv(x) for n,x in t.items()}
    laws={}
    # Include all five bands, all four directional slopes and all six mixed
    # Hessian slots; missing terms therefore can be detected independently.
    axes=tuple(LET)+tuple(LET[i]+LET[j] for i in range(4) for j in range(i+1,4))
    for key in ["base"]+[(b,axis) for b in range(5) for axis in axes]:
        yt,yv=dy(p,et,bt,key),dy(p,ev,bv,key)
        if max(np.max(abs(yt)),np.max(abs(yv)))<1e-11:
            laws[key]=dict(den=None,active=[]);continue
        scores=[]
        for den,z in t.items():
            w=pinv[den]@yt.T
            val=rel(v[den]@w,yv.T)
            active=list(np.flatnonzero(np.linalg.norm(w,axis=1)>1e-9*np.linalg.norm(w)))
            scores.append((val,den,active))
        best=min(s[0] for s in scores)
        # Within numerical tolerance prefer fewer nonzero numerator terms, then simpler denominator.
        val,den,active=min((s for s in scores if s[0]<=best+1e-10),
                           key=lambda s:(len(s[2]),len(s[1]),s[0]))
        laws[key]=dict(den=den,active=[int(x) for x in active],validation=float(val))
    return laws


def closure(laws):
    # Independent spectra, simultaneous random first/second derivatives. Checks for missed
    # derivative products and nonadditivity via the complete microscopic label.
    p=pjets(11,4306041)
    e=spectra(48,4306042); ez=spectra(51,4306043)
    b=target(p,e,{})
    xe,xz=candidates(e),candidates(ez)
    rng=np.random.default_rng(4306044)
    jets={}
    pred=np.zeros((11,51))
    for key,law in laws.items():
        if key!="base":
            band,letters=key
            mask=sum(1<<LET.index(c) for c in letters)
            jets[(band,mask)]=rng.normal(size=51)
        if not law["active"]:continue
        den=law["den"];active=law["active"]
        w=np.linalg.lstsq(xe[den][:,active],dy(p,e,b,key).T,rcond=None)[0]
        contribution=(xz[den][:,active]@w).T
        pred+=contribution if key=="base" else contribution*jets[(band,mask)]
    y=target(p,ez,jets)
    return dict(rel=float(rel(pred,y)),max_abs=float(np.max(abs(pred-y))))


def main():
    laws=search()
    (OUT/"spectral_freeze.json").write_text(json.dumps({str(k):v for k,v in laws.items()},indent=2))
    audit=closure(laws)
    print("spectral closure",audit,flush=True)
    num_names=["1","E0","E1-E0","E2-E0","E3-E0","E4-E0"]
    records=[]; allterms={}
    offset=0
    for k,(role,axis) in enumerate(META):
        key="base" if axis is None else (B[role],"".join(sorted(axis,key=LET.index)))
        law=laws[key]
        # The first two dictionary blocks distinguish the external gap and one freely permutable spectator.
        column=(2 if k==0 else 3) if axis is None else 0
        if column not in law["active"]:
            raise ValueError(f"Data selected a different spectral support: {key} {law}")
        n=len(BLOCKS[k]["kept"]); ntrain=max(45,n+28); nt=16
        p=pjets(ntrain+nt,4306100+k)
        e=spectra(23,4306150+k)
        xE=candidates(e)[law["den"]][:,law["active"]]
        y=np.linalg.lstsq(xE,dy(p,e,target(p,e,{}),key).T,rcond=None)[0][law["active"].index(column)]
        X=geometries(p,k); x=X[:ntrain]
        norms=np.linalg.norm(x,axis=0)
        scaled=x/norms
        w,_,rank,_=lstsq(scaled,y[:ntrain],cond=1e-11,lapack_driver="gelsy")
        support=np.flatnonzero(abs(w)>1e-9*max(1e-12,np.linalg.norm(y[:ntrain])))
        weights=np.linalg.lstsq(x[:,support],y[:ntrain],rcond=1e-12)[0]
        fractions=[str(Fraction(float(v)).limit_denominator(4000)) for v in weights]
        frozen=np.array([float(Fraction(f)) for f in fractions])
        test_err=X[ntrain:,support]@frozen-y[ntrain:]
        records.append(dict(block=k,role=role,axis=axis,energy=f"{num_names[column]}/{law['den']}",rank=int(rank),
                     size=n,nonzero=len(support),max_abs=float(abs(test_err).max()),sse=float(test_err@test_err),target_ss=float(y[ntrain:]@y[ntrain:])))
        allterms.update({str(offset+int(j)):v for j,v in zip(support,fractions)});offset+=n
        print(k,n,rank,len(support),flush=True)
    (OUT/"frozen.json").write_text(json.dumps(dict(blocks=records,terms=allterms),indent=2))
    ref={str(t["index"]):t["fraction"] for t in json.loads((PH/"phase5/results/f_fit.json").read_text())["least_squares"]["terms"]}
    expected_den="(E1-E0)"
    expected_num=dict(base=[2,3,4,5])
    # Reference comparisons are post-freeze. Zero expected Hessians: any spectator, or derivative ij.
    def expected(key):
        if key=="base":return [2,3,4,5]
        band,axis=key
        if len(axis)==2 and (band>=2 or axis=="ij"):return []
        return [0]
    law_match=all(v["active"]==expected(k) and (not v["active"] or v["den"]==expected_den) for k,v in laws.items())
    result=dict(spectral_probes=len(laws),nonzero_probe_groups=sum(bool(v["active"]) for v in laws.values()),
                full_spectral_match=law_match,energy_closure=audit,nonzero=len(allterms),
                exact_named_fractions=sum(ref.get(k)==v for k,v in allterms.items()),all_named_equal=allterms==ref,
                fresh_geometry_block_rel=float(np.sqrt(sum(r["sse"] for r in records)/sum(r["target_ss"] for r in records))),
                fresh_geometry_block_max_abs=max(r["max_abs"] for r in records))
    (OUT/"comparison.json").write_text(json.dumps(result,indent=2));print(result)

if __name__=="__main__":main()
