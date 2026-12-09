"""Three-band Y^(01)_{xy,xx}: blind spectral dictionary crossed with all catalog objects.

Cartesian-product least squares: regress Kubo labels on the independent energy span,
then fit each resulting coefficient across geometries in its tensor-index sector.
Only training rows choose bases and support. Validation checks rational simplification.
"""
from fractions import Fraction
import json
import os
from pathlib import Path

import numpy as np
from q2_raw_component_data import geometry_jets, geometry_context, spectrum_jets, label_matrix, verify_reference
from q2_raw_component_geometry import geometry_groups

OUT = Path(os.environ["QGEOM_OUTPUT_DIR"])
BANDS = ("n", "g", "m")
SLOTS = ("xxxy", "xxy", "xxx", "xy", "xx")
NG, NV, NT = 240, 32, 48
NS = 320


def spectral_library(eps):
    e = [band[()] for band in eps]
    gaps = [(f"({BANDS[j]}-{BANDS[i]})", e[j]-e[i]) for i,j in ((0,1),(0,2),(1,2))]
    result = []
    def add(group, name, x):
        result.append((group, name, x))
    add("xxxy","1",np.ones_like(e[0]))
    for p,x in gaps:
        for q,y in gaps:
            if p != q:
                add("xxxy",p+"/"+q,x/y)
                add("xxxy",f"({p}/{q})^2",(x/y)**2)
    for axes,group in [((0,),"xxy"),((1,),"xxx"),((0,0),"xy"),((0,1),"xx")]:
        derivative="d"+"".join("xy"[a] for a in axes)
        for band,b in enumerate(BANDS):
            for q,gap in gaps:
                a=eps[band][axes]/gap
                add(group,f"{derivative}{b}/{q}",a)
        # Include numerator-difference times jet / squared gap as competitors.
        for band,b in enumerate(BANDS):
            for q,gap in gaps:
                for p,w in gaps:
                    if q!=p:
                        add(group,f"{derivative}{b}*{p}/{q}^2",eps[band][axes]*w/gap**2)
    for axes,group in [((0,0),"xy"),((0,1),"xx")]:
        for a,ba in enumerate(BANDS):
            for b,bb in enumerate(BANDS):
                if axes[0]==axes[1] and b<a: continue
                x=eps[a][(axes[0],)]*eps[b][(axes[1],)]
                for j,(q,gap) in enumerate(gaps):
                    for r,h in gaps[j:]:
                        add(group,f"d{'xy'[axes[0]]}{ba}*d{'xy'[axes[1]]}{bb}/({q}*{r})",x/(gap*h))
    return result


def independent(a):
    """Ordered, twice-reorthogonalized Gram-Schmidt on unit columns; keep named-object order."""
    norms=np.linalg.norm(a,axis=0)
    q=np.empty((len(a),min(a.shape)),order="F")
    selected=[]
    for j,norm in enumerate(norms):
        if norm<=1e-11*max(1,norms.max()): continue
        u=a[:,j]/norm
        basis=q[:,:len(selected)]
        for _ in range(2): u=u-basis@(basis.T@u)
        size=np.linalg.norm(u)
        if size>1e-9:
            q[:,len(selected)]=u/size
            selected.append(j)
            if len(selected)==len(a): break
    return selected


def err(pred,y):
    return dict(relative_l2=float(np.linalg.norm(pred-y)/np.linalg.norm(y)),
                max_abs=float(np.max(abs(pred-y))))


def dump(name,obj):
    (OUT/name).write_text(json.dumps(obj,indent=2,ensure_ascii=False),encoding="utf-8")


def main():
    # Same geometry rows for every spectrum. Test and validation have disjoint projector and energy draws.
    P=geometry_jets(NG+NV+NT,250301)
    ep=spectrum_jets(NS,250302,gap_range=(.5,2.5))
    verify_reference(P,ep)
    groups=geometry_groups(geometry_context(P))
    print("geometry census",[(k,len(v[0])) for k,v in groups.items()],flush=True)
    # Slice the geometry jets before constructing labels, keeping each test sealed.
    def subset(lo,hi):
        return [{a:v[lo:hi] for a,v in band.items()} for band in P]
    y=label_matrix(subset(0,NG),ep)
    cols=spectral_library(ep)
    E=np.column_stack([c[2] for c in cols])
    energy_basis=independent(E)
    z=E[:,energy_basis]
    coeff=np.linalg.lstsq(z,y.T,rcond=1e-12)[0].T
    energy_projection=err(coeff@z.T,y)
    print("energy",len(cols),len(energy_basis),energy_projection,flush=True)
    terms=[]
    audit={}
    for group in SLOTS:
        names,geom=groups[group]
        ids=[(k,j) for k,j in enumerate(energy_basis) if cols[j][0]==group]
        G=geom[:NG]
        keep=independent(G)
        audit[group]=dict(listed=len(names),rank=len(keep),energy_functions=len(ids))
        if len(keep)>=NG: raise RuntimeError("Underdetermined geometry basis "+group)
        X=G[:,keep]
        rms=np.linalg.norm(X,axis=0)
        scaled=X/rms
        weights=np.linalg.lstsq(scaled,coeff[:,[k for k,j in ids]],rcond=1e-11)[0]
        # Use common signal scale: the true coefficient for an entire competing energy law may vanish.
        cutoff=1e-8*np.max(np.abs(weights))
        for pos,(k,j) in enumerate(ids):
            active=np.flatnonzero(abs(weights[:,pos])>cutoff)
            if not len(active): continue
            fit=np.linalg.lstsq(scaled[:,active],coeff[:,k],rcond=1e-11)[0]/rms[active]
            for i,w in zip(active,fit):
                h=keep[i]
                terms.append(dict(group=group,geom=int(h),name=names[h],energy=int(j),factor=cols[j][1],
                                  weight=float(w),fraction=str(Fraction(float(w)).limit_denominator(4000))))
    dump("frozen.json",dict(terms=terms,geometry_audit=audit,energy_rank=len(energy_basis),
                            energy_listed=len(cols),energy_projection=energy_projection))
    def predict(spectrum,lo,hi,rational):
        energy=spectral_library(spectrum)
        pred=np.zeros((hi-lo,len(energy[0][2])))
        for t in terms:
            w=float(Fraction(t["fraction"])) if rational else t["weight"]
            pred+=w*groups[t["group"]][1][lo:hi,t["geom"],None]*energy[t["energy"]][2][None,:]
        return pred
    ve=spectrum_jets(48,250303,gap_range=(.4,2.8))
    yv=label_matrix(subset(NG,NG+NV),ve)
    vv=err(predict(ve,NG,NG+NV,False),yv)
    vr=err(predict(ve,NG,NG+NV,True),yv)
    rational=vr["relative_l2"]<=max(1e-10,1.01*vv["relative_l2"])
    te=spectrum_jets(64,250304,gap_range=(.32,3.1))
    yt=label_matrix(subset(NG+NV,NG+NV+NT),te)
    scores=dict(train=err(predict(ep,0,NG,rational),y),validation_float=vv,
                validation_rational=vr,use_rational=rational,
                held_out=err(predict(te,NG+NV,NG+NV+NT,rational),yt),terms=len(terms),
                test_rows=int(yt.size),train_rows=int(y.size))
    dump("scores.json",scores)
    lines=["# Three-band component Y_xy,xx for the ordered pair n to g",
           "", "n, g, m denote bands 0, 1, 2. Products of the following energy factors and geometry sums give the pair integrand. x and y are momentum derivatives.", ""]
    for j in sorted({t["energy"] for t in terms}):
        part=[t for t in terms if t["energy"]==j]
        lines.append("## "+part[0]["factor"])
        lines.append("")
        lines.extend("- "+(t["fraction"] if rational else format(t["weight"],".12g"))+" times "+t["name"] for t in part)
        lines.append("")
    (OUT/"formula.md").write_text("\n".join(lines),encoding="utf-8")
    print(audit,scores,flush=True)

if __name__=="__main__": main()
