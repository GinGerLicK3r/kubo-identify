"""Post-freeze evaluation of the colleague's original 47 Phase 5 named terms.

Construct only the 47 raw named C2 objects in the fitted file. The signed
sum over the four (ij,hk) permutations makes the traditional stabilizer
projection redundant when evaluating an entire block; retain its overall
1/|stabilizer| multiplicity. No fitted coefficient is re-estimated here.
"""
import ast
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations
import json
from pathlib import Path
import re
import sys
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from third_party.phu_phase5 import SNAPSHOT as BRANCH, STUDY
PHASE = STUDY/"phase5"
SYMBOL = dict(zip("νγμστ",("nu","ga","mu","s1","s2")))
PERMS = [((0,1,2,3),1),((1,0,2,3),-1),((0,1,3,2),1),((1,0,3,2),-1)]


def upstream():
    from third_party.phu_phase5.runtime import census_tools as ct
    from third_party.phu_phase5.runtime.geometry import multistate_invariants as mi, dipole_loops as dl
    return ct,mi,dl


def raw_col(name, fixed, ct, mi, dl):
    ref=name
    summed=()
    if name.startswith("Σ_"):
        prefix, name=name.split(" ",1)
        summed=tuple(SYMBOL[c] for c in re.search(r"Σ_\{(.*?)∉",prefix)[1] if c!=",")
    part="re"
    for prefix,projection in (("Re[","re"),("Im[","im")):
        if name.startswith(prefix):
            name=name[len(prefix):-1]
            part=projection
            break
    if "Tr[" in name:
        outside,_,body=name.partition("Tr[")
        factors=re.findall(r"(?:∂_([ijhk]) )?e\^\{(\w)(\w)\}_([ijhk])",body)
        bands=[SYMBOL[a] for _,a,_,_ in factors]
        dirs=[v for _,_,_,v in factors]
        ds=[tuple(t) for t,_,_,_ in factors]
        if len(factors) not in (2,3,4): raise ValueError(ref)
        if len(factors)==3 and not any(ds):
            expr=mi.three_state("triple",*bands,dirs)
        else:
            expr=dl.loop(bands,dirs,ds)
        return ct.expr_col(mi.derivative(expr,tuple(re.findall(r"∂_(\w)",outside))),part,fixed,summed,ref)
    def primitive(string):
        m=re.fullmatch(r"((?:∂_[ijhk])*)([gΩT𝒯])\^(\{[νγμ]+\}|[νγμ])_\{([ijhk,]+)\}",string)
        if m is None: raise ValueError(string)
        shifts,symbol,labels,axes=m.groups()
        ids=[SYMBOL[c] for c in labels.strip("{}")]
        ix=tuple(axes.replace(",",""))
        if len(ids)==1:
            expr=mi.single({"g":"g","Ω":"Omega","T":"T"}[symbol],ids[0],ix)
        else:
            expr=mi.two_state({"g":"g_ab","Ω":"Omega_ab","T":"T_ab","𝒯":"Torsion_ab"}[symbol],*ids,ix)
        return mi.derivative(expr,tuple(re.findall(r"∂_(\w)",shifts)))
    if " " in name:
        a,b=name.split()
        return ct.product_col(primitive(a),"re",primitive(b),"re",fixed,summed,ref)
    return ct.expr_col(primitive(name),part,fixed,summed,ref)


@lru_cache(maxsize=1)
def reference_blocks():
    ct,mi,dl=upstream()
    byname={b["block"]:b for b in json.loads((PHASE/"results/translate_3D_n5.json").read_text())["blocks"]}
    coeffs=json.loads((PHASE/"results/f_fit.json").read_text())["least_squares"]["terms"]
    if len(coeffs)!=47: raise ValueError("Unexpected reference size")
    result=defaultdict(list)
    for term in coeffs:
        owner,name=term["column"].split(" | ")
        b=byname[owner]
        col=raw_col(name,tuple(b["fixed"]),ct,mi,dl)
        result[owner].append((col,float(Fraction(term["fraction"]))))
    return [(byname[name],terms) for name,terms in result.items()]


def fitted_named_blocks(coefficients):
    """Evaluate fitted coefficients using the archived geometry catalog, without f_fit."""
    ct,mi,dl=upstream()
    catalog=json.loads((PHASE/"f_library_frozen.json").read_text())["blocks"]
    descriptors={b["block"]:b for b in json.loads((PHASE/"results/translate_3D_n5.json").read_text())["blocks"]}
    weights={int(i):float(Fraction(str(v))) for i,v in coefficients.items()}
    result=[]
    index=0
    for entry in catalog:
        block=descriptors[entry["block"]]
        terms=[]
        for name in entry["kept_columns"]:
            if index in weights:
                col=raw_col(name,tuple(block["fixed"]),ct,mi,dl)
                terms.append((col,weights.pop(index)))
            index+=1
        if terms:
            result.append((block,terms))
    if weights or index!=655:
        raise ValueError("Named coefficient indices do not match the Phase 5 catalog")
    return result


def reference_y(ctx,pairs=None,components=None,named_coefficients=None):
    """Return (pairs,components,Y) with Y.shape=(len(pairs),len(components),points).

    ctx['P'] and ctx['eps'] are full band jets on the same (non-Cartesian)
    samples. d=2 or 3. Highest projector order used is 3, spectral order 2.
    """
    ct,_,_=upstream()
    p,eps=ctx["P"],ctx["eps"]
    n=len(p); d=ctx.get("dimension",1+max(k[0] for k in p[0] if len(k)==1))
    pairs=list(permutations(range(n),2)) if pairs is None else list(pairs)
    if components is None:
        components=[(i,j,h,k) for i,j in combinations(range(d),2)
                    for h,k in combinations_with_replacement(range(d),2)]
    components=list(components)
    rows=[(a,b,axis) for a,b in pairs for axis in components]
    nu=np.array([a for a,b,axis in rows])
    ga=np.array([b for a,b,axis in rows])
    others=np.array([[i for i in range(n) if i not in (a,b)] for a,b,_ in rows],dtype=int)
    point_count=len(p[0][()])
    indices=[()]+[a for k in (1,2,3) for a in combinations_with_replacement(range(d),k)]
    ids={v:i for i,v in enumerate(indices)}
    tables={k:np.zeros((d,)*k,dtype=int) for k in range(4)}
    for k,table in tables.items():
        for coord in np.ndindex(table.shape): table[coord]=ids[tuple(sorted(coord))]
    geom=SimpleNamespace(P=np.array([[ [band[i] for i in indices] for band in p ]]),
                         n=n,pts=point_count,table=tables)
    components_array=np.array([axis for _,_,axis in rows])
    ee={k:np.stack([e[k] for e in eps]) for k in indices if len(k)<=2}
    D=ee[()][ga]-ee[()][nu]
    total=np.zeros_like(D)
    model=np.zeros(len(nu),int)
    blocks=reference_blocks() if named_coefficients is None else fitted_named_blocks(named_coefficients)
    for b,terms in blocks:
        fixed,letters=b["fixed"],b["letters"]
        for perm,sign in PERMS:
            ax=dict(zip("ijhk",components_array[:,perm].T))
            for ch in (range(n-2) if "mu" in fixed else [None]):
                bands=dict(nu=nu,ga=ga)
                if ch is not None: bands["mu"]=others[:,ch]
                block=ct.Blocks(geom,fixed,letters,model,np.column_stack([bands[c] for c in fixed]),
                                np.column_stack([ax[c] for c in letters]))
                g=sum(w*col.values(block).reshape(len(nu),point_count) for col,w in terms)
                E=np.ones_like(D)
                for f in b["monomial"]:
                    if f[0]=="w": E*=ee[()][bands[f[1]]]-ee[()][nu]
                    else:
                        actual=np.stack([ax[k] for k in ast.literal_eval(f[2])],axis=1)
                        actual.sort(axis=1)
                        val=np.zeros_like(D)
                        for k in set(map(tuple,actual)):
                            mask=(actual==k).all(axis=1)
                            val[mask]=ee[k][bands[f[1]][mask]]
                        E*=val
                total+=sign*E*g/(b["stabilizer"]*D**2)
    return pairs,components,total.reshape(len(pairs),len(components),point_count)


def compare_reference(ctx,pairs=None,components=None):
    """Test the original 47-term formula directly against the exact Kubo series."""
    pairs,components,v=reference_y(ctx,pairs,components)
    from third_party.phu_phase5.runtime import correction as cr
    from third_party.phu_phase5.runtime import labels
    m=list(labels.multisets(ctx["dimension"],2))
    target=[]
    for a,b in pairs:
        t=cr.pair_coefficients(ctx,a,b,"difference",2)[2].real
        target.append(np.array([t[:,i,j,m.index(tuple(sorted((h,k))))] for i,j,h,k in components]))
    target=np.array(target)
    return {"relative_l2":float(np.linalg.norm(v-target)/np.linalg.norm(target)),
            "max_abs":float(np.max(abs(v-target))),"points":int(v.shape[2]),
            "ordered_pairs":pairs,"components":components}


def compare_three_band65(ctx):
    """Direct comparator on matched points: frozen 65-term specialization versus original 47-term formula."""
    from q2_raw_component_geometry import geometry_groups
    from run_q2_raw_component import spectral_library
    if len(ctx["P"])!=3: raise ValueError("Specialized fit requires three bands")
    geom=geometry_groups(ctx); energy=spectral_library(ctx["eps"])
    terms=json.loads((ROOT/"workflow/work/Q2_RAW_COMPONENT/train-01/frozen.json").read_text(encoding="utf-8"))["terms"]
    fitted=sum(float(Fraction(t["fraction"]))*geom[t["group"]][1][:,t["geom"]]*energy[t["energy"]][2]
               for t in terms if Fraction(t["fraction"]))
    value=reference_y(ctx,[(0,1)],[(0,1,0,0)])[2][0,0]
    return dict(points=len(fitted),relative_l2=float(np.linalg.norm(fitted-value)/np.linalg.norm(value)),
                max_abs=float(np.max(abs(fitted-value))))

if __name__ == "__main__":
    import os
    from q2_raw_component_data import geometry_jets,spectrum_jets
    P=geometry_jets(96,251701)
    eps=spectrum_jets(96,251702,gap_range=(.24,3.9))
    result=compare_three_band65(dict(P=P,eps=eps,dimension=2))
    (Path(os.environ["QGEOM_OUTPUT_DIR"])/"comparison.json").write_text(json.dumps(result,indent=2))
    print(result)
