"""Joint response-space refit after pruning zero rational coefficients; independent final tests."""
from pathlib import Path
from fractions import Fraction
import json
import numpy as np
from q2_raw_component_geometry import geometry_groups
from q2_raw_component_data import geometry_jets,spectrum_jets,label_matrix,verify_reference
from run_q2_raw_component import OUT,spectral_library,err,dump,NG,NV,NT,NS


def matrices(p,e,terms):
    g=geometry_groups(p)
    E=spectral_library(e)
    return np.stack([(g[t["group"]][1][:,t["geom"],None]*E[t["energy"]][2][None,:]).ravel()
                     for t in terms],axis=1)


def main():
    frozen=json.loads(Path("workflow/work/Q2_RAW_COMPONENT/train-01/frozen.json").read_text(encoding="utf-8"))
    terms=[t for t in frozen["terms"] if Fraction(t["fraction"])]
    # Reconstruct precisely the original training rows, then drop val/test.
    p=[{k:v[:NG] for k,v in b.items()} for b in geometry_jets(NG+NV+NT,250301)]
    e=spectrum_jets(NS,250302,gap_range=(.5,2.5))
    x=matrices(p,e,terms)
    y=label_matrix(p,e).ravel()
    w,_,rank,_=np.linalg.lstsq(x,y,rcond=1e-12)
    fractions=[str(Fraction(float(v)).limit_denominator(4000)) for v in w]
    if rank!=len(w) or fractions!=[t["fraction"] for t in terms]:
        raise ValueError("Rational support failed joint training check")
    rw=np.array([float(Fraction(f)) for f in fractions])
    for t,v in zip(terms,w): t["joint_weight"]=float(v)
    dump("joint_frozen.json",dict(terms=terms,rank=int(rank)))
    train=err(x@rw,y)
    # Fresh test with spectra, geometry and independent gaps absent from the previous experiment.
    p=geometry_jets(60,251401)
    e=spectrum_jets(80,251402,gap_range=(.28,3.4))
    test=err(matrices(p,e,terms)@rw,label_matrix(p,e).ravel())
    from q2_raw_component_finiteq import finite_q_holdout
    pf,ef,labels,diagnostics=finite_q_holdout()
    yp=(matrices(pf,ef,terms)@rw).reshape(len(pf[0][()]),len(ef[0][()]))
    finite=err(yp,labels)
    scores=dict(train=train,held_out=test,test_rows=4800,finite_q=finite,finite_q_diagnostics=diagnostics,finite_shape=yp.shape,
                microscopic_series_spot_max_abs=verify_reference(p,e))
    dump("audit.json",scores)
    print(scores)
if __name__=="__main__": main()
