"""Frozen named formula versus independently extrapolated, finite-q microscopic responses."""
import json
import os
from itertools import permutations
from pathlib import Path
import numpy as np

from q2_reference_compare import reference_y
from run_q2_full_discovery import literal_labels, random_context


def main():
    root=Path(__file__).resolve().parents[1]
    out=Path(os.environ["QGEOM_OUTPUT_DIR"])
    default=root/"workflow/work/Q2_NAMED_FULL/named-01/frozen_named.json"
    sources={"named_fit":default}
    if override:=os.environ.get("Q2_NAMED_COEFFICIENT_FILE"):
        frozen_search=Path(override)
        law_test=json.loads(frozen_search.with_name("comparison.json").read_text())
        if not law_test["full_spectral_match"]:
            raise ValueError("The catalog weights do not implement the frozen spectral laws")
        sources["energy_search"]=frozen_search
    # Three fresh local 3D Hermitian five-band models, adjacent gaps varied independently.
    seed=6257381
    ctx=random_context(5,3,seed)
    labels=literal_labels(ctx,steps=(.038,.019,.0095))
    pairs=list(permutations(range(ctx["bands"]),2))
    results={}
    for name,path in sources.items():
        terms=json.loads(path.read_text())["terms"]
        if not terms:
            raise ValueError("Empty fitted formula")
        _,axes,y=reference_y(ctx,pairs=pairs,named_coefficients=terms)
        target=np.array([[labels[:,a,b,i,j,h,k] for i,j,h,k in axes] for a,b in pairs])
        res=y-target
        gaps=np.diff(ctx["energies"],axis=1)
        results[name]=dict(source=str(path),n_terms=len(terms),points=len(ctx["energies"]),bands=5,
                           seed=seed,pairs=pairs,independent_components=axes,n_values=target.size,
                           adjacent_gaps=gaps.tolist(),relative=float(np.linalg.norm(res)/np.linalg.norm(target)),
                           max_abs=float(np.max(abs(res))),target_rms=float(np.sqrt(np.mean(target**2))),
                           rms_residual=float(np.sqrt(np.mean(res**2))),
                           per_pair_relative=[float(np.linalg.norm(z)/np.linalg.norm(t)) for z,t in zip(res,target)])
    (out/"finite_q_heldout.json").write_text(json.dumps(results,indent=2))
    print({k:(v["n_values"],v["relative"],v["max_abs"]) for k,v in results.items()})
    if max(v["relative"] for v in results.values())>3e-7:
        raise RuntimeError("Frozen named formula fails literal finite-q validation")


if __name__=="__main__":
    main()
