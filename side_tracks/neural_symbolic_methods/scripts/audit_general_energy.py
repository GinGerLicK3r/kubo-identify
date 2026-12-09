"""Fresh final test of frozen corrected models; no refitting."""
import os,json
from pathlib import Path
import numpy as np
import sympy as sp
from benchmark_general_energy import CASES,E,predict,rel,spectra
ROOT=Path(__file__).resolve().parents[1];OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
def main():
    src=ROOT/'workflow/work/GENERAL_ENERGY_BENCH_V2/bench-02'
    frozen=json.loads((src/'frozen.json').read_text());old=json.loads((src/'results.json').read_text());truth=dict(CASES);rows=[]
    for i,(r,prev) in enumerate(zip(frozen,old)):
        # Same final data across methods and noise conditions for each seed/case.
        case_index=list(truth).index(r['case']);seed=993001+(r['seed']-992501)*10+case_index*10
        ex=spectra(300,seed,True);ei=spectra(300,seed+1)
        rng=np.random.default_rng(seed+2);o=rng.uniform(-5,5,300);g=rng.uniform(.2,.5,(2,300));small=np.vstack([o,o+g[0],o+g.sum(axis=0)])
        f=sp.lambdify(E,truth[r['case']],'numpy');m=r['model'];row=dict(prev)
        row.update(heldout_gap_rel=rel(predict(m,ex),f(*ex)),heldout_inrange_rel=rel(predict(m,ei),f(*ei)),
                   heldout_small_gap_rel=rel(predict(m,small),f(*small)),shift_change_rel=rel(predict(m,ei+9),predict(m,ei)))
        rows.append(row)
    (OUT/'results.json').write_text(json.dumps(rows,indent=2))
    summary=[]
    for name,_ in CASES:
        for noise in (0.,.001):
            for method in ('affine_ratio','single_D_linear','expanded_hybrid','general_rational'):
                rr=[r for r in rows if r['case']==name and r['noise']==noise and r['method']==method]
                summary.append({'case':name,'noise':noise,'method':method,'median_gap_error':float(np.median([r['heldout_gap_rel'] for r in rr])),
                    'median_small_gap_error':float(np.median([r['heldout_small_gap_rel'] for r in rr])),
                    'worst_gap_error':max(r['heldout_gap_rel'] for r in rr),'exact_recoveries':sum(r['exact_symbolic_recovery'] for r in rr),
                    'median_fit_seconds':float(np.median([r['fit_seconds'] for r in rr])),'candidates':rr[0]['candidate_count']})
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2));print('Fresh final audit:',len(rows),'frozen models')
if __name__=='__main__':main()
