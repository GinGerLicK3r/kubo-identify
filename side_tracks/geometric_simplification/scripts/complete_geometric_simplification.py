"""Further exact classical checks and derivative/connection reductions."""
import json
import os
from pathlib import Path
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'tmp/pse_deps'),str(ROOT/'tmp/neural_sr_deps')]
import sympy as sp
from geometric_simplify_two_band import BASIS
from geometric_simplify_derivatives import run as derivative_run
from geometric_simplify_connection import run as connection_run


def algebra_baseline(out):
    prior=ROOT/'workflow/work/GEOMETRIC_SIMPLIFY/compare-01/two_band'
    rows=json.loads((prior/'test_raw_vectors.json').read_text())
    matrix=sp.Matrix([[sp.Rational(str(x)) for x in row] for row in BASIS]).T
    clocks=[];records=[]
    for v in rows:
        start=time.perf_counter()
        solution,free=matrix.gauss_jordan_solve(sp.Matrix([sp.Rational(str(x)) for x in v]))
        solution=solution.subs({x:0 for x in free})
        assert matrix*solution==sp.Matrix([sp.Rational(str(x)) for x in v])
        clocks.append(time.perf_counter()-start)
        records.append({'raw':v,'named':[str(x) for x in solution],
                        'named_terms':sum(x!=0 for x in solution),'exact':True})
    result={'method':'Exact linear change of supplied geometric basis, free parameters set to zero',
        'complete':len(records),'cases':len(rows),'total_seconds':sum(clocks),
        'mean_named_terms':sum(x['named_terms'] for x in records)/len(records),
        'limitation':'Completeness in the supplied linear span, not minimum expression size.'}
    out.mkdir(parents=True,exist_ok=True)
    (out/'results.json').write_text(json.dumps(result,indent=2))
    (out/'certificates.json').write_text(json.dumps(records,indent=2))
    return result


def main():
    assert os.environ.get('QGEOM_ACCOUNTED_RUN')
    out=Path(os.environ['QGEOM_OUTPUT_DIR']);results={}
    results['exact_linear_baseline']=algebra_baseline(out/'linear_baseline')
    mb=json.loads((ROOT/'workflow/work/GEOMETRIC_SIMPLIFY/compare-01/multiband/multiband_groups.json').read_text(encoding='utf-8'))
    results['multiband_scope']={'groups':len(mb['groups']),
        'groups_still_containing_explicit_traces':sum('Tr[' in g['geometry'] for g in mb['groups']),
        'interpretation':'39 is collection of energy coefficients, not a complete reduction into g/Omega/T.'}
    print('Exact linear baseline passed',flush=True)
    results['derivative_reduction']=derivative_run(out/'derivative_reduction')
    print('Reverse product-rule checks passed',flush=True)
    (out/'progress.json').write_text(json.dumps(results,indent=2))
    results['connection_reduction']=connection_run(out/'connection_reduction',source_json=out/'derivative_reduction/all_expressions.json')
    print('Geometric connection checks passed',flush=True)
    (out/'results.json').write_text(json.dumps(results,indent=2),encoding='utf-8')
    (out/'report.txt').write_text(json.dumps(results,indent=2),encoding='utf-8')
    print(json.dumps(results,indent=2),flush=True)


if __name__=='__main__':main()
