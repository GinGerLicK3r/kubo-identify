"""Accounted small architecture/objective comparison, reusing exact rewrites."""
import hashlib
import json
import os
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'tmp/pse_deps'),str(ROOT/'tmp/neural_sr_deps')]
from geometric_simplify_ml_variants import run as two_band
from geometric_simplify_graph_variants import run as graph


def main():
    assert os.environ.get('QGEOM_ACCOUNTED_RUN')
    out=Path(os.environ['QGEOM_OUTPUT_DIR'])
    sources={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in Path('scripts').glob('geometric_simplify*variants.py')}
    (out/'source_hashes.json').write_text(json.dumps(sources,indent=2))
    results={}
    results['two_band']=two_band(out/'two_band')
    print('Three two-band ML variants completed',flush=True)
    (out/'progress.json').write_text(json.dumps(results,indent=2))
    results['nonlinear_graph']=graph(out/'nonlinear_graph')
    print('Three nonlinear ML variants completed',flush=True)
    results['scope']='Small transformer, contrastive, and policy-gradient experiments on supplied legal rewrite grammars; not reproductions at published scale. Geometric connection and derivative reductions remain separately certified classical passes.'
    (out/'results.json').write_text(json.dumps(results,indent=2),encoding='utf-8')
    print(json.dumps(results,indent=2),flush=True)


if __name__=='__main__':main()
