"""Accounted sequential geometric simplification comparison."""
import hashlib
import json
import os
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'tmp/pse_deps'),str(ROOT/'tmp/neural_sr_deps')]

from geometric_simplify_two_band import run as two_band
from geometric_simplify_multiband import run as multiband
from geometric_simplify_nonlinear import run as nonlinear
from geometric_simplify_policy import train as train_policy


def main():
    assert os.environ.get('QGEOM_ACCOUNTED_RUN'), 'Use accounted project runner'
    out=Path(os.environ['QGEOM_OUTPUT_DIR'])
    start=time.perf_counter()
    sources={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
             for p in Path('scripts').glob('*geometric_simplif*.py')}
    (out/'source_hashes.json').write_text(json.dumps(sources,indent=2))
    results={}
    results['two_band']=two_band(out/'two_band')
    print('Two-band exact checks passed',flush=True)
    (out/'progress.json').write_text(json.dumps(results,indent=2))
    results['multiband']=multiband(out/'multiband')
    assert results['multiband']['exact_equal_to_reconstructed_input']
    print('Multiband representation checks passed',flush=True)
    (out/'progress.json').write_text(json.dumps(results,indent=2))
    baseline,learned,info=train_policy(out/'nonlinear_policy')
    results['nonlinear_policy']=info
    results['nonlinear']={}
    for name,policy in [('collection',None),('optimal_contraction_search',baseline),('learned',learned)]:
        results['nonlinear'][name]=nonlinear(out/'nonlinear'/name,policy)
        print('Nonlinear exact checks passed:',name,flush=True)
        (out/'progress.json').write_text(json.dumps(results,indent=2))
    results['seconds']=time.perf_counter()-start
    results['interpretation']=[
        'The first stage proves the supplied Q1 matrix expression reduces exactly to three geometric objects.',
        'The multiband stage is exact collection of the saved rationally reconstructed formula, not a fresh proof from Kubo.',
        'The nonlinear stage uses exact graph contractions and full Fraction regrouping; derivative objects remain unresolved.',
        'Two tiny supervised MLP policies were trained for ranking legal rewrites. This is not a replication of transformer, contrastive-learning, or reinforcement-learning papers.',
        'All learners saw synthetic expressions only; the real responses were excluded from training but historically known.',
        'Compare expression quality and timing with exact search; correctness alone cannot establish an ML advantage.'
    ]
    (out/'results.json').write_text(json.dumps(results,indent=2),encoding='utf-8')
    lines=['Geometric simplification comparison','',
        'Two band: '+results['two_band']['formula'],
        'Exact rational residual: 0.\n',
        'Two-band methods: '+json.dumps(results['two_band']['methods'],indent=2),
        'Synthetic holdouts: '+json.dumps(results['two_band']['synthetic_test'],indent=2),
        'Multiband: '+str(results['multiband']['input_term_count'])+' source terms -> '+str(results['multiband']['output_distinct_geometry_count'])+' geometry groups.',
        results['multiband']['compact_group']['readable'],
        'Nonlinear policy: '+json.dumps(info,indent=2),
        'Nonlinear methods: '+json.dumps(results['nonlinear'],indent=2),
        '\nScope:']+results['interpretation']
    (out/'report.txt').write_text('\n'.join(lines),encoding='utf-8')
    print(json.dumps({'seconds':results['seconds'],'two_band':results['two_band']['methods'],
        'multiband_groups':results['multiband']['output_distinct_geometry_count'],
        'nonlinear':results['nonlinear']},indent=2),flush=True)


if __name__=='__main__':main()
