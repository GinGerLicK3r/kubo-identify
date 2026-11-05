"""Phase 4b Task B: the n = 6 label census (pair-resolved), as Phase 4a Task G census (fourth_order/g_post.py census).

python b_census.py d n   (one data set per process) -> results/b_census_<d>D_n<n>.json, log results/log_b_census_<d>D_n<n>.txt

For each group (fixed bands: two-, three-, four-state), the count-4 geometric traces of the frozen formula's terms (each
summand before its band sums, the summed bands taken as fixed group labels; every placement of the letters;
g_post.trace_columns) against the census spaces of the group (census.run_dataset on the same data set, unchanged):
  new independent real functions beyond B (lower groups + products of second-order invariants),
  remaining after the layers L0, L1, L2, and the rank outside the census trace span (must be 0).
Counts are counts of index templates (tensor identities over every letter and band assignment). Span test only.
Sizes (largest, four-state group): 40,000 rows x about 14,800 columns (4.7 GB per real copy); Phase 4a measured 470 s for
the census of 3D n = 6 and 12.3 GB peak for the census + label part of 3D n = 5.
"""
import sys
import numpy as np
from common4b import HERE, write, log
import census_tools as ct
import census as cs
import g_fit as gf
import g_post as gp


def main():
    d, n = int(sys.argv[1]), int(sys.argv[2])
    fh = open(HERE/'results'/f'log_b_census_{d}D_n{n}.txt', 'w')
    say = lambda s: log(s, fh)
    rng = np.random.default_rng(20261202+10*d+n)
    terms = gf.frozen()
    say(f'{d}D n = {n}: census (census.run_dataset), then the label traces')
    res, data, kept, state = cs.run_dataset(d, n, rng, say)
    out = dict(d=d, n=n, models=res['models'], census=res['groups'], label={})
    for f, content in ((2, 'two'), (3, 'three'), (4, 'four')):
        if f not in state:
            continue
        cols = gp.trace_columns(terms, content)
        st = state[f]
        X = ct.evaluate(cols, st['blocks'])
        Xn, _ = ct.drop_zero(X)
        QB = st['QB']
        beyond_B, _ = ct.rank_beyond(Xn, QB)
        layers = res['groups'][['single', 'two', 'three', 'four'][f-1]]['layers']
        rB = QB.shape[1]
        remain = {}
        for name in ('L0', 'L1', 'L2'):
            U = st['spL'].Q[:, :rB+layers[name]['rank_beyond_B']]
            remain[name], _ = ct.rank_beyond(Xn, U)
        outside, _ = ct.rank_beyond(Xn, st['sp'].Q)
        out['label'][content] = dict(label_trace_columns=len(cols), nonzero=int(Xn.shape[1]),
                                     new_functions_beyond_B=beyond_B, remaining_after=remain, outside_census_trace_span=outside)
        say(f'{d}D n = {n} {content}: {out["label"][content]}')
        write(HERE/'results'/f'b_census_{d}D_n{n}.json', out)      # partial results survive a stop
    left = {c: v['remaining_after']['L2'] for c, v in out['label'].items()}
    out['verdict'] = 'L2 suffices' if not any(left.values()) else f'REMAINING AFTER L2: {left}'
    say(out['verdict'])
    write(HERE/'results'/f'b_census_{d}D_n{n}.json', out)


if __name__ == '__main__':
    main()
