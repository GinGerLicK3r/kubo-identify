"""Phase 3b Task H: rank test and freeze of the named-form libraries, before any named fit.

python library_freeze.py   (from this folder; refuses to overwrite library_frozen.json)

1. Deduplicate the generated columns on PHU_F3 (named_library). 2. Rank test on the general development data
(n = 4 and 5, 2D and 3D; grids 2D N = 5, 3D N = 3; 60 random (pair, letter assignment) blocks per model for
pair-resolved rows; 4 random letter assignments per model x every M5 occupation pattern for band-summed rows).
3. Basis per variant: greedy independent subset in the M4 preference order (named_library.preference_key);
band-summed extras come after the pair columns of the same category (occupied-pair two-state forms count as
category 2/3, occupied single-state forms as category 1). The labels are not used in this script.
Output: library_frozen.json (column names per order, target and variant; ranks; SHA-256 of the column lists).
"""
import hashlib
import json
import numpy as np
from common import HERE, models, write
from qgeom.geometry import band_library as bl
from named_library import full_columns, preference_key, in_variant, orientation_unsafe, extras, extra_value, category
from library_eval import pair_block, dedup
from fit_tools import pair_rows, summed_rows, basis

GRID = {2: 5, 3: 3}
PAIR_BLOCKS, SUM_AXES = 60, 4
PAIR_VARIANTS = ('inv', 'inv_noA', 'inv_w2', 'inv_w2_noA', 'inv_H', 'all')
SUM_VARIANTS = ('oriented inv', 'oriented inv_noA', 'unrestricted inv', 'unrestricted all')


def extra_category(e):
    if e.kind == 'single':
        return 1
    return 2 if e.form in ('g', 'Omega', 'dg', 'dOmega') else 3


def main():
    out = HERE/'library_frozen.json'
    if out.exists():
        raise SystemExit('library_frozen.json exists (frozen once)')
    params = [p for p in models(('development', 'development_n5', 'development_3b')).values() if p['bands'] in (4, 5)]
    f3 = models('development_n5')['PHU_F3']
    frozen = {}
    for order in (0, 1):
        cols = full_columns(order)
        X, _, _ = pair_block(f3, cols, order, GRID, with_label=False)
        cols = [cols[c] for c in dedup(X.reshape(-1, len(cols)))]
        rng = np.random.default_rng(20261140+order)
        value = lambda ctx, c, nu, ga, ax, o: bl.value(ctx, c, nu, ga, ax, o)
        Xp, _, _ = pair_rows(params, cols, value, order, GRID, PAIR_BLOCKS, rng)
        order_idx = sorted(range(len(cols)), key=lambda i: preference_key(i, cols[i]))
        entry = dict(deduplicated_columns=len(cols), pair={}, summed={})
        for v in PAIR_VARIANTS:
            idx = [i for i in order_idx if in_variant(cols[i], v)]
            kept = basis(Xp, idx)
            entry['pair'][v] = dict(columns=[cols[i].name for i in kept], size=len(kept), candidates=len(idx))
        ex_all = extras(order, unrestricted=True)
        Xs, _, _ = summed_rows(params, cols, value, order, GRID, SUM_AXES, rng,
                               extra_fn=lambda ctx, occ, ax: np.stack([extra_value(ctx, e, occ, ax, order) for e in ex_all], -1))
        nc = len(cols)
        for v in SUM_VARIANTS:
            mode, var = v.split(' ')
            pc = [i for i in order_idx if in_variant(cols[i], var) and (mode == 'unrestricted' or not orientation_unsafe(cols[i]))]
            ec = [nc+j for j, e in enumerate(ex_all) if (mode == 'unrestricted' or e.scope == 'occ')
                  and not (var.endswith('_noA') and e.is_A)]
            keyed = [((category(cols[i]), 0), i) for i in pc]+[((extra_category(ex_all[j-nc]), 1), j) for j in ec]
            idx = [i for _, i in sorted(keyed, key=lambda t: (t[0], pc.index(t[1]) if t[1] < nc else t[1]))]
            kept = basis(Xs, idx)
            entry['summed'][v] = dict(columns=[cols[i].name if i < nc else ex_all[i-nc].name for i in kept],
                                      size=len(kept), candidates=len(idx))
        for part in ('pair', 'summed'):
            for v, e in entry[part].items():
                e['sha256'] = hashlib.sha256(json.dumps(e['columns']).encode()).hexdigest()
                print(f'order q^{order}', part, v, e['size'], 'of', e['candidates'], flush=True)
        frozen[f'order q^{order}'] = entry
    write(out, dict(frozen=frozen, settings=dict(grid=GRID, pair_blocks=PAIR_BLOCKS, summed_axes=SUM_AXES,
                                                 dedup_model='PHU_F3', preference='addendum M4 (named_library.py)',
                                                 note='Frozen before any named fit; no label read here.')))


if __name__ == '__main__':
    main()
