"""Phase 4b Task D, part 3: the least-squares fit (results/d_fit.json, fitted on 3D n = 5 labels) against the canonical form
(translate_3D_n6.json), block by block, from the saved fractions (no refit).

python d_compare.py -> results/d_compare.json
For each energy factor of the library: the fitted geometric coefficient Σ_c fraction_c × column_c against the canonical G_M,
on tensor-identity rows of 3D n = 5 (the fit's data) and 3D n = 6; relative difference. Energy factors absent from the
frozen formula must have no fitted term (or a vanishing coefficient).
"""
from fractions import Fraction
import numpy as np
from common4b import HERE, models, read, write, log
import census_tools as ct
import blocks as bk
import d_library as dlib
import named_result as nr


def main():
    fit = read(HERE/'results'/'d_fit.json')
    lib = read(HERE/'d_library_frozen.json')
    by_name = {b['name']: b for b in dlib.rule_blocks()}
    canon = {bk.orbit_key(b['monomial']): t for b, t in nr.load(HERE/'results'/'translate_3D_n6.json', 6)}
    # map the fit's column indices back to (energy factor, column)
    cols, owner = [], []
    for e in lib['blocks']:
        b = by_name[e['block']]
        allc = dlib.projected(b, 5)
        for j in e['kept']:
            cols.append(allc[j])
            owner.append(e['block'])
    fitted = {}
    for t in fit['least_squares']['terms']:
        fitted.setdefault(owner[t['index']], []).append((Fraction(t['fraction']), cols[t['index']]))
    rng = np.random.default_rng(20261300)
    out = dict(blocks={})
    for n in (5, 6):
        ps = [p for p in models(dimension=3, bands=n).values() if p['category'] != 'small_gap'][:3]
        data = ct.Data(ps, 4, order=4)
        worst = 0.
        for e in lib['blocks']:
            b = by_name[e['block']]
            key = bk.orbit_key(b['monomial'])
            f_terms = fitted.get(e['block'], [])
            c_terms = canon.get(key, [])
            if not f_terms and not c_terms:
                continue
            blk = data.blocks(b['fixed'], b['letters'], rng, 40)
            f = sum(float(c)*col.values(blk) for c, col in f_terms) if f_terms else 0.
            g = sum(float(c)*col.values(blk) for c, col in c_terms) if c_terms else 0.
            ng = float(np.linalg.norm(g)) if c_terms else 0.
            diff = float(np.linalg.norm(f-g)/ng) if ng else float(np.linalg.norm(f))
            worst = max(worst, diff)
            r = out['blocks'].setdefault(e['block'], dict(in_frozen_formula=bool(c_terms), fitted_terms=len(f_terms),
                                                         canonical_terms=len(c_terms)))
            r[f'relative_difference_3D_n{n}'] = diff
        out[f'worst_3D_n{n}'] = worst
        log(f'3D n = {n}: fitted vs canonical, worst block difference {worst:.1e}')
    extra = {k: v for k, v in out['blocks'].items() if not v['in_frozen_formula']}
    out['fitted_terms'] = sum(v['fitted_terms'] for v in out['blocks'].values())
    out['canonical_terms'] = sum(v['canonical_terms'] for v in out['blocks'].values())
    out['energy_factors_absent_from_frozen_with_fitted_terms'] = {k: v['fitted_terms'] for k, v in extra.items() if v['fitted_terms']}
    log(f"terms: fitted {out['fitted_terms']}, canonical {out['canonical_terms']}; absent factors with fitted terms: "
        f"{out['energy_factors_absent_from_frozen_with_fitted_terms']}")
    for k, v in out['blocks'].items():
        if v['fitted_terms'] != v['canonical_terms']:
            log(f"  {k}: fitted {v['fitted_terms']}, canonical {v['canonical_terms']}")
    write(HERE/'results'/'d_compare.json', out)


if __name__ == '__main__':
    main()
