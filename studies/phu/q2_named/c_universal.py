"""Phase 4b Task C3: is the canonical form valid for every n tested? (universality in n and dimension)

python c_universal.py -> results/c_universal.json

The candidate canonical form is the 3D n = 6 elimination (translate_3D_n6.json); for 24 of the 25 blocks it equals the
3D n = 5 elimination term by term. Each block's form (Σ coefficient × column) is evaluated against the block's frozen
coefficient G_M on tensor-identity rows of every data set: 3D n = 4, 5, 6 and 2D n = 4, 5, 6 (development models, normal or
Chern gaps; 3D n = 7 if a development model exists). Relative residual per block; for a block whose G_M vanishes
identically on a data set (2D), the ratio ||G_M|| / Σ ||frozen terms|| is reported instead.
Also: the n = 5 (and n = 4) forms of the blocks that differ, evaluated on the larger n, to show which relations are
n-specific (they hold on the smaller n only).
"""
import numpy as np
from common4b import HERE, models, write, log
import census_tools as ct
import blocks as bk
import named_result as nr
import translate as tr


def residual(data, b, terms, rng):
    blk = data.blocks(b['fixed'], b['letters'], rng, 60)
    pairs = tr.target_pairs(b)
    vals = [c*col.values(blk) for c, col in pairs]
    y = sum(vals)
    scale = float(sum(np.linalg.norm(v) for v in vals))
    ny = float(np.linalg.norm(y))
    f = sum(float(c)*col.values(blk) for c, col in terms) if terms else np.zeros_like(y)
    if ny <= 1e-12*scale:
        return dict(vanishes=True, ratio=ny/scale, form_norm_over_scale=float(np.linalg.norm(f))/scale)
    return dict(vanishes=False, relative_residual=float(np.linalg.norm(f-y)/ny))


def main():
    rng = np.random.default_rng(20261240)
    forms = {n: {b['name']: (b, t) for b, t in nr.load(HERE/'results'/f'translate_3D_n{n}.json', n)} for n in (4, 5, 6)}
    names = [b['name'] for b in bk.blocks()]
    out = dict(candidate='3D n = 6', datasets={}, n_specific={})
    for d in (3, 2):
        for n in (4, 5, 6, 7):
            ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:3]
            if not ps:
                continue
            data = ct.Data(ps, {2: 6, 3: 4}[d], order=4)
            r = {}
            for nm in names:
                if nm not in forms[6]:
                    continue
                b, t = forms[6][nm]
                if len(b['fixed']) > n:
                    continue
                r[nm] = residual(data, b, t, rng)
            worst = max((v['relative_residual'] for v in r.values() if not v['vanishes']), default=0.)
            vanish = [k for k, v in r.items() if v['vanishes']]
            out['datasets'][f'{d}D n = {n}'] = dict(models=[p['case_id'] for p in ps], worst_relative_residual=worst,
                                                   vanishing_blocks=vanish, blocks=r)
            log(f'{d}D n = {n}: canonical (n = 6) form, worst block residual {worst:.1e}; vanishing blocks {vanish}')
            if d == 3 and n == 6:
                for small in (4, 5):
                    for nm, (b, t) in forms[small].items():
                        t6 = {c.display(): str(f) for f, c in forms[6][nm][1]}
                        ts = {c.display(): str(f) for f, c in t}
                        if t6 != ts:
                            out['n_specific'][f'n = {small} form of {nm} on 3D n = 6'] = residual(data, b, t, rng)
                            log(f'  n = {small} form of {nm} on 3D n = 6: {out["n_specific"][f"n = {small} form of {nm} on 3D n = 6"]}')
    write(HERE/'results'/'c_universal.json', out)


if __name__ == '__main__':
    main()
