"""Phase 5 Task E: exact translation of the frozen trace-level correction into named invariants, block by block.

python e_translate.py d n        -> results/translate_<d>D_n<n>.json, log results/log_translate_<d>D_n<n>.txt
python e_translate.py universal  -> results/e_universal.json (the 3D n = 6 form on 3D n = 4-6 and 2D n = 4-6; n-specific forms)

The ground truth is correction_trace_frozen.json (Task D). Its blocks are formed by the Phase 4b code (q2_named/blocks.py,
energies as differences from ε^ν, velocities and accelerations as they are), and each block's geometric coefficient is
expressed in the Phase 4b ordered named basis C2 (q2_named/named_columns.py, unchanged) by the Phase 4b preference-ordered
elimination (q2_named/translate.translate_block, unchanged): pivoted elimination in the fixed column order, least squares on
the kept columns, rational reconstruction with denominators <= 1000, accepted at <= 1e-11. No fit.
Rows: tensor-identity rows, 3.5 per column, at least 40 blocks; models: development models of (d, n) with normal or Chern
gaps (at most 3), grids 2D N = 8, 3D N = 4 (as Phase 4b). Monomials containing ε^ν must have zero coefficient (checked).
Universality: the eliminations on 3D n = 4, 5, 6 are compared term by term; the candidate (3D n = 6) is evaluated against
every block on 3D n = 4, 5, 6 and 2D n = 4, 5, 6; forms of a smaller n that differ are evaluated on 3D n = 6.
"""
import sys
import numpy as np
from common5 import HERE, RESULTS, models, write, read, log
import frozen5
frozen5.use('correction')
import census_tools as ct  # noqa: E402
import blocks as bk  # noqa: E402
import translate as tr  # noqa: E402
import named_result as nr  # noqa: E402

GRID = {2: 8, 3: 4}


def run(d, n):
    tag = f'{d}D_n{n}'
    fh = open(RESULTS/f'log_translate_{tag}.txt', 'w')
    say = lambda s: log(s, fh)
    rng = np.random.default_rng(20261310+10*d+n)
    ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:3]
    data = ct.Data(ps, GRID[d], order=4)
    say(f'{d}D n = {n}: models {[p["case_id"] for p in ps]}, grid {GRID[d]}, {data.pts} points')
    out = dict(d=d, n=n, models=[p['case_id'] for p in ps], grid=GRID[d], rowfac=tr.ROWFAC, shift={}, blocks=[])
    for b in bk.blocks(shift=True):
        if len(b['fixed']) > n:
            continue
        r = tr.shift_check(b, data, rng)
        out['shift'][b['name']] = r
        say(f"  shift check {b['name']}: ratio {r['ratio']:.1e}")
    write(RESULTS/f'translate_{tag}.json', out)
    for b in bk.blocks():
        if len(b['fixed']) > n:
            out['blocks'].append(dict(block=b['name'], fixed=list(b['fixed']), absent=f'needs {len(b["fixed"])} bands', terms=[]))
            say(f"  {b['name']}: absent for n = {n}")
            continue
        out['blocks'].append(tr.translate_block(b, data, rng, say))
        write(RESULTS/f'translate_{tag}.json', out)
    acc = [r.get('accepted', r.get('note') is not None or 'absent' in r) for r in out['blocks']]
    out['accepted'] = f'{sum(acc)}/{len(acc)}'
    write(RESULTS/f'translate_{tag}.json', out)
    say(f'done: {sum(acc)}/{len(acc)} blocks accepted')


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


def universal():
    rng = np.random.default_rng(20261340)
    forms = {n: {b['name']: (b, t) for b, t in nr.load(RESULTS/f'translate_3D_n{n}.json', n)} for n in (4, 5, 6)}
    raw = {n: {r['block']: {t['column']: t['fraction'] for t in r.get('terms', [])}
               for r in read(RESULTS/f'translate_3D_n{n}.json')['blocks']} for n in (4, 5, 6)}
    out = dict(candidate='3D n = 6', term_by_term={}, datasets={}, n_specific={})
    for n in (4, 5):
        out['term_by_term'][f'3D n = {n} against 3D n = 6'] = {
            nm: (raw[n].get(nm) == t6) for nm, t6 in raw[6].items()}
        log(f"3D n = {n} against n = 6, identical blocks: {sum(out['term_by_term'][f'3D n = {n} against 3D n = 6'].values())}"
            f"/{len(raw[6])}")
    for d in (3, 2):
        for n in (4, 5, 6):
            ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:3]
            data = ct.Data(ps, {2: 6, 3: 4}[d], order=4)
            r = {nm: residual(data, b, t, rng) for nm, (b, t) in forms[6].items() if len(b['fixed']) <= n}
            worst = max((v['relative_residual'] for v in r.values() if not v['vanishes']), default=0.)
            vanish = [k for k, v in r.items() if v['vanishes']]
            out['datasets'][f'{d}D n = {n}'] = dict(models=[p['case_id'] for p in ps], worst_relative_residual=worst,
                                                   vanishing_blocks=vanish, blocks=r)
            log(f'{d}D n = {n}: canonical (3D n = 6) form, worst block residual {worst:.1e}; vanishing blocks {vanish}')
            if d == 3 and n == 6:
                for small in (4, 5):
                    for nm, (b, t) in forms[small].items():
                        if raw[small].get(nm) != raw[6].get(nm):
                            key = f'n = {small} form of {nm} on 3D n = 6'
                            out['n_specific'][key] = residual(data, b, t, rng)
                            log(f'  {key}: {out["n_specific"][key]}')
    write(RESULTS/'e_universal.json', out)


if __name__ == '__main__':
    if sys.argv[1] == 'universal':
        universal()
    else:
        run(int(sys.argv[1]), int(sys.argv[2]))
