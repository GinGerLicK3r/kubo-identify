"""Phase 4b Task G: the general named result on n = 3 and n = 2, and the reduced canonical forms there.

python g_reductions.py -> results/g_reductions.json, results/g_reduced_<d>D_n<n>.json, log results/log_g_reductions.txt

(a) The general canonical form (translate_3D_n6.json) against the exact labels, pointwise (e_validate.compare_model:
    every ordered pair, 12 letter assignments, 16 random points; band-summed over every occupation pattern), on
    n = 3: PHU_M1-M3 (2D), PHU_M9, M10 (3D); n = 2: PHU_T1-T4 (2D) and the two 3D two-band models of Phase 4a
    (forms_parts.n2_limit: multiband_model.random_parameters(seed 20261110, n = 2, d = 3, 1.25, 0.25)).
    For n = 3 there is one band outside the pair: the four-state block is absent and the double internal sums are empty.
    For n = 2 there is no third band: every block with μ is absent and every internal sum is empty.
(b) The canonical elimination (translate.translate_block, same C2 order) on the n = 3 and n = 2 data: the reduced forms,
    with the relations that hold only for these n (the reduced form differs from the general one restricted to these n).
"""
import numpy as np
from common4b import HERE, models, write, log
import common as c4
import census_tools as ct
import blocks as bk
import named_result as nr
import translate as tr
import e_validate as ev

ev.SIZES.update({3: (1, 2), 2: (1,)})


def n2_3d():
    from multiband_model import random_parameters
    r2 = np.random.default_rng(20261110)
    out = []
    for r in range(2):
        p = random_parameters(r2, 2, 3, 1.25, 0.25)
        out.append(dict(p, case_id=f'3D_n2_seed{r}', category='normal'))
    return out


def main():
    fh = open(HERE/'results'/'log_g_reductions.txt', 'w')
    say = lambda s: log(s, fh)
    rng = np.random.default_rng(20261260)
    result = nr.load(HERE/'results'/'translate_3D_n6.json', 6)
    sets = models()
    two = list(c4.models('two_band').values())
    data_sets = {(2, 3): [sets[c] for c in ('PHU_M1', 'PHU_M2', 'PHU_M3')], (3, 3): [sets['PHU_M9'], sets['PHU_M10']],
                 (2, 2): two, (3, 2): n2_3d()}
    out = dict(pointwise={}, reduced={})
    for (d, n), ps in data_sets.items():
        for p in ps:
            r = ev.compare_model(p, result, rng)
            out['pointwise'][p['case_id']] = r
            say(f"general form on {p['case_id']} ({d}D n = {n}): pair-resolved {r['pair_resolved_relative_L2']:.1e}, "
                f"band-summed {r['band_summed_worst_over_max']:.1e}")
    for (d, n), ps in data_sets.items():
        data = ct.Data(ps, {2: 8, 3: 4}[d], order=4)
        red = dict(d=d, n=n, models=[p['case_id'] for p in ps], blocks=[])
        for b in bk.blocks():
            if len(b['fixed']) > n:
                red['blocks'].append(dict(block=b['name'], absent=True, terms=[]))
                continue
            red['blocks'].append(tr.translate_block(b, data, rng, say))
        write(HERE/'results'/f'g_reduced_{d}D_n{n}.json', red)
        tot = sum(x.get('n_terms', 0) for x in red['blocks'])
        acc = all(x.get('accepted', x.get('absent') or x.get('note') is not None) for x in red['blocks'])
        out['reduced'][f'{d}D n = {n}'] = dict(terms=tot, accepted=acc)
        say(f'{d}D n = {n}: reduced canonical form {tot} terms, all blocks accepted: {acc}')
    write(HERE/'results'/'g_reductions.json', out)


if __name__ == '__main__':
    main()
