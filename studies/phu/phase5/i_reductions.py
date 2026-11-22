"""Phase 5 Task I: the general correction on n = 3 and n = 2, and the reduced canonical forms there.

python i_reductions.py -> results/i_reductions.json, results/i_reduced_<d>D_n<n>.json, log results/log_i_reductions.txt

As Phase 4b g_reductions.py, with the correction labels (correction.pair_coefficients with the weight difference):
(a) the general canonical correction (results/translate_3D_n6.json) against the correction labels, pointwise
    (q2_named/e_validate.compare_model: every ordered pair, 12 letter assignments, 16 random points; band-summed over every
    occupation pattern), on n = 3: PHU_M1-M3 (2D), PHU_M9, M10 (3D); n = 2: PHU_T1-T4 (2D) and the two 3D two-band models
    of Phase 4a. For n = 3 there is one band outside the pair (Σ_{μ∉{ν,γ}} has one term); for n = 2 the blocks with μ are
    absent and every internal sum is empty.
(b) the canonical elimination (translate.translate_block, the same C2 order) on the n = 3 and n = 2 data: the reduced forms.
    For n = 2 the elimination prefers the single-state forms of ν (item 1 of C2), with ε^γ − ε^ν and its derivatives as
    energy factors.
"""
import numpy as np
from common5 import HERE, RESULTS, models, write, log
import frozen5
frozen5.use('correction')
import common as c4  # noqa: E402  (Phase 4a model sets)
import census_tools as ct  # noqa: E402
import blocks as bk  # noqa: E402
import named_result as nr  # noqa: E402
import translate as tr  # noqa: E402
import e_validate as ev  # noqa: E402
import g_reductions as gr  # noqa: E402
import correction as cr  # noqa: E402

ev.SIZES.update({3: (1, 2), 2: (1,)})
ev.pair_coefficients = lambda ctx, a, b, order=2: cr.pair_coefficients(ctx, a, b, 'difference', order)


def main():
    fh = open(RESULTS/'log_i_reductions.txt', 'w')
    say = lambda s: log(s, fh)
    rng = np.random.default_rng(20261360)
    result = nr.load(RESULTS/'translate_3D_n6.json', 6)
    sets = models()
    two = list(c4.models('two_band').values())
    data_sets = {(2, 3): [sets[c] for c in ('PHU_M1', 'PHU_M2', 'PHU_M3')], (3, 3): [sets['PHU_M9'], sets['PHU_M10']],
                 (2, 2): two, (3, 2): gr.n2_3d()}
    out = dict(pointwise={}, reduced={})
    for (d, n), ps in data_sets.items():
        for p in ps:
            r = ev.compare_model(p, result, rng)
            out['pointwise'][p['case_id']] = r
            say(f"general correction on {p['case_id']} ({d}D n = {n}): pair-resolved {r['pair_resolved_worst_over_max']:.1e}, "
                f"band-summed {r['band_summed_worst_over_max']:.1e}")
    for (d, n), ps in data_sets.items():
        data = ct.Data(ps, {2: 8, 3: 4}[d], order=4)
        red = dict(d=d, n=n, models=[p['case_id'] for p in ps], blocks=[])
        for b in bk.blocks():
            if len(b['fixed']) > n:
                red['blocks'].append(dict(block=b['name'], absent=True, terms=[]))
                continue
            red['blocks'].append(tr.translate_block(b, data, rng, say))
        write(RESULTS/f'i_reduced_{d}D_n{n}.json', red)
        tot = sum(x.get('n_terms', 0) for x in red['blocks'])
        acc = all(x.get('accepted', x.get('absent') or x.get('note') is not None) for x in red['blocks'])
        out['reduced'][f'{d}D n = {n}'] = dict(terms=tot, accepted=acc)
        say(f'{d}D n = {n}: reduced canonical form {tot} terms, all blocks accepted: {acc}')
    # the reduced n = 2 form against the labels
    red2 = nr.load(RESULTS/'i_reduced_3D_n2.json', 2)
    out['n2_reduced_vs_labels'] = {}
    for p in two+gr.n2_3d():
        r = ev.compare_model(p, red2, rng)
        out['n2_reduced_vs_labels'][p['case_id']] = r['pair_resolved_worst_over_max']
    t = lambda f: sorted((b['block'], x['fraction'], x['column']) for b in __import__('common5').read(RESULTS/f)['blocks']
                         for x in b.get('terms', []))
    out['n2_2D_and_3D_reduced_forms_identical'] = t('i_reduced_2D_n2.json') == t('i_reduced_3D_n2.json')
    say(f"reduced n = 2 form against the labels: {out['n2_reduced_vs_labels']}; 2D = 3D: {out['n2_2D_and_3D_reduced_forms_identical']}")
    write(RESULTS/'i_reductions.json', out)


if __name__ == '__main__':
    main()
