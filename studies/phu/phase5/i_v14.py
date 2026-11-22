"""Phase 5 Task I: the reduced forms in v14 columns (Λ̃ retired), by substitution, and their check against the labels.

python i_v14.py -> results/i_v14.json

The Phase 4b C2 list still carries the v13 rank-4 column Λ̃^x_{i,hjk} (code Lambda_tilde = −2Im[Q^x_{i,hjk}]), retired in
v14. The general correction (47 terms) contains no rank-4 form; the elimination on n = 2 (and n = 3) data does. As in the
Phase 4b v14 restatement (studies/phu/v14/m10_restate.py, whose `restate` is copied here because that script runs at
import), every Λ̃ term sits in a block whose energy factor carries no index, so the block is antisymmetric in i, j and
symmetric in h, k, and there (conventions v14 Section 6, cyclic brackets written out)
  Λ̃^x_{i,hjk} ≡ 2∂_iT^x_{hjk} − ⅓∂_h∂_iΩ^x_{jk} + (1/6)∂_h∂_kΩ^x_{ij} + 4g^x_{hi} Ω^x_{jk} − 2g^x_{hk} Ω^x_{ij}.
Each Λ̃ term is replaced by these five columns (found by name in the block's C2 column list) and equal columns are added.
Checks: the substitution pointwise, block by block; the whole restated form against the correction labels
(q2_named/e_validate.compare_model) on every n = 2 model (PHU_T1-T4, two 3D two-band models) and on PHU_M1, PHU_M9 (n = 3).
"""
from fractions import Fraction as Fr
import numpy as np
from common5 import RESULTS, models, write, log
import frozen5
frozen5.use('correction')
import common as c4  # noqa: E402
import census_tools as ct  # noqa: E402
import named_result as nr  # noqa: E402
import translate as tr  # noqa: E402
import e_validate as ev  # noqa: E402
import g_reductions as gr  # noqa: E402
import correction as cr  # noqa: E402

ev.SIZES.update({3: (1, 2), 2: (1,)})
ev.pair_coefficients = lambda ctx, a, b, order=2: cr.pair_coefficients(ctx, a, b, 'difference', order)


def pieces(x):
    return [(Fr(2), f'∂_iT^{x}_{{hjk}}'), (Fr(-1, 3), f'∂_h∂_iΩ^{x}_{{jk}}'), (Fr(1, 6), f'∂_h∂_kΩ^{x}_{{ij}}'),
            (Fr(4), f'g^{x}_{{hi}} Ω^{x}_{{jk}}'), (Fr(-2), f'g^{x}_{{hk}} Ω^{x}_{{ij}}')]


def restate(path, n):
    frozen = nr.load(path, n)
    out, report = [], {}
    for b, terms in frozen:
        if not any('Λ' in c.display() for _, c in terms):
            out.append((b, terms))
            continue
        cols, _ = tr.ordered_columns(b, n)
        by = {}
        for c in cols:
            by.setdefault(c.display(), c)
        new = {c.display(): [f, c] for f, c in terms if 'Λ' not in c.display()}
        for f, c in terms:
            if 'Λ' not in c.display():
                continue
            x = c.display().split('^')[1].split('_')[0]
            for m, name in pieces(x):
                if name not in by:
                    raise SystemExit(f'no column {name} in block {b["name"]}')
                new.setdefault(name, [Fr(0), by[name]])[0] += f*m
        kept = [(f, c) for f, c in new.values() if f]
        out.append((b, kept))
        report[b['name']] = dict(eliminated=[(str(f), c.display()) for f, c in terms],
                                 v14=[(str(f), c.display()) for f, c in kept], cancelled=[k for k, (f, _) in new.items() if not f])
    return frozen, out, report


def block_difference(frozen, restated, p, rng):
    data = ct.Data([p], 4, order=4)
    worst = 0.
    for (b, old), (_, new) in zip(frozen, restated):
        if len(b['fixed']) > p['bands'] or old is new:
            continue
        blk = data.blocks(b['fixed'], b['letters'], rng, 40)
        A = ct.evaluate([c for _, c in old], blk)@np.array([float(f) for f, _ in old])
        B = ct.evaluate([c for _, c in new], blk)@np.array([float(f) for f, _ in new])
        worst = max(worst, float(np.abs(A-B).max()/np.abs(A).max()))
    return worst


def main():
    sets = models()
    two = list(c4.models('two_band').values())+gr.n2_3d()
    out = {}
    for tag, n, cases in (('2D_n2', 2, two), ('3D_n2', 2, two), ('2D_n3', 3, [sets['PHU_M1']]), ('3D_n3', 3, [sets['PHU_M9']])):
        frozen, restated, rep = restate(RESULTS/f'i_reduced_{tag}.json', n)
        sub = block_difference(frozen, restated, cases[0], np.random.default_rng(20261190))
        lab = {p['case_id']: ev.compare_model(p, restated, np.random.default_rng(20261191))['pair_resolved_worst_over_max']
               for p in cases}
        out[tag] = dict(terms_eliminated=sum(len(t) for _, t in frozen), terms_v14=sum(len(t) for _, t in restated), blocks=rep,
                        substitution_pointwise=sub, v14_form_against_labels=lab)
        log(f'{tag}: {out[tag]["terms_eliminated"]} -> {out[tag]["terms_v14"]} terms; substitution {sub:.1e}; against labels '
            f'{max(lab.values()):.1e}')
        write(RESULTS/'i_v14.json', out)


if __name__ == '__main__':
    main()
