"""Phase 3b Task I: single evaluation of the frozen formulas on the held-out models (run once, after formula_frozen.json
was committed in 7153a3b).

python heldout_eval.py   (from this folder) -> results/heldout.json

Held-out sets: PHU_H1-H10 (Phase 3a, n = 3, 4; SHA-256 ad16bafe...ce13) and PHU_G1-G6 (Phase 3b, n = 4, 5; SHA-256
159847c6...bfe1). Formulas: order q^0 pair-resolved and band-summed; order q^1 pair-resolved (inv_w2 and inv_H) and
band-summed (oriented inv). Every ordered pair or every M5 occupation pattern, every letter assignment, every point of
grids 2D N = 8, 3D N = 4. Labels by the exact series (labels.py). Relative error per model and formula.
"""
import itertools
import numpy as np
from common import HERE, models, write, sha256, MODEL_FILES
from formula_eval import predict_pair, predict_summed
from fit_tools import model_ctx
from library_eval import axes_list, target, occupations, M5_SIZES
from labels import pair_coefficients

GRID = {2: 8, 3: 4}
KEYS = (('order q^0 pair inv', 'pair'), ('order q^0 summed oriented inv', 'summed'), ('order q^1 pair inv_w2', 'pair'),
        ('order q^1 pair inv_H', 'pair'), ('order q^1 summed oriented inv', 'summed'))


def main():
    out = HERE/'results'/'heldout.json'
    if out.exists():
        raise SystemExit('results/heldout.json exists: the held-out evaluation is single-use')
    report = {}
    for case, p in models(('heldout', 'heldout_n5')).items():
        ctx = model_ctx(p, GRID)
        n, d = p['bands'], p['dimension']
        prs = list(itertools.permutations(range(n), 2))
        r = dict(d=d, n=n, category=p['category'], min_gap=p['characterization']['min_gap'],
                 chern=p['characterization'].get('chern'))
        for key, kind in KEYS:
            order = int(key.split('q^')[1][0])
            labels = {pr: pair_coefficients(ctx, pr[0], pr[1], order)[order] for pr in prs}
            num = den = 0.
            for ax in axes_list(d, order):
                groups = [(pr, None) for pr in prs] if kind == 'pair' else [(None, occ) for occ in occupations(n, M5_SIZES[n])]
                for pr, occ in groups:
                    if kind == 'pair':
                        y = target(labels[pr], ax, order)
                        f = predict_pair(ctx, key, pr[0], pr[1], ax)
                    else:
                        y = sum(target(labels[(a, b)], ax, order) for a in occ for b in range(n) if b not in occ)
                        f = predict_summed(ctx, key, occ, ax)
                    num += float(np.sum((f-y)**2))
                    den += float(np.sum(y**2))
            r[key] = float(np.sqrt(num/den))
        report[case] = r
        print(case, d, n, p['category'], {k: f'{r[k]:.1e}' for k, _ in KEYS}, flush=True)
    summary = {k: max(r[k] for r in report.values()) for k, _ in KEYS}
    write(out, dict(summary=summary, per_model=report, settings=dict(grid=GRID),
                    files={w: sha256(MODEL_FILES[w]) for w in ('heldout', 'heldout_n5')},
                    formula_sha256=sha256(HERE/'formula_frozen.json')))
    print(summary)


if __name__ == '__main__':
    main()
