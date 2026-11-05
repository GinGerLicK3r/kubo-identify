"""Phase 4b Task A: the frozen order-q² trace formula (fourth_order/g_formula_frozen.json, commit a1217b6) reproduces the
stored labels.

python a_check.py -> results/a_check.json

Models: PHU_F3 (3D n = 5, Phase 3b cache) and PHU_S1 (2D n = 6, Phase 4a cache). The cache files are checked against their
manifests (SHA-256). At POINTS random points of the stored fit grid: every ordered pair (ν, γ), every letter assignment
(i, j, h, l) of the order-q² term; error = max |formula − label| / max |label| per model. The formula is not changed.
"""
import itertools
import numpy as np
from common4b import HERE, FOURTH, models, build, write, read, sha256, log
import g_fit as gf
from labels import jet_context  # noqa: E402
from library_eval import axes_list  # noqa: E402
from qgeom.geometry import multistate_invariants as mi  # noqa: E402

POINTS = 64
CASES = {'PHU_F3': (FOURTH.parent/'interband', 'labels_manifest_development.json'),
         'PHU_S1': (FOURTH, 'labels_manifest_4a.json')}


def main():
    rng = np.random.default_rng(20261201)
    terms = gf.frozen()
    sets = models()
    out = dict(frozen_sha256=sha256(FOURTH/'g_formula_frozen.json'), terms=len(terms), models={})
    for case, (root, man) in CASES.items():
        info = read(root/'results'/man)['labels'][case]
        path = root/info['file']
        z = np.load(path)
        sel = rng.choice(len(z['k']), POINTS, replace=False)
        p = sets[case]
        d, n = p['dimension'], p['bands']
        ctx = jet_context(build(p), z['k'][sel], 3)
        prs = [tuple(x) for x in z['pairs']]
        err = scale = 0.
        for t, (nu, ga) in enumerate(prs):
            Y2 = z['Y2'][sel, t]
            for ax in axes_list(d, 2):
                f = gf.formula_value(ctx, terms, nu, ga, ax)
                y = gf.target(Y2, ax)
                err, scale = max(err, float(np.abs(f-y).max())), max(scale, float(np.abs(y).max()))
        mi.clear_cache(ctx)
        out['models'][case] = dict(d=d, n=n, hash_ok=sha256(path) == info['sha256'], points=POINTS, pairs=len(prs),
                                   worst_over_max=err/scale)
        log(f'{case}: {out["models"][case]}')
    write(HERE/'results'/'a_check.json', out)


if __name__ == '__main__':
    main()
