"""Phase 4a Task G, part 1: re-validation of the stored order-q² labels, and labels for the new n = 6 models.

python g_labels.py   (from this folder) -> results/g_labels.json, results/labels_manifest_4a.json, cache/ (not committed)

Labels: the exact series of Phase 3b (studies/phu/interband/labels.py; manuscript Eq. (23), the (ν, γ) summand with −i).
(a) Stored labels: the Phase 3b cache (development n = 3, 4, 5, fit grids 2D N = 24, 3D N = 8) is checked against its
    manifest (SHA-256) and recomputed with the current code (maximum relative difference per model).
(b) Finite q, double precision (11-point interpolation, h = 0.02) along the polarization directions, polarized to
    components; 3 random points per model, every ordered pair; development n = 4, 5, 6 (normal, Chern, small gap).
(c) Independent route: 40-digit literal summand (mpmath eigenvectors), 5-point second differences in q, step 1e-7;
    2 points of one model per (dimension, n), n = 4, 5, 6.
(d) Random eigenvector phases: every grid point (2D N = 8, 3D N = 4), every model.
The new n = 6 models' labels are stored in cache/ (fit grids) with a manifest of SHA-256 hashes.
"""
import sys
import subprocess
import numpy as np
from common import HERE, ROOT, models, build, grid, write, sha256, read
sys.path.insert(1, str(HERE.parent/'interband'))
import label_checks as lc  # noqa: E402
from labels import jet_context, all_pairs, pairs, multisets  # noqa: E402
from qgeom.geometry.multiband_jets import random_phases  # noqa: E402

FIT_GRID = {2: 24, 3: 8}
CHECK_GRID = {2: 8, 3: 4}


def main():
    rng = np.random.default_rng(20261139)
    out = dict(stored={}, checks={}, mp={})
    # (a) stored labels
    man = read(HERE.parent/'interband'/'results'/'labels_manifest_development.json')
    sets = models(('development', 'development_n5', 'development_3b', 'development_4a'))
    for case, info in man['labels'].items():
        path = HERE.parent/'interband'/info['file']
        if not path.exists():
            out['stored'][case] = 'missing'
            continue
        ok = sha256(path) == info['sha256']
        z = np.load(path)
        p = sets.get(case)
        if p is None:
            continue
        Y = all_pairs(jet_context(build(p), z['k']))
        out['stored'][case] = dict(hash_ok=ok, n=p['bands'], d=p['dimension'],
                                   q2_relative=lc.rel(Y[2], z['Y2']), q1_relative=lc.rel(Y[1], z['Y1']))
        print('stored', case, out['stored'][case], flush=True)
    # (b)-(d)
    mp_done = set()
    for case, p in sets.items():
        d, n = p['dimension'], p['bands']
        if n not in (4, 5, 6):
            continue
        model = build(p)
        k = grid(CHECK_GRID[d], d).reshape(-1, d)
        ctx = jet_context(model, k)
        Y = all_pairs(ctx)
        Y2 = all_pairs(jet_context(model, k, vectors=random_phases(ctx['vectors'], rng)))
        fq = lc.finite_q_check(model, d, n, rng)
        r = dict(d=d, n=n, category=p['category'], gauge_q2=lc.rel(Y2[2], Y[2]),
                 imag_over_abs_q2=float(np.abs(Y[2].imag).max()/np.abs(Y[2]).max()),
                 antisym_ij_q2=float(np.abs(Y[2]+np.swapaxes(Y[2], -2, -3)).max()/np.abs(Y[2]).max()),
                 finite_q_q2_directional=fq[2]['directional'], finite_q_q2_components=fq[2]['components'])
        out['checks'][case] = r
        if (d, n) not in mp_done and p['category'] != 'small_gap':
            mp_done.add((d, n))
            out['mp'][case] = dict(d=d, n=n, errors=lc.mp_check(model, d, n, rng))
        print(case, r, out['mp'].get(case, ''), flush=True)
    # n = 6 labels on the fit grids
    cache = HERE/'cache'
    cache.mkdir(exist_ok=True)
    manifest = {}
    for case, p in models('development_4a').items():
        d, n = p['dimension'], p['bands']
        k = grid(FIT_GRID[d], d).reshape(-1, d)
        Y = all_pairs(jet_context(build(p), k))
        f = cache/f'labels_{case}.npz'
        np.savez(f, k=k, Y0=Y[0], Y1=Y[1], Y2=Y[2], pairs=np.array(pairs(n)),
                 multisets1=np.array(multisets(d, 1)), multisets2=np.array(multisets(d, 2)))
        manifest[case] = dict(file=str(f.relative_to(HERE)), sha256=sha256(f), d=d, n=n, points=len(k))
    commit = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    write(HERE/'results'/'labels_manifest_4a.json', dict(grid=FIT_GRID, code_commit=commit, labels=manifest))
    write(HERE/'results'/'g_labels.json', out)


if __name__ == '__main__':
    main()
