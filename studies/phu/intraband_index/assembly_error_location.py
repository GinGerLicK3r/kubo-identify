"""Where are the largest assembly errors? Bin |assembled - exact|/RMS by |v^V.n|/median|v^V.n| (diagnostic for Task D).

python assembly_error_location.py   (from this folder; writes results/assembly_error_location.json)
Models PHU_A7 (2D, generic direction) and PHU_B4 (3D, generic direction), all ij, orders 1/q .. q^2.
"""
import itertools
import numpy as np
import qgeom.observables.intraband_index as ii
import assemble as A
from common import HERE, models, TwoEnergyModel, grid, write

BINS = ((0.05, 0.1), (0.1, 0.3), (0.3, 1.), (1., np.inf))


def main():
    out = {}
    for which, cid in (('development_2d', 'PHU_A7'), ('development_3d', 'PHU_B4')):
        p = models(which)[cid]
        d = p['dimension']
        m = TwoEnergyModel(p)
        k = grid(A.GRID[d], d).reshape(-1, d)
        n = np.asarray(A.DIRECTIONS[d]['generic'])
        exact = ii.integrand_laurent(m, k, n, 2)
        sc = A.SeriesContext(m, k, n)
        vn = np.abs(sc.eps(1).c[0])
        r = vn/np.median(vn)
        mask = r >= A.MASK
        worst = {o: np.zeros(len(BINS)) for o in range(-1, 3)}
        rms = {o: np.sqrt(np.mean(np.abs(exact[o][mask])**2)) for o in range(-1, 3)}
        for i, j in itertools.product(range(d), repeat=2):
            a, _ = A.assembled(sc, i, j)
            for o in range(-1, 3):
                err = np.abs(a[o]-exact[o][:, i, j])/rms[o]
                for b, (lo, hi) in enumerate(BINS):
                    s = (r >= lo) & (r < hi)
                    worst[o][b] = max(worst[o][b], err[s].max())
        out[cid] = dict(bins=[list(b) for b in BINS], points=[int(((r >= lo) & (r < hi)).sum()) for lo, hi in BINS],
                        max_error_over_rms={str(o): w.tolist() for o, w in worst.items()})
        print(cid, out[cid])
    write(HERE/'results'/'assembly_error_location.json', out)


if __name__ == '__main__':
    main()
