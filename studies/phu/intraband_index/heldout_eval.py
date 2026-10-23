"""Phase 2b: the single evaluation on the fresh held-out models PHU_W1-W6 (C1-C4 and the conductivity integrand).

python heldout_eval.py   (from this folder; run once; writes results/heldout.json; refuses to overwrite)

Frozen inputs (hashes recorded): heldout.json (committed in baeebbd before any label), library_frozen.json,
results/selection_freeze_C1..C4.json, assemble.py. Grid N = 64 (config.json). For each model:
 - C_n (n = 1..4): relative L2 of the frozen predictor against the exact label over all components (i, j, alpha);
 - the conductivity integrand, orders 1/q .. q^2, q along x, y and the generic direction of assemble.py,
   masked as in Task D (|v.n| < 5% of its median): relative L2 and max pointwise error / RMS.
"""
import itertools
import numpy as np
import qgeom.observables.intraband_index as ii
from qgeom.discovery.sparse_baseline import response_error
import assemble as A
import fit as F
from common import HERE, read, write, sha256, TwoEnergyModel, grid

FROZEN = ['heldout.json', 'library_frozen.json', 'config.json', 'assemble.py']+[f'results/selection_freeze_C{n}.json' for n in (1, 2, 3, 4)]


def main():
    out_path = HERE/'results'/'heldout.json'
    if out_path.exists():
        raise SystemExit('results/heldout.json exists: the held-out set is evaluated once')
    out = dict(hashes={f: sha256(HERE/f) for f in FROZEN}, grid=F.CONFIG['N_heldout'], models={})
    freezes = {n: read(HERE/'results'/f'selection_freeze_C{n}.json') for n in (1, 2, 3, 4)}
    for p in read(HERE/'heldout.json')['models']:
        rec = dict(category=p['category'], bands=p['bands'], characterization=p['characterization'], C={}, sigma={})
        for n in (1, 2, 3, 4):
            columns = F.frozen_columns(n)
            block = F.model_block(p, n, columns, grid_n=out['grid'])
            beta = np.asarray(freezes[n]['beta'])
            rec['C'][str(n)] = response_error(block['X']@beta, block['y'])['relative_l2']
            del block
        model, d = TwoEnergyModel(p), p['dimension']
        k = grid(out['grid'], d).reshape(-1, d)
        for dname, n in A.DIRECTIONS[d].items():
            n = np.asarray(n)
            exact = ii.integrand_laurent(model, k, n, 2)
            sc = A.SeriesContext(model, k, n)
            vn = np.abs(sc.eps(1).c[0])
            mask = vn >= A.MASK*np.median(vn)
            rms = {o: np.sqrt(np.mean(np.abs(exact[o][mask])**2)) for o in range(-1, 3)}
            num, den, worst = ({o: 0. for o in range(-1, 3)} for _ in range(3))
            for i, j in itertools.product(range(d), repeat=2):
                a, _ = A.assembled(sc, i, j)
                for o in range(-1, 3):
                    diff = (a[o]-exact[o][:, i, j])[mask]
                    num[o] += np.sum(np.abs(diff)**2)
                    den[o] += np.sum(np.abs(exact[o][mask, i, j])**2)
                    worst[o] = max(worst[o], float(np.abs(diff).max()/rms[o]))
            rec['sigma'][dname] = dict(masked_fraction=float(1-mask.mean()),
                                       orders={str(o): dict(relative_l2=float(np.sqrt(num[o]/den[o])), max_pointwise_over_rms=worst[o])
                                               for o in range(-1, 3)})
        out['models'][p['case_id']] = rec
        print(p['case_id'], p['category'], p['bands'], {n: f'{v:.1e}' for n, v in rec['C'].items()},
              {dn: {o: f"{v['relative_l2']:.0e}" for o, v in s['orders'].items()} for dn, s in rec['sigma'].items()}, flush=True)
    recs = out['models'].values()
    out['summary'] = dict(C={n: max(r['C'][n] for r in recs) for n in ('1', '2', '3', '4')},
                          sigma={o: dict(relative_l2=max(s['orders'][o]['relative_l2'] for r in recs for s in r['sigma'].values()),
                                         max_pointwise_over_rms=max(s['orders'][o]['max_pointwise_over_rms'] for r in recs for s in r['sigma'].values()))
                                 for o in ('-1', '0', '1', '2')},
                          masked_fraction_range=[min(s['masked_fraction'] for r in recs for s in r['sigma'].values()),
                                                 max(s['masked_fraction'] for r in recs for s in r['sigma'].values())])
    write(out_path, out)
    print(out['summary'])


if __name__ == '__main__':
    main()
