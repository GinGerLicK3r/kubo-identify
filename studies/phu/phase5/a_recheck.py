"""Phase 5 Task A: the Phase 4b label code (studies/phu/interband/labels.py, the exact series of manuscript Eq. (23) with
the midpoint current) reproduces the stored labels.

python a_recheck.py -> results/a_recheck.json

Models: PHU_F3 (3D n = 5, Phase 3b cache, 512 points) and PHU_S1 (2D n = 6, Phase 4a cache, 576 points). Cache files are
checked against their manifests (SHA-256). Every stored point, every ordered pair, every component of the orders q^0, q^1,
q^2: error = max |recomputed - stored| / max |stored|. The label code is imported, not changed.
Also records the time per point of the label code (used to size Task B).
"""
import time
import numpy as np
from common5 import HERE, models, build, write, read, sha256, log, c4b
from labels import jet_context, all_pairs

FOURTH = c4b.FOURTH
CASES = {'PHU_F3': (FOURTH.parent/'interband', 'labels_manifest_development.json'),
         'PHU_S1': (FOURTH, 'labels_manifest_4a.json')}
LIMIT = 1e-13


def main():
    sets = models()
    out = dict(limit=LIMIT, models={})
    for case, (root, man) in CASES.items():
        info = read(root/'results'/man)['labels'][case]
        path = root/info['file']
        z = np.load(path)
        p = sets[case]
        t0 = time.time()
        Y = all_pairs(jet_context(build(p), z['k']))
        dt = time.time()-t0
        err = {f'q{o}': float(np.abs(Y[o]-z[f'Y{o}']).max()/np.abs(z[f'Y{o}']).max()) for o in (0, 1, 2)}
        out['models'][case] = dict(d=p['dimension'], n=p['bands'], points=len(z['k']), hash_ok=sha256(path) == info['sha256'],
                                   worst_over_max=err, passed=max(err.values()) <= LIMIT,
                                   seconds=dt, seconds_per_point=dt/len(z['k']))
        log(f'{case}: {out["models"][case]}')
    write(HERE/'results'/'a_recheck.json', out)


if __name__ == '__main__':
    main()
