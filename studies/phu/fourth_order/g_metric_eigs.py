"""Phase 4a Task D: smallest eigenvalue of the single-state metric g^μ on the points of the explicit-frame check.

python g_metric_eigs.py   (from this folder) -> results/normal_frame_metric.json
Models and grids as in normal_frame.py (first two development models per (d, n) without small gaps; 2D N = 6, 3D N = 4);
every band μ and every grid point. Points with cond(g^μ) >= 1e4 are excluded from the inverse-metric columns.
"""
import numpy as np
from common import models, HERE, write
import census_tools as ct
import normal_frame as nf

out = {}
for d in (2, 3):
    for n in (3, 4, 5):
        ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:2]
        data = ct.Data(ps, nf.GRID[d])
        blocks = data.blocks(('nu',), (), np.random.default_rng(0))
        g = ct.metric(blocks, 'nu')
        ev = np.linalg.eigvalsh(g)
        cond = ev[..., -1]/np.maximum(ev[..., 0], 1e-300)
        ok = cond < ct.COND_MAX
        out[f'{d}D n = {n}'] = dict(models=[p['case_id'] for p in ps], smallest_eigenvalue_all=float(ev[..., 0].min()),
                                    smallest_eigenvalue_used=float(ev[..., 0][ok].min()), fraction_excluded=float(1-ok.mean()),
                                    largest_condition_used=float(cond[ok].max()))
        print(f'{d}D n = {n}', out[f'{d}D n = {n}'], flush=True)
write(HERE/'results'/'normal_frame_metric.json', out)
