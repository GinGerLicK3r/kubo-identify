"""Phase 4b Task C1 check: reassembling the energy blocks (each with its frozen-trace coefficient G_M, nothing translated)
reproduces the frozen formula, pointwise, for every ordered pair and every letter assignment.

python c1_check.py -> results/c1_check.json
Models: one development model per (d, n) in {2D, 3D} x {4, 5, 6} (normal gaps), grid 2D N = 4, 3D N = 3.
"""
import itertools
import numpy as np
from common4b import HERE, models, build, grid, write, log
import census_tools as ct
import blocks as bk
import translate as tr
import named_result as nr
import g_fit as gf
from labels import jet_context  # noqa: E402
from library_eval import axes_list  # noqa: E402
from qgeom.geometry import multistate_invariants as mi  # noqa: E402

GRID = {2: 4, 3: 3}


def main():
    terms = gf.frozen()
    result = [(b, tr.target_pairs(b)) for b in bk.blocks()]
    out = {}
    for d in (2, 3):
        for n in (4, 5, 6):
            p = [q for q in models(dimension=d, bands=n).values() if q['category'] == 'normal'][0]
            data = ct.Data([p], GRID[d], order=4)
            ctx = jet_context(build(p), grid(GRID[d], d).reshape(-1, d), 3)
            err = scale = 0.
            for nu, ga in itertools.permutations(range(n), 2):
                for ax in axes_list(d, 2):
                    f = gf.formula_value(ctx, terms, nu, ga, ax)
                    y = nr.evaluate(data, 0, nu, ga, ax, result)
                    err, scale = max(err, float(np.abs(f-y).max())), max(scale, float(np.abs(f).max()))
            mi.clear_cache(ctx)
            out[p['case_id']] = dict(d=d, n=n, worst_over_max=err/scale)
            log(f"{p['case_id']} {d}D n = {n}: blocks reassembled vs frozen formula {err/scale:.1e}")
    write(HERE/'results'/'c1_check.json', out)


if __name__ == '__main__':
    main()
