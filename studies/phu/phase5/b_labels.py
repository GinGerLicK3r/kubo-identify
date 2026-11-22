"""Phase 5 Task B: correction labels (conserved minus midpoint current, order-q² term) by three independent routes.

python b_labels.py labels [case ...]   B1 and B2 on development models n = 3-6 (all, or the listed cases)
                                        -> cache/corr_<case>.npz (not committed), results/b_labels.json (hashes, checks)
python b_labels.py finiteq             B3 on PHU_M1 (2D n = 3), PHU_M12 (3D n = 4), PHU_F3 (3D n = 5) -> results/b_finiteq.json

B1 exact jets: order-q² term of S_{νγ} with the conserved current at both vertices, from exact Taylor jets of H
   (λ weights 1/(n + 1)), minus the Phase 4b label (studies/phu/interband/labels.py, unchanged). Stored as the correction
   label: the same exact series evaluated once with the weight difference (correction.correction_label), which equals
   the difference of the two labels in exact arithmetic; the plain difference of the two labels is also computed and
   compared (it loses digits where the label is much larger than the correction, e.g. a factor 3,900 on PHU_S4).
B2 closed form of Appendix B3, both versions (correction.closed_form_im, closed_form_trace); agreement <= 1e-13 relative.
Checks per model: the midpoint copy equals labels.py exactly; the conserved and midpoint labels agree at the orders q⁰, q¹;
the correction is real (imaginary part / largest value) and antisymmetric in i, j; hk symmetry is built into the layout.
Grids 2D N = 8, 3D N = 4 (64 points). Every ordered pair (ν, γ), every (i, j), every symmetric (h, k).
B3 finite q: literal summands with the conserved current (λ integral by 12-node Gauss–Legendre, checked against 24 nodes)
   and with the midpoint current, at q = ±t u, t = 0.04, 0.02, 0.01; the even part of their difference over 2t², two
   Richardson steps, against Σ Y_{ij,hk} u^h u^k of B1. 3 random points, every pair, 3 random unit directions u.
"""
import sys
import numpy as np
from common5 import HERE, RESULTS, models, build, grid, write, read, sha256, log
import labels as lb
from labels import jet_context
import correction as cr

GRID = {2: 8, 3: 4}
CACHE = HERE/'cache'
B2_LIMIT = 1e-13


def rel_max(a, b):
    return float(np.abs(a-b).max()/max(np.abs(a).max(), np.abs(b).max(), 1e-300))


def label_model(case, p):
    d, n = p['dimension'], p['bands']
    k = grid(GRID[d], d).reshape(-1, d)
    ctx = jet_context(build(p), k)
    mid = lb.all_pairs(ctx)
    mid_copy = cr.all_pairs(ctx, 'midpoint')
    con = cr.all_pairs(ctx, 'conserved')
    dif = cr.all_pairs(ctx, 'difference')
    C = dif[2]                                     # the correction label (B1, weight-difference series)
    Cd = con[2]-mid[2]                             # B1 as a difference of the two labels (cancellation)
    Cr = C.real
    b2a, b2b = cr.closed_form_im(ctx), cr.closed_form_trace(ctx)
    scale = float(np.abs(Cr).max())
    CACHE.mkdir(exist_ok=True)
    f = CACHE/f'corr_{case}.npz'
    np.savez(f, k=k, C2=Cr, conserved2=con[2], midpoint2=mid[2], pairs=np.array(lb.pairs(n)),
             multisets2=np.array(lb.multisets(d, 2)))
    return dict(d=d, n=n, category=p['category'], points=len(k), pairs=n*(n-1),
                values=int(Cr.size), file=str(f.relative_to(HERE)), sha256=sha256(f),
                midpoint_copy_equals_labels_py=max(float(np.abs(mid_copy[o]-mid[o]).max()) for o in (0, 1, 2)),
                orders01_conserved_minus_midpoint=max(rel_max(con[o], mid[o]) for o in (0, 1)),
                orders01_difference_series=max(float(np.abs(dif[o]).max()) for o in (0, 1)),
                largest_correction=scale, largest_midpoint_label=float(np.abs(mid[2]).max()),
                imag_over_max=float(np.abs(C.imag).max()/scale),
                antisym_ij_over_max=float(np.abs(Cr+np.swapaxes(Cr, -2, -3)).max()/scale),
                B1_vs_B2_im=rel_max(Cr, b2a), B1_vs_B2_trace=rel_max(Cr, b2b), B2_im_vs_trace=rel_max(b2a, b2b),
                B1_label_difference_vs_B1=rel_max(Cd.real, Cr),
                B1_label_difference_vs_B1_over_label=float(np.abs(Cd-C).max()/np.abs(mid[2]).max()),
                B1_label_difference_imag_over_max=float(np.abs(Cd.imag).max()/scale))


def run_labels(cases):
    sets = {c: p for c, p in models().items() if p['bands'] in (3, 4, 5, 6)}
    out_path = RESULTS/'b_labels.json'
    out = read(out_path) if out_path.exists() else dict(grid=GRID, b2_limit=B2_LIMIT, models={})
    for case in (cases or sorted(sets, key=lambda c: (sets[c]['bands'], sets[c]['dimension'], c))):
        r = label_model(case, sets[case])
        r['passed'] = (max(r['B1_vs_B2_im'], r['B1_vs_B2_trace']) <= B2_LIMIT and r['imag_over_max'] <= B2_LIMIT
                       and r['antisym_ij_over_max'] <= B2_LIMIT and r['orders01_conserved_minus_midpoint'] <= B2_LIMIT
                       and r['midpoint_copy_equals_labels_py'] == 0.)
        out['models'][case] = r
        write(out_path, out)                         # per data set, so partial work survives a stop
        log(f'{case}: {r}')
    ms = out['models'].values()
    out['summary'] = dict(models=len(out['models']), values=sum(m['values'] for m in ms),
                          pair_models=sum(m['pairs'] for m in ms),
                          worst_B1_vs_B2=max(max(m['B1_vs_B2_im'], m['B1_vs_B2_trace']) for m in ms),
                          worst_imag=max(m['imag_over_max'] for m in ms),
                          worst_antisym=max(m['antisym_ij_over_max'] for m in ms),
                          worst_orders01=max(m['orders01_conserved_minus_midpoint'] for m in ms),
                          worst_label_difference_vs_B1=max(m['B1_label_difference_vs_B1'] for m in ms),
                          worst_label_difference_vs_B1_over_label=max(m['B1_label_difference_vs_B1_over_label'] for m in ms),
                          largest_label_over_correction=max(m['largest_midpoint_label']/m['largest_correction'] for m in ms),
                          all_passed=all(m['passed'] for m in ms))
    write(out_path, out)
    log(f'summary: {out["summary"]}')


def run_finiteq():
    rng = np.random.default_rng(20261123)
    sets = models()
    out = dict(t=[0.04, 0.02, 0.01], nodes=12, node_check=24, models={})
    for case in ('PHU_M1', 'PHU_M12', 'PHU_F3'):
        p = sets[case]
        d, n = p['dimension'], p['bands']
        model = build(p)
        k = rng.uniform(-np.pi, np.pi, (3, d))
        C = cr.correction_label(jet_context(model, k)).real
        worst = node = 0.
        for t_pair, (nu, ga) in enumerate(lb.pairs(n)):
            for _ in range(3):
                u = rng.normal(size=d)
                u /= np.linalg.norm(u)
                diff = lambda q, nodes=12: (cr.literal_summand(model, k, q, nu, ga, 'conserved', nodes)
                                            - cr.literal_summand(model, k, q, nu, ga, 'midpoint'))
                D0 = diff(np.zeros(d))
                c = [(diff(t*u)+diff(-t*u)-2*D0)/(2*t*t) for t in (0.04, 0.02, 0.01)]
                r1 = [(4*c[1]-c[0])/3, (4*c[2]-c[1])/3]
                rich = ((16*r1[1]-r1[0])/15).real
                exact = lb.directional(C[:, t_pair], u, 2)
                worst = max(worst, float(np.abs(exact-rich).max()/max(np.abs(exact).max(), 1e-300)))
                q = 0.04*u
                node = max(node, float(np.abs(cr.literal_summand(model, k, q, nu, ga, 'conserved', 12)
                                              - cr.literal_summand(model, k, q, nu, ga, 'conserved', 24)).max()))
        out['models'][case] = dict(d=d, n=n, category=p['category'], worst_relative=worst,
                                   max_abs_12_vs_24_nodes_at_t_0_04=node)
        log(f'{case}: {out["models"][case]}')
        write(RESULTS/'b_finiteq.json', out)


if __name__ == '__main__':
    if sys.argv[1] == 'labels':
        run_labels(sys.argv[2:])
    else:
        run_finiteq()
