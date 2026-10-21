"""Exact linear identities among the order-4 tangent blocks, for every 2D index content.

python identity_scan.py   (from this folder; writes results/identity_scan.json; geometry only, no labels)

For each free-index multiset {xxxx, xxxy, xxyy, xyyy, yyyy}, the energy-free order-4
columns of the Phase 1 rules (d d g, d d Omega, d T, Lambda, Lambda_tilde, products of
two order-2 blocks) are evaluated on two families separately:
  two-band: the 22 Phase 1 development models (N = 128);
  multiband: six random 3- and 4-band Fourier models (N = 48).
Null vectors (scaled singular values < 1e-10) are row-reduced so that each relation
expresses a Lambda_tilde (first) or Lambda column through the others.
"""
import numpy as np
from qgeom.geometry.library_generator import generate_library, library_context, design_matrix
from qgeom.geometry.projector_jets import model_jets, multi_indices
from data import HERE, CONFIG, development_models, columns_for, write
from fourier_model import random_model
from rank_test import relations, RELATION_TOL

CONTENTS = {'xxxx': (0, 0, 0, 0), 'xxxy': (0, 0, 0, 1), 'xxyy': (0, 0, 1, 1), 'xyyy': (0, 1, 1, 1), 'yyyy': (1, 1, 1, 1)}
MULTIBAND = ((3, 31), (3, 32), (3, 33), (4, 41), (4, 42), (4, 43))


def preference(column):
    forms = {b.form for b in column.geometry}
    return 3 if 'Lambda_tilde' in forms else 2 if 'Lambda' in forms else 1 if len(column.geometry) > 1 else 0


def multiband_rows(columns, n=48):
    rows = []
    for nb, seed in MULTIBAND:
        model = random_model(nb, seed)
        k = np.stack(np.meshgrid(*(2*[-np.pi+2*np.pi*np.arange(n)/n]), indexing='ij'), axis=-1)
        jets = model_jets(model, k, {}, multi_indices(2, 3))
        e, u = np.linalg.eigh(jets[()])
        rows.append(design_matrix(columns, library_context(e, u, jets, projector_order=3)).reshape(-1, len(columns)))
    return np.concatenate(rows)


def analyse(x, columns):
    names = [c.name for c in columns]
    scales = np.sqrt(np.mean(x*x, axis=0))
    _, s, vt = np.linalg.svd(x/scales, full_matrices=False)
    rel_s = s/s[0]
    null = vt[rel_s < RELATION_TOL].T/scales[:, None]
    order = sorted(range(len(names)), key=lambda j: (-preference(columns[j]), -j))
    found, pivots = relations(null, names, order) if null.size else ([], [])
    for rel, j in zip(found, pivots):
        resid = x[:, j]-sum(c*x[:, names.index(m)] for m, c in rel['equals'].items())
        rel['relative_residual'] = float(np.linalg.norm(resid)/np.linalg.norm(x[:, j]))
    gap = [float(rel_s[len(names)-len(found)-1]), float(rel_s[len(names)-len(found)])] if found else None
    return dict(columns=names, rank=len(names)-len(found), singular_value_gap=gap, relations=found)


def main():
    models = development_models()
    out = {}
    for label, target in CONTENTS.items():
        columns = [c for c in generate_library(target) if not c.energy]
        two = np.concatenate([columns_for(p, columns, CONFIG['N_fit'])[0] for p in models.values()])
        out[label] = dict(two_band=analyse(two, columns), multiband=analyse(multiband_rows(columns), columns))
        for family in ('two_band', 'multiband'):
            r = out[label][family]
            print(label, family, f"{len(columns)} columns, rank {r['rank']}, gap {r['singular_value_gap']}")
            for rel in r['relations']:
                print('   ', rel['dropped'], '=', {k: f"{v['p']}/{v['q']}" for k, v in rel['rational'].items()},
                      f"(max dev {max(abs(v['deviation']) for v in rel['rational'].values()):.1e}, residual {rel['relative_residual']:.1e})")
    write(HERE/'results'/'identity_scan.json', out)


if __name__ == '__main__':
    main()
