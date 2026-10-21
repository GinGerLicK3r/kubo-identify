"""Task C: rank and exact-identity test of the generated Hall q_x^2 library, then freeze it.

python rank_test.py   (from this folder; writes results/rank_test.json and library_frozen.json)

Only library columns are evaluated (no labels). Columns are RMS-scaled over all
development rows; singular values below RELATION_TOL x the largest mark exact
linear relations. Relations are written as 'dropped column = sum c_j column_j'
by pivoting on the least preferred columns first (Lambda/Lambda_tilde, then
products of two blocks, then energy-weighted columns; g, Omega, their derivatives,
T and dT are kept as long as possible).
"""
import numpy as np
from qgeom.geometry.library_generator import generate_library
from qgeom.geometry.projector_jets import model_jets, multi_indices
from qgeom.geometry.library_generator import library_context
from data import HERE, CONFIG, development_models, columns_for, write, sha256, nearest_fraction
from fourier_model import random_model

RELATION_TOL = 1e-10
TARGET = (0, 0, 0, 1)


def preference(column):
    """Higher = dropped earlier."""
    forms = {b.form for b in column.geometry}
    if forms & {'Lambda', 'Lambda_tilde'}:
        return 3
    if len(column.geometry) > 1:
        return 2
    return 1 if column.energy else 0


def relations(null, names, order):
    """Row-reduce the null-space basis, pivoting on the most droppable columns."""
    basis = null.T.copy()          # rows: relation vectors over columns
    pivots = []
    for r in range(basis.shape[0]):
        candidates = [j for j in order if j not in pivots]
        j = max(candidates, key=lambda c: (abs(basis[r, c]) > 1e-8*np.max(np.abs(basis[r])), -order.index(c)))
        pivots.append(j)
        basis[r] /= basis[r, j]
        for s in range(basis.shape[0]):
            if s != r:
                basis[s] -= basis[s, j]*basis[r]
    out = []
    for r, j in enumerate(pivots):
        terms = {names[c]: -float(basis[r, c]) for c in range(len(names)) if c != j and abs(basis[r, c]) > 1e-9}
        out.append(dict(dropped=names[j], equals=terms,
                        rational={k: nearest_fraction(v) for k, v in terms.items()}))
    return out, pivots


def multiband_check(library, found, n=48):
    """Do the relations among energy-free columns also hold for 3- and 4-band models?"""
    out = {}
    names = [c.name for c in library]
    for nb, seed in ((3, 31), (4, 41)):
        model = random_model(nb, seed)
        k = np.stack(np.meshgrid(*(2*[-np.pi+2*np.pi*np.arange(n)/n]), indexing='ij'), axis=-1)
        jets = model_jets(model, k, {}, multi_indices(2, 3))
        e, u = np.linalg.eigh(jets[()])
        context = library_context(e, u, jets, projector_order=3)
        value = lambda name: np.asarray(library[names.index(name)].evaluate(context))
        out[f'{nb}-band'] = {rel['dropped']: float(np.linalg.norm(value(rel['dropped'])-sum(c*value(m) for m, c in rel['equals'].items()))
                                                   /np.linalg.norm(value(rel['dropped']))) for rel in found}
    return out


def main():
    library = generate_library(TARGET)
    names = [c.name for c in library]
    rows, gaps = [], {}
    for cid, p in development_models().items():
        x, gaps[cid] = columns_for(p, library, CONFIG['N_fit'])
        rows.append(x)
    x = np.concatenate(rows)
    scales = np.sqrt(np.mean(x*x, axis=0))
    z = x/scales
    _, s, vt = np.linalg.svd(z, full_matrices=False)
    rel_s = s/s[0]
    null = vt[rel_s < RELATION_TOL].T/scales[:, None]     # back to unscaled coefficients
    order = sorted(range(len(names)), key=lambda j: (-preference(library[j]), -j))
    found, pivots = relations(null, names, order) if null.size else ([], [])
    keep = [j for j in range(len(names)) if j not in pivots]
    # Verify every relation on the data itself.
    checks = []
    for rel, j in zip(found, pivots):
        resid = x[:, j]-sum(c*x[:, names.index(n)] for n, c in rel['equals'].items())
        checks.append(float(np.linalg.norm(resid)/np.linalg.norm(x[:, j])))
    z_keep = z[:, keep]
    s_keep = np.linalg.svd(z_keep, compute_uv=False)
    result = dict(target='K_A^(2), q || x, free indices {x,x,x,y}', columns=len(names), rows=int(x.shape[0]),
                  models=list(gaps), min_gaps=gaps, relation_tolerance=RELATION_TOL,
                  scaled_singular_values=rel_s.tolist(), condition_number=float(s[0]/s[-1]),
                  rank={str(t): int(np.sum(rel_s > t)) for t in (1e-14, 1e-12, 1e-10, 1e-8, 1e-6)},
                  relations=found, relation_residuals=checks, dropped=[names[j] for j in pivots],
                  kept_condition_number=float(s_keep[0]/s_keep[-1]), kept=len(keep),
                  multiband_relative_violation=multiband_check(library, found))
    write(HERE/'results'/'rank_test.json', result)
    frozen = dict(target=TARGET, generator='qgeom.geometry.library_generator.generate_library',
                  generated=names, dropped=[names[j] for j in pivots], columns=[names[j] for j in keep],
                  column_indices=keep, control_delta_powers=[-1, 0, 1],
                  control_columns=[f'{c.name}' for j in keep for c in generate_library(TARGET, delta_powers=(-1, 0, 1))
                                   if c.energy == library[j].energy and c.geometry == library[j].geometry],
                  note='Frozen before any fit or label evaluation.')
    write(HERE/'library_frozen.json', frozen)
    print('columns', len(names), 'rank', result['rank'], 'cond', f"{result['condition_number']:.3e}")
    for rel, c in zip(found, checks):
        print('RELATION', rel['dropped'], '=', {k: f"{v:+.12g}" for k, v in rel['equals'].items()}, f'(residual {c:.1e})')
    print('multiband', result['multiband_relative_violation'])
    print('kept', len(keep), 'cond', f"{result['kept_condition_number']:.3e}", 'library sha256', sha256(HERE/'library_frozen.json'))


if __name__ == '__main__':
    main()
