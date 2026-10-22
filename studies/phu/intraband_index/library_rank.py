"""Phase 2b Task B: rank and exact-relation test of the index-form libraries for C0-C4 (geometry and energies only).

python library_rank.py [orders]   (from this folder; default 0 1 2 3 4; writes results/library_rank.json)

Columns: qgeom.geometry.index_library (one library per order n, all components (i, j, alpha) as rows).
Data: development models only, 2D (PHU_A1-A12, N = 16) and 3D (PHU_B1-B6, N = 6), evaluated separately.
Columns are RMS-scaled; null vectors are the right singular vectors with scaled singular value < TOL.

Relations, in three groups:
 1. general:   null space of the 3D data without Re[Q]/Im[Q] (ReQ5/ImQ5) columns. Pivot (dropped
               column) preference, user's decision D2: Lambda_tilde, then Lambda, then products of two
               or more forms, then single forms, then pure energy columns; later columns first.
 2. Q5:        the rest of the 3D null space (relations that need ReQ5/ImQ5 columns). Reported with a
               TENTATIVE pivot on a ReQ5/ImQ5 column; the canonical basis is the user's decision.
 3. 2D-only:   null space of the 2D data on the columns kept after groups 1 and 2.
Diagnostics: the 3D nullity on n = 3 models only and on n = 4 models only (a relation found on all
3D models must hold on both).
"""
import sys
import numpy as np
from common import HERE, models, TwoEnergyModel, grid, write
from qgeom.geometry.index_library import generate_index_library, index_context, components, design_matrix
from fractions import Fraction

TOL = 1e-10
MAX_DENOMINATOR = 2000
GRID = {2: 16, 3: 6}
Q5 = {'ReQ5', 'ImQ5'}


def preference(column):
    forms = column.forms
    if forms & Q5:
        return 5
    if 'Lambda_tilde' in forms:
        return 4
    if 'Lambda' in forms:
        return 3
    return 2 if len(column.pattern[1]) > 1 else 1 if forms else 0


def matrices(columns, n, which):
    out = {}
    for cid, p in models(which).items():
        d = p['dimension']
        model = TwoEnergyModel(p)
        k = grid(GRID[d], d).reshape(-1, d)
        out[cid] = (p['bands'], design_matrix(columns, index_context(model, k), components(d, n, columns[0].parity)))
    return out


def null_space(x, cols):
    sub = x[:, cols]
    scales = np.sqrt(np.mean(sub*sub, axis=0))
    _, s, vt = np.linalg.svd(sub/scales, full_matrices=False)
    rel = s/s[0]
    null = vt[rel < TOL]/scales[None, :]
    rank = int((rel >= TOL).sum())
    gap = [float(rel[rank-1]), float(rel[rank])] if rank < len(cols) else [float(rel[-1]), None]
    full = np.zeros((null.shape[0], x.shape[1]))
    full[:, cols] = null
    return full, rank, gap, float(rel[0]/rel[rank-1])


def reduce_rows(basis, order, fixed=()):
    """Row-reduce relation vectors; pivot on the first column of `order` that has weight in the row."""
    basis = basis.copy()
    pivots = list(fixed)
    for r, j in enumerate(fixed):                 # rows already reduced: clear their pivots from the new rows
        for s in range(len(fixed), basis.shape[0]):
            basis[s] -= basis[s, j]*basis[r]
    for r in range(len(fixed), basis.shape[0]):
        row = basis[r]
        j = next(c for c in order if c not in pivots and abs(row[c]) > 1e-8*np.abs(row).max())
        pivots.append(j)
        basis[r] /= basis[r, j]
        for s in range(basis.shape[0]):
            if s != r:
                basis[s] -= basis[s, j]*basis[r]
    return basis, pivots


def describe(basis, pivots, columns, x, start):
    out = []
    for r in range(start, len(pivots)):
        j = pivots[r]
        terms = {c: -float(basis[r, c]) for c in range(len(columns)) if c != j and abs(basis[r, c]) > 1e-9}
        resid = x[:, j]-sum(v*x[:, c] for c, v in terms.items())
        fractions = {c: Fraction(v).limit_denominator(MAX_DENOMINATOR) for c, v in terms.items()}
        out.append(dict(dropped=columns[j].name, dropped_code=columns[j].code,
                        equals={columns[c].name: v for c, v in terms.items()},
                        equals_code={columns[c].code: v for c, v in terms.items()},
                        rational={columns[c].name: str(f) for c, f in fractions.items()},
                        max_fraction_deviation=max((abs(v-float(fractions[c])) for c, v in terms.items()), default=0.),
                        relative_residual=float(np.linalg.norm(resid)/np.linalg.norm(x[:, j])),
                        forms=sorted(set().union(columns[j].forms, *(columns[c].forms for c in terms)))))
    return out


def run(n):
    columns = generate_index_library(n)
    m3, m2 = matrices(columns, n, 'development_3d'), matrices(columns, n, 'development_2d')
    x3 = np.concatenate([x for _, x in m3.values()])
    x2 = np.concatenate([x for _, x in m2.values()])
    allc = list(range(len(columns)))
    order = sorted(allc, key=lambda j: (-preference(columns[j]), -j))
    nonq5 = [j for j in allc if not columns[j].forms & Q5]
    zero3 = [columns[j].code for j in allc if not np.any(x3[:, j])]
    zero2 = [columns[j].code for j in allc if not np.any(x2[:, j])]
    if zero3:
        raise ArithmeticError(f'identically zero 3D columns: {zero3}')
    # 1. general relations without Q5
    n1, rank1, gap1, _ = null_space(x3, nonq5)
    b1, p1 = reduce_rows(n1, [j for j in order if j in nonq5]) if len(n1) else (n1, [])
    general = describe(b1, p1, columns, x3, 0)
    # 2. relations needing Q5: complement of n1 in the full 3D null space
    nfull, rank3, gap3, _ = null_space(x3, allc)
    if len(n1):
        q, _ = np.linalg.qr(n1.T)
        comp = nfull-(nfull@q)@q.T
        u, s, vt = np.linalg.svd(comp, full_matrices=False)
        comp = vt[:len(nfull)-len(n1)] if len(nfull) > len(n1) else np.zeros((0, len(columns)))
    else:
        comp = nfull
    q5_order = [j for j in order if columns[j].forms & Q5]+[j for j in order if not columns[j].forms & Q5]
    stacked = np.concatenate([b1, comp]) if len(comp) else b1
    b2, p2 = reduce_rows(stacked, q5_order, fixed=p1) if len(comp) else (b1, p1)
    q5 = describe(b2, p2, columns, x3, len(p1))
    for rel in q5:
        rel['pivot'] = 'TENTATIVE (ReQ5/ImQ5 column dropped); canonical basis is the user decision'
    # 3. 2D-only relations on the kept columns (columns that vanish identically in 2D are relations "column = 0")
    kept = [j for j in allc if j not in p2]
    nonzero2 = [j for j in kept if np.any(x2[:, j])]
    n3, rank2, gap2, _ = null_space(x2, nonzero2)
    b3, p3 = reduce_rows(n3, [j for j in order if j in nonzero2]) if len(n3) else (n3, [])
    only2d = [dict(dropped=columns[j].name, dropped_code=columns[j].code, equals={}, equals_code={}, rational={},
                   max_fraction_deviation=0., relative_residual=0., forms=sorted(columns[j].forms),
                   note='identically zero in 2D') for j in kept if j not in nonzero2]
    only2d += describe(b3, p3, columns, x2, 0)
    p3 = p3+[j for j in kept if j not in nonzero2]
    # diagnostics: per band count, 3D
    per_n = {}
    for bands in (3, 4):
        xb = np.concatenate([x for b, x in m3.values() if b == bands])
        per_n[bands] = len(columns)-null_space(xb, allc)[1]
    s_keep = np.linalg.svd(x3[:, kept]/np.sqrt(np.mean(x3[:, kept]**2, axis=0)), compute_uv=False)
    final = [j for j in kept if j not in p3]
    print(f'C{n}: {len(columns)} columns; 3D rank {rank3} (gap {gap3}); general relations {len(general)}, '
          f'Q5 relations {len(q5)}, 2D-only {len(only2d)} (2D gap {gap2}); nullity n=3/4 only {per_n}', flush=True)
    return dict(n=n, parity=columns[0].parity, columns=len(columns), names=[c.name for c in columns],
                codes=[c.code for c in columns], rows_3d=int(x3.shape[0]), rows_2d=int(x2.shape[0]),
                rank_3d=rank3, gap_3d=gap3, rank_3d_without_Q5=rank1, gap_3d_without_Q5=gap1,
                nullity_3d_by_bands={str(b): v for b, v in per_n.items()}, rank_2d_on_kept=rank2, gap_2d_on_kept=gap2,
                identically_zero_in_2d=zero2,
                general_relations=general, q5_relations=q5, relations_2d_only=only2d,
                kept_after_3d=[columns[j].code for j in kept], kept_condition_number_3d=float(s_keep[0]/s_keep[-1]),
                independent_in_2d=[columns[j].code for j in final])


def main():
    orders = [int(a) for a in sys.argv[1:]] or [0, 1, 2, 3, 4]
    path = HERE/'results'/'library_rank.json'
    out = {}
    if path.exists():
        from common import read
        out = read(path)
    for n in orders:
        out[f'C{n}'] = run(n)
        write(path, out)


if __name__ == '__main__':
    main()
