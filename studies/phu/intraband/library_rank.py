"""Phase 2 Task D: rank and exact-relation test of the intraband libraries (q || x targets).

python library_rank.py   (from this folder; writes results/library_rank.json; geometry and energies only)

Targets: F^(n)_{ij,x...x}, n = 0..4, ij in {xx, xy, yy} (Re and Im of the xy component share a
library). Columns from qgeom.geometry.intraband_library (rules R1-R6) are evaluated on the 34
two-band development models (22 S2 + PHU_G1-G12, N = 32), RMS-scaled, and null vectors (scaled
singular values < 1e-10) row-reduced into relations "dropped column = sum c_j column_j".
Pivot preference (dropped first), user's decision of 2026-10-22: ReQ5/ImQ5 components wherever a
relation allows, then Lambda_tilde (and its derivatives), then Lambda, then products of two or more
blocks, then single blocks. Relations involving ReQ5/ImQ5 are flagged in the output.
python library_rank.py --s2-only reproduces the first (S2-only) run, which exposed the
S2-family identities d_x^3 H = -d_x H.
"""
import sys
import numpy as np
from common import HERE, grid, write, development_models, s2_development_models, make_model
from qgeom.geometry.projector_jets import model_jets, multi_indices
from qgeom.geometry.intraband_library import generate_intraband_library, intraband_context, design_matrix
sys.path.insert(0, str(HERE.parent/'q2_hall'))
from rank_test import relations  # noqa: E402

N = 32
TOL = 1e-10
TARGETS = {f'n{n}_{"xy"[i]}{"xy"[j]}': (i, j)+(0,)*n for n in range(5) for i, j in ((0, 0), (0, 1), (1, 1))}
Q5 = ('ReQ5', 'ImQ5')


def preference(column):
    forms = {b.form for b in column.geometry}
    if forms & set(Q5):
        return 5
    if 'Lambda_tilde' in forms:
        return 4
    if 'Lambda' in forms:
        return 3
    return 2 if len(column.geometry) > 1 else 1


def main():
    libraries = {name: generate_intraband_library(target) for name, target in TARGETS.items()}
    blocks = {name: [] for name in TARGETS}
    models = s2_development_models() if '--s2-only' in sys.argv else development_models()
    for p in models.values():
        k = grid(N).reshape(-1, 2)
        jets = model_jets(make_model(p), k, {}, multi_indices(2, 5))
        e, u = np.linalg.eigh(jets[()])
        context = intraband_context(e, u, jets)
        for name, columns in libraries.items():
            blocks[name].append(design_matrix(columns, context))
    out = {}
    for name, columns in libraries.items():
        names = [c.name for c in columns]
        x = np.concatenate(blocks[name])
        scales = np.sqrt(np.mean(x*x, axis=0))
        _, s, vt = np.linalg.svd(x/scales, full_matrices=False)
        rel_s = s/s[0]
        null = vt[rel_s < TOL].T/scales[:, None]
        order = sorted(range(len(names)), key=lambda j: (-preference(columns[j]), -j))
        found, pivots = relations(null, names, order) if null.size else ([], [])
        for rel, j in zip(found, pivots):
            resid = x[:, j]-sum(c*x[:, names.index(m)] for m, c in rel['equals'].items())
            rel['relative_residual'] = float(np.linalg.norm(resid)/np.linalg.norm(x[:, j]))
            rel['involves_Q5'] = any(q in m for m in [rel['dropped']]+list(rel['equals']) for q in Q5)
        rank = len(names)-len(found)
        keep = [j for j in range(len(names)) if j not in pivots]
        s_keep = np.linalg.svd(x[:, keep]/scales[keep], compute_uv=False)
        out[name] = dict(target=TARGETS[name], columns=len(names), rank=rank, rows=int(x.shape[0]),
                         condition_number=float(s[0]/s[-1]), kept_condition_number=float(s_keep[0]/s_keep[-1]),
                         gap=[float(rel_s[rank-1]), float(rel_s[rank])] if found else None,
                         relations=found, dropped=[names[j] for j in pivots],
                         relations_involving_Q5=sum(r['involves_Q5'] for r in found), names=names)
        print(f"{name:7s} cols {len(names):4d} rank {rank:4d} relations {len(found):3d} (Q5: {out[name]['relations_involving_Q5']:3d})"
              f" kept cond {out[name]['kept_condition_number']:.2e} gap {out[name]['gap']}")
    write(HERE/'results'/('library_rank_s2_only.json' if '--s2-only' in sys.argv else 'library_rank.json'), out)


if __name__ == '__main__':
    main()
