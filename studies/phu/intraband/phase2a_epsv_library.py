"""Phase 2a, Task D2: the two retry libraries in the (eps^V, Delta) basis: rank test and freeze before fitting.

python phase2a_epsv_library.py   (from this folder; writes results/library_rank_epsV.json and library_frozen_epsV.json)

Same rules R1-R6 and the same pivot preference as library_rank.py, with d^m eps^V in place of
d^m eps^C (same span). Libraries: n3_xy (target of the q^3 coefficient of Im[F_xy]) and n4_xx.
"""
import sys
import numpy as np
from common import HERE, grid, write, development_models, make_model
from qgeom.geometry.projector_jets import model_jets, multi_indices
from qgeom.geometry.intraband_library import generate_intraband_library, intraband_context, design_matrix
from library_rank import preference, TARGETS, TOL, N
sys.path.insert(0, str(HERE.parent/'q2_hall'))
from rank_test import relations  # noqa: E402

LIBS = ('n3_xy', 'n4_xx')


def main():
    libraries = {name: generate_intraband_library(TARGETS[name], band_energy='epsV') for name in LIBS}
    blocks = {name: [] for name in LIBS}
    for p in development_models().values():
        k = grid(N).reshape(-1, 2)
        jets = model_jets(make_model(p), k, {}, multi_indices(2, 5))
        e, u = np.linalg.eigh(jets[()])
        context = intraband_context(e, u, jets)
        for name, columns in libraries.items():
            blocks[name].append(design_matrix(columns, context))
    rank_out, frozen = {}, {}
    for name, columns in libraries.items():
        names = [c.name for c in columns]
        x = np.concatenate(blocks[name])
        scales = np.sqrt(np.mean(x*x, axis=0))
        _, s, vt = np.linalg.svd(x/scales, full_matrices=False)
        rel_s = s/s[0]
        null = vt[rel_s < TOL].T/scales[:, None]
        order = sorted(range(len(names)), key=lambda j: (-preference(columns[j]), -j))
        found, pivots = relations(null, names, order) if null.size else ([], [])
        keep = [names[j] for j in range(len(names)) if j not in pivots]
        rank_out[name] = dict(columns=len(names), rank=len(names)-len(found), relations=found, dropped=[names[j] for j in pivots],
                              gap=[float(rel_s[len(names)-len(found)-1]), float(rel_s[len(names)-len(found)])] if found else None)
        frozen[name] = dict(target=TARGETS[name], band_energy='epsV', generated=len(names), dropped=rank_out[name]['dropped'], columns=keep)
        print(name, 'columns', len(names), 'relations', len(found), 'kept', len(keep), 'gap', rank_out[name]['gap'])
    write(HERE/'results'/'library_rank_epsV.json', rank_out)
    write(HERE/'library_frozen_epsV.json', dict(note='Frozen before any fit (Phase 2a, Task D2).', libraries=frozen))


if __name__ == '__main__':
    main()
