"""Linearly independent components of ReQ5 and ImQ5 over two-band models (Phase 2, Task B1).

python rank5_components.py   (from this folder; writes results/rank5_components.json)

Components (a, ijkl), a in {x, y}, ijkl sorted: 10 for each form. They are evaluated on the 22
two-band development models (N = 48), RMS-scaled, and the scaled singular values reported.
"""
import itertools
import numpy as np
from common import HERE, S2Model, grid, write, s2_development_models as development_models
from qgeom.geometry.projector_jets import model_jets, projector_jets, multi_indices
from qgeom.geometry.hermitian_forms import hermitian_form

COMPONENTS = [(a,)+s for a in (0, 1) for s in itertools.combinations_with_replacement((0, 1), 4)]
NAMES = [f"{'xy'[c[0]]},{''.join('xy'[x] for x in c[1:])}" for c in COMPONENTS]


def main():
    rows = {'ReQ5': [], 'ImQ5': []}
    for p in development_models().values():
        k = grid(48).reshape(-1, 2)
        jets = model_jets(S2Model(p), k, {}, multi_indices(2, 4))
        e, u = np.linalg.eigh(jets[()])
        pj = projector_jets(e, u, jets, 0, multi_indices(2, 4))
        for form in rows:
            rows[form].append(np.stack([hermitian_form(form, pj, c) for c in COMPONENTS], -1))
    out = {}
    for form, blocks in rows.items():
        x = np.concatenate(blocks)
        s = np.linalg.svd(x/np.sqrt(np.mean(x*x, axis=0)), compute_uv=False)
        rel_s = s/s[0]
        out[form] = dict(components=NAMES, scaled_singular_values=rel_s.tolist(),
                         rank={str(t): int(np.sum(rel_s > t)) for t in (1e-12, 1e-10, 1e-8, 1e-6)}, rows=int(x.shape[0]))
        print(form, out[form]['rank'], ['%.1e' % v for v in rel_s])
    write(HERE/'results'/'rank5_components.json', out)


if __name__ == '__main__':
    main()
