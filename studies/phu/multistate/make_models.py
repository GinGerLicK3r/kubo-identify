"""Generate the Phase 3 model sets once (development, fresh held-out, two-band).

python make_models.py   (from this folder; refuses to overwrite existing files)

Each model is a random non-degenerate n x n Fourier Hamiltonian (studies/phu/common/multiband_model.py).
Onsite levels are spaced by `spacing`, i.e. spread = spacing (n - 1)/2. Categories, by the smallest
adjacent gap min_k (eps^{alpha+1} - eps^alpha) on the gap grid (2D N = 64, 3D N = 24):
  normal:    smallest adjacent gap >= 0.30 (2D) or >= 0.20 (3D);
  small_gap: smallest adjacent gap in [0.04, 0.10], the other adjacent gaps >= 0.15.
Only spectra and (2D) lattice Chern numbers of each band are computed; no geometric form, word or label.
The held-out set is not read again until Phase 3b Task I.
"""
import numpy as np
from common import HERE, write, build, adjacent_gaps
from multiband_model import random_parameters, lattice_chern

SPECS = {
    'development.json': dict(seed=20261101, prefix='PHU_M', groups=[
        (2, 3, [('normal', 3), ('small_gap', 1)]), (2, 4, [('normal', 3), ('small_gap', 1)]),
        (3, 3, [('normal', 2), ('small_gap', 1)]), (3, 4, [('normal', 2), ('small_gap', 1)])]),
    'heldout.json': dict(seed=20261102, prefix='PHU_H', groups=[
        (2, 3, [('normal', 2), ('small_gap', 1)]), (2, 4, [('normal', 2), ('small_gap', 1)]),
        (3, 3, [('normal', 1), ('small_gap', 1)]), (3, 4, [('normal', 1), ('small_gap', 1)])]),
    'two_band.json': dict(seed=20261103, prefix='PHU_T', groups=[
        (2, 2, [('normal', 3), ('small_gap', 1)])]),
    # Added for Task D/E only (label-free rank tests): with n = 5 every group of up to three fixed bands
    # has at least two further bands, so relations that hold only for n = 4 can be told apart.
    'development_n5.json': dict(seed=20261107, prefix='PHU_F', groups=[
        (2, 5, [('normal', 2)]), (3, 5, [('normal', 2)])]),
}


def draw(rng, bands, dimension, category):
    normal = 0.30 if dimension == 2 else 0.20
    while True:
        spacing = rng.uniform(1.5, 3.0) if category == 'normal' else rng.uniform(0.6, 2.0)
        hopping = rng.uniform(0.2, 0.4) if dimension == 2 else rng.uniform(0.15, 0.3)
        p = random_parameters(rng, bands, dimension, spacing*(bands-1)/2, hopping)
        gaps = adjacent_gaps(build(p), dimension)
        ok = (min(gaps) >= normal if category == 'normal' else
              0.04 <= min(gaps) <= 0.10 and sorted(gaps)[1:] == [g for g in sorted(gaps)[1:] if g >= 0.15])
        if ok:
            info = dict(adjacent_gaps=gaps, min_gap=min(gaps), spacing=float(spacing))
            if dimension == 2:
                info['chern'] = [lattice_chern(build(p), b, 128) for b in range(bands)]
            return p, info


def main():
    for file, spec in SPECS.items():
        out = HERE/file
        if out.exists():
            print(f'{file} exists; skipped (generated once)')
            continue
        rng = np.random.default_rng(spec['seed'])
        models = []
        for dimension, bands, categories in spec['groups']:
            for category, count in categories:
                for _ in range(count):
                    p, info = draw(rng, bands, dimension, category)
                    models.append(dict(case_id=f"{spec['prefix']}{len(models)+1}", category=category, **p,
                                       characterization=info))
                    print(models[-1]['case_id'], dimension, bands, category,
                          [round(g, 3) for g in info['adjacent_gaps']], info.get('chern'), flush=True)
        write(out, dict(seed=spec['seed'], models=models,
                        note='Generated before any geometric form, word or label was evaluated on these models.'))


if __name__ == '__main__':
    main()
