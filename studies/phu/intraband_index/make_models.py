"""Generate the Phase 2b two-energy models once (development 2D and 3D, fresh held-out, two-band).

python make_models.py   (from this folder; refuses to overwrite existing files)

Each model is H = eps^C 1 - Delta P (studies/phu/common/two_energy_model.py): P is the lowest band of
fourier_model.random_model(n, h0_seed, h0_spread, d); eps^V and Delta are independent random Fourier
scalars; Delta is shifted so that its grid minimum equals delta_min. Categories:
  normal:      delta_min in [0.5, 1.0], gap of H0 >= 0.4 (2D) or >= 0.25 (3D);
  small_delta: delta_min in [0.03, 0.06], gap of H0 as for normal;
  small_p_gap: delta_min in [0.5, 1.0], gap of H0 in [0.05, 0.12] (P varies fast).
Only spectra of H0, the range of Delta and (2D) the lattice Chern number of P are computed; no label,
feature or fit.
"""
import numpy as np
from common import HERE, write
from two_energy_model import random_parameters, characterize, TwoEnergyModel
from general_two_band import lattice_chern

SPECS = {
    'development_2d.json': dict(seed=20261027, prefix='PHU_A', dimension=2, groups=[
        (3, [('normal', 4), ('small_delta', 1), ('small_p_gap', 1)]),
        (4, [('normal', 4), ('small_delta', 1), ('small_p_gap', 1)])]),
    'development_3d.json': dict(seed=20261028, prefix='PHU_B', dimension=3, groups=[
        (3, [('normal', 2), ('small_delta', 1)]), (4, [('normal', 2), ('small_delta', 1)])]),
    'heldout.json': dict(seed=20261029, prefix='PHU_W', dimension=2, groups=[
        (3, [('normal', 1), ('small_delta', 1), ('small_p_gap', 1)]),
        (4, [('normal', 1), ('small_delta', 1), ('small_p_gap', 1)])]),
    'two_band.json': dict(seed=20261030, prefix='PHU_N', dimension=2, groups=[
        (2, [('normal', 2), ('small_delta', 1), ('small_p_gap', 1)])]),
}


def draw(rng, bands, dimension, category):
    normal_gap = 0.4 if dimension == 2 else 0.25
    while True:
        delta_min = rng.uniform(0.03, 0.06) if category == 'small_delta' else rng.uniform(0.5, 1.0)
        spread = rng.uniform(0.8, 2.0) if category == 'small_p_gap' else rng.uniform(2.5, 4.0)
        p = random_parameters(rng, bands, dimension, int(rng.integers(10**9)), spread, delta_min)
        info = characterize(p)
        ok = 0.05 <= info['p_gap'] <= 0.12 if category == 'small_p_gap' else info['p_gap'] >= normal_gap
        if ok:
            if dimension == 2:
                info['chern_P'] = lattice_chern(TwoEnergyModel(p), 64)
            return p, info


def main():
    for file, spec in SPECS.items():
        out = HERE/file
        if out.exists():
            print(f'{file} exists; skipped (generated once)')
            continue
        rng = np.random.default_rng(spec['seed'])
        models = []
        for bands, categories in spec['groups']:
            for category, count in categories:
                for _ in range(count):
                    p, info = draw(rng, bands, spec['dimension'], category)
                    models.append(dict(case_id=f"{spec['prefix']}{len(models)+1}", category=category, **p,
                                       characterization=info))
                    print(models[-1]['case_id'], bands, category, {a: round(b, 4) for a, b in info.items()}, flush=True)
        write(out, dict(seed=spec['seed'], models=models,
                        note='Generated before any label, feature or fit was evaluated on these models.'))


if __name__ == '__main__':
    main()
