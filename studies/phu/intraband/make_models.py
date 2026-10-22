"""Generate the Phase 2 general two-band models once: 12 development and 6 fresh held-out.

python make_models.py   (from this folder; refuses to overwrite existing files)

For each model: draw random first/second-neighbour coefficients (general_two_band.py), then scan
the sigma_z mass m in [-6, 6] (step 0.02) for the minimum gap (N = 128 grid) and the lattice
Chern number (N = 64), and pick m at random among the values that fit the category:
  normal_gap: C = 0, min gap >= 1.0;   small_gap: C = 0, 0.15 <= min gap <= 0.3;
  chern_plus / chern_minus: C = +1 / -1, min gap >= 0.3.
Only spectra and Chern numbers are computed; no label, feature or fit.
"""
import numpy as np
from common import HERE, write
from general_two_band import GeneralTwoBand, random_coefficients, lattice_chern, min_gap

SPECS = {
    'development_general.json': dict(seed=20261025, prefix='PHU_G', categories=[
        ('normal_gap', 4), ('small_gap', 4), ('chern_plus', 2), ('chern_minus', 2)]),
    'heldout.json': dict(seed=20261026, prefix='PHU_Z', categories=[
        ('normal_gap', 2), ('small_gap', 2), ('chern_plus', 1), ('chern_minus', 1)]),
}
MASSES = np.round(np.arange(-6, 6.0001, 0.02), 4)


def accepts(category, gap, chern):
    c = round(chern)
    if abs(chern-c) > 1e-6:
        return False
    if category == 'normal_gap':
        return c == 0 and gap >= 1.0
    if category == 'small_gap':
        return c == 0 and 0.15 <= gap <= 0.3
    return gap >= 0.3 and c == (1 if category == 'chern_plus' else -1)


def draw(rng, category):
    while True:
        coefficients = random_coefficients(rng)
        candidates = []
        for m in MASSES:
            model = GeneralTwoBand(dict(coefficients=coefficients, m=float(m)))
            gap = min_gap(model, 64)
            if category == 'small_gap' and not 0.1 <= gap <= 0.4:
                continue
            if category == 'normal_gap' and gap < 0.9:
                continue
            if category.startswith('chern') and gap < 0.25:
                continue
            candidates.append(float(m))
        rng.shuffle(candidates)
        for m in candidates[:40]:
            model = GeneralTwoBand(dict(coefficients=coefficients, m=m))
            gap, chern = min_gap(model, 128), lattice_chern(model, 64)
            if accepts(category, gap, chern):
                return dict(coefficients=coefficients, m=m), dict(min_gap=gap, chern=chern)


def main():
    for file, spec in SPECS.items():
        out = HERE/file
        if out.exists():
            print(f'{file} exists; skipped (generated once)')
            continue
        rng = np.random.default_rng(spec['seed'])
        models = []
        for category, count in spec['categories']:
            for _ in range(count):
                params, info = draw(rng, category)
                models.append(dict(case_id=f"{spec['prefix']}{len(models)+1}", category=category, family='general_two_band',
                                   **params, characterization=info))
                print(models[-1]['case_id'], category, info)
        write(out, dict(seed=spec['seed'], models=models,
                        note='Generated before any label, feature or fit was evaluated on these models.'))


if __name__ == '__main__':
    main()
