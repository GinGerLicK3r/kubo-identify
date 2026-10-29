"""Generate the Phase 4a model sets once (n = 6 development models and a fresh held-out set, n = 4, 5, 6).

python make_models.py   (from this folder; refuses to overwrite existing files)

Same model class as Phase 3a (studies/phu/common/multiband_model.py, studies/phu/multistate/make_models.py):
random non-degenerate n x n Fourier Hamiltonians, onsite levels spaced by `spacing`. Categories, by the
smallest adjacent gap min_k (eps^{alpha+1} - eps^alpha) on the gap grid (2D N = 64, 3D N = 24):
  normal:    smallest adjacent gap >= 0.30 (2D) or >= 0.20 (3D);
  small_gap: smallest adjacent gap in [0.04, 0.10], the other adjacent gaps >= 0.15;
  chern:     2D, normal gaps (>= 0.30), and at least one band with a nonzero lattice Chern number
             (Phase 3b addendum M3). Larger hopping (0.5-1.0) against the spacing (1.0-2.0) produces band
             inversions; plain rejection sampling, no seeded construction.
Only spectra and (2D) lattice Chern numbers are computed; no geometric form, word or label.
The held-out set is not read again until Phase 4a Task G (held-out step), after the trace-level result is frozen.
"""
import numpy as np
from common import HERE, write, build, adjacent_gaps
from multiband_model import random_parameters, lattice_chern

SPECS = {
    'development_4a.json': dict(seed=20261128, prefix='PHU_S', groups=[
        (2, 6, [('normal', 2), ('chern', 2), ('small_gap', 1)]),
        (3, 6, [('normal', 1), ('small_gap', 1)])]),
    'heldout_4a.json': dict(seed=20261129, prefix='PHU_V', groups=[
        (2, 4, [('normal', 1)]), (2, 5, [('chern', 1), ('small_gap', 1)]), (2, 6, [('normal', 1), ('chern', 1)]),
        (3, 4, [('normal', 1)]), (3, 5, [('normal', 1)]), (3, 6, [('normal', 1), ('small_gap', 1)])]),
}


def draw(rng, bands, dimension, category):
    normal = 0.30 if dimension == 2 else 0.20
    while True:
        if category == 'chern':
            spacing, hopping = rng.uniform(1.0, 2.0), rng.uniform(0.5, 1.0)
        else:
            spacing = rng.uniform(1.5, 3.0) if category == 'normal' else rng.uniform(0.6, 2.0)
            hopping = rng.uniform(0.2, 0.4) if dimension == 2 else rng.uniform(0.15, 0.3)
        p = random_parameters(rng, bands, dimension, spacing*(bands-1)/2, hopping)
        gaps = adjacent_gaps(build(p), dimension)
        ok = (min(gaps) >= normal if category in ('normal', 'chern') else
              0.04 <= min(gaps) <= 0.10 and sorted(gaps)[1:] == [g for g in sorted(gaps)[1:] if g >= 0.15])
        if not ok:
            continue
        info = dict(adjacent_gaps=gaps, min_gap=min(gaps), spacing=float(spacing))
        if dimension == 2:
            info['chern'] = [lattice_chern(build(p), b, 128) for b in range(bands)]
            if category == 'chern' and not any(abs(c) > 0.5 for c in info['chern']):
                continue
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
                          [round(g, 3) for g in info['adjacent_gaps']],
                          [round(c, 3) for c in info.get('chern', [])], flush=True)
        write(out, dict(seed=spec['seed'], models=models,
                        note='Generated before any geometric form, word or label was evaluated on these models.'))


if __name__ == '__main__':
    main()
