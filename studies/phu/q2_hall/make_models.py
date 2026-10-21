"""Generate the Phase 1 extra development models and the fresh held-out set, once each.

python make_models.py   (from this folder; refuses to overwrite either output file)

Same sampler and parameter ranges as studies/phu/q1_exact_geometry/generate_heldout.py
(H1-H8 ranges; the mass m chosen per category). Only spectra and Chern numbers
are computed here: no label, feature or fit is evaluated on these models.
"""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'q1_exact_geometry'))
from generate_heldout import sample, critical_masses, characterize, CONFIG as Q1_CONFIG  # noqa: E402
from study import KEYS, read, write  # noqa: E402

CONFIG = read(HERE/'config.json')


def draw(spec, ranges, n):
    rng = np.random.default_rng(spec['seed'])
    models, attempts = [], 0
    for category in spec['categories']:
        for _ in range(category['count']):
            while True:
                attempts += 1
                p = sample(rng, ranges)
                crit = critical_masses(p)
                if category['name'] == 'normal_gap':
                    p['m'] = round(float(rng.uniform(*category['m_range'])), 4)
                elif category['name'] == 'small_gap':
                    p['m'] = round(crit[-1]+rng.uniform(*category['gap_target'])/(2*p['s']), 4)
                else:
                    low, high = crit[-2], crit[-1]
                    p['m'] = round(float(low+(high-low)*rng.uniform(0.25, 0.75)), 4)
                info = characterize(p, n)
                ok = info['min_gap'] >= category['min_gap_floor']
                ok = ok and (abs(abs(info['chern'])-1) < 1e-6 if category['name'] == 'chern' else abs(info['chern']) < 1e-6)
                if category['name'] == 'small_gap':
                    ok = ok and info['min_gap'] <= category['gap_target'][1]+1e-9
                if ok:
                    break
            models.append(dict(case_id=f"{spec['prefix']}{len(models)+1}", category=category['name'],
                               **{k: p[k] for k in KEYS}, characterization=info))
    return dict(seed=spec['seed'], N=n, attempts=attempts, models=models,
                note='Generated before any label, feature or fit was evaluated on these models.')


def main():
    ranges = Q1_CONFIG['heldout']['ranges']
    for key in ('extra_development', 'heldout'):
        spec = CONFIG['models'][key]
        out = HERE/spec['file']
        if out.exists():
            print(f'{out.name} exists; skipped (generated once)')
            continue
        result = draw(spec, ranges, 256)
        write(out, result)
        for m in result['models']:
            print(m['case_id'], m['category'], {k: round(v, 4) if isinstance(v, float) else v for k, v in m['characterization'].items()})


if __name__ == '__main__':
    main()
