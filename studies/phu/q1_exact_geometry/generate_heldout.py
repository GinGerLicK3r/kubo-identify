"""Generate the fresh held-out Hamiltonians once, from a fixed seed, before any evaluation.

Only spectra and Berry curvature are computed here (to classify gap and Chern
number); no Kubo label, feature or fit is touched. Output: heldout.json.
Run once: python generate_heldout.py   (refuses to overwrite heldout.json)
"""
import numpy as np
from qgeom.core.domain import periodic_grid
from qgeom.geometry.projector_jets import projector_jets
from qgeom.geometry.hermitian_forms import hermitian_form
from study import HERE, KEYS, jets, chern_number, read, write

CONFIG = read(HERE/'config.json')


def critical_masses(p):
    """Masses at which d vanishes at a time-reversal point: m = -(zx cos kx + zy cos ky + zm cos(kx+ky))."""
    zx, zy, zm = p['zx'], p['zy'], p['zm']
    return sorted([-(zx+zy+zm), zx-zy+zm, -zx+zy+zm, zx+zy-zm])


def characterize(p, n):
    x, y = periodic_grid(n)
    h = jets(x, y, p)
    e, u = np.linalg.eigh(h[()])
    omega = hermitian_form('Omega', projector_jets(e, u, h, 0, [(0,), (1,)]), 'xy')
    return dict(min_gap=float((e[..., 1]-e[..., 0]).min()), chern=chern_number(omega, n),
                insulating_at_mu0=bool(e[..., 0].max() < 0 < e[..., 1].min()))


def sample(rng, ranges):
    p = {}
    for key in KEYS:
        if key == 'm':
            continue
        low, high = ranges[key]['magnitude']
        sign = rng.choice((-1., 1.)) if ranges[key]['random_sign'] else 1.
        p[key] = round(float(sign*rng.uniform(low, high)), 4)
    return p


def main():
    spec = CONFIG['heldout']
    out = HERE/spec['file']
    if out.exists():
        raise SystemExit(f'{out.name} already exists; held-out models are generated once')
    rng = np.random.default_rng(spec['seed'])
    n = CONFIG['N']
    models, attempts = [], 0
    for category in spec['categories']:
        for number in range(category['count']):
            while True:
                attempts += 1
                p = sample(rng, spec['ranges'])
                crit = critical_masses(p)
                if category['name'] == 'normal_gap':
                    p['m'] = round(float(rng.uniform(*category['m_range'])), 4)
                elif category['name'] == 'small_gap':
                    target = rng.uniform(*category['gap_target'])
                    p['m'] = round(crit[-1]+target/(2*p['s']), 4)
                else:  # chern: between the two largest critical masses, away from both
                    low, high = crit[-2], crit[-1]
                    p['m'] = round(float(low+(high-low)*rng.uniform(0.25, 0.75)), 4)
                info = characterize(p, n)
                ok = info['min_gap'] >= category['min_gap_floor']
                if category['name'] == 'chern':
                    ok = ok and abs(abs(info['chern'])-1) < 1e-6
                else:
                    ok = ok and abs(info['chern']) < 1e-6
                if category['name'] == 'small_gap':
                    ok = ok and info['min_gap'] <= category['gap_target'][1]+1e-9
                if ok:
                    break
            models.append(dict(case_id=f"{spec['prefix']}{len(models)+1}", category=category['name'],
                               **{k: p[k] for k in KEYS}, characterization=info))
    write(out, dict(seed=spec['seed'], N=n, attempts=attempts, models=models,
                    note='Generated before any label, feature or fit was evaluated on these models.'))
    for m in models:
        print(m['case_id'], m['category'], m['characterization'])


if __name__ == '__main__':
    main()
