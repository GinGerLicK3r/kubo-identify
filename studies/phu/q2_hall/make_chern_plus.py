"""Generate fresh S2 models with Chern number C = +1, once (Phase 1b, Task D1 and Task C).

python make_chern_plus.py   (from this folder; refuses to overwrite chern_plus.json)

Same sampler and ranges as make_models.py. Every earlier Chern model had C = -1.
Reflecting d -> (-d_x, d_y, d_z), i.e. (tx, u) -> (-tx, -u), reverses the
orientation of the Bloch-sphere map and so flips C exactly; each model is
accepted only if the numerically computed C equals +1.
  PHU_P1: normal-gap C = +1 (used by the Task C identity checks)
  PHU_P2: normal-gap C = +1, PHU_P3: small-gap C = +1 (gap <= 0.3)
Only spectra and Chern numbers are computed here.
"""
import numpy as np
from make_models import sample, critical_masses, characterize, Q1_CONFIG, KEYS, HERE, write

SEED = 20261024
OUT = HERE/'chern_plus.json'


def draw(rng, kind):
    while True:
        p = sample(rng, Q1_CONFIG['heldout']['ranges'])
        p['tx'], p['u'] = -p['tx'], -p['u']
        crit = critical_masses(p)
        if kind == 'small_gap':
            p['m'] = round(crit[-1]-rng.uniform(0.15, 0.3)/(2*p['s']), 4)      # just inside the C != 0 window
        else:
            p['m'] = round(float(crit[-2]+(crit[-1]-crit[-2])*rng.uniform(0.25, 0.75)), 4)
        info = characterize(p, 256)
        ok = abs(info['chern']-1) < 1e-6 and info['min_gap'] >= 0.1
        if kind == 'small_gap':
            ok = ok and info['min_gap'] <= 0.3
        else:
            ok = ok and info['min_gap'] >= 0.5
        if ok:
            return p, info


def main():
    if OUT.exists():
        raise SystemExit('chern_plus.json exists; generated once')
    rng = np.random.default_rng(SEED)
    models = []
    for cid, kind in (('PHU_P1', 'chern'), ('PHU_P2', 'chern'), ('PHU_P3', 'small_gap')):
        p, info = draw(rng, kind)
        models.append(dict(case_id=cid, category=f'chern_plus_{kind}', **{k: p[k] for k in KEYS}, characterization=info))
        print(cid, kind, info)
    write(OUT, dict(seed=SEED, N=256, models=models,
                    note='Generated before any label, feature, identity or fit was evaluated on these models.'))


if __name__ == '__main__':
    main()
