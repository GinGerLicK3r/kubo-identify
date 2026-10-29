"""Phase 4a Task E (verification part): the third-order identities I0-I12 (conventions v12, Section 3) re-checked on the
new n = 6 development models PHU_S1-S7.

python e_verify.py   (from this folder) -> results/e_verify.json

Uses the Phase 3b checker unchanged (studies/phu/interband/t1_identities.py: check_model on 2D N = 6 / 3D N = 4 grids,
every ordered band choice and component; mp_checks, 60-digit smooth-gauge route for I0, I1 and the covariant form of Xi,
at 2 random points of one model per dimension). Error measure as there.
"""
import sys
import numpy as np
from common import HERE, models, write
sys.path.insert(1, str(HERE.parent/'interband'))
import t1_identities as t1  # noqa: E402


def main():
    rng = np.random.default_rng(20261131)
    per_model, mp_models, done = {}, {}, set()
    for case, p in models('development_4a').items():
        d, n = p['dimension'], p['bands']
        per_model[case] = dict(d=d, n=n, errors=t1.check_model(p))
        if d not in done:
            done.add(d)
            mp_models[case] = dict(d=d, n=n, errors=t1.mp_checks(p, rng))
        print(case, d, n, f"{max(per_model[case]['errors'].values()):.1e}", flush=True)
    summary = {}
    for src in (per_model, mp_models):
        for case, r in src.items():
            for name, err in r['errors'].items():
                key = f"{r['d']}D n = {r['n']}"
                s = summary.setdefault(name, {})
                s[key] = max(s.get(key, 0.), err)
    write(HERE/'results'/'e_verify.json', dict(summary=summary, worst={k: max(v.values()) for k, v in summary.items()},
                                              per_model=per_model, mp=mp_models))
    for k, v in summary.items():
        print(f'{max(v.values()):.1e}  {k}')


if __name__ == '__main__':
    main()
