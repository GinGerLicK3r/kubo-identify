"""Phase 4b: one 3D n = 7 development model PHU_K1 (normal gaps), for the universality check of Task C only.

python make_dev_n7.py   (refuses to overwrite) -> development_4b.json
Same model class and categories as Phase 4a (fourth_order/make_models.py, function draw). Only spectra are computed.
"""
import numpy as np
from common4b import HERE, write
from make_models import draw

OUT = HERE/'development_4b.json'


def main():
    if OUT.exists():
        print('exists; skipped')
        return
    rng = np.random.default_rng(20261241)
    p, info = draw(rng, 7, 3, 'normal')
    m = dict(case_id='PHU_K1', category='normal', **p, characterization=info)
    print(m['case_id'], [round(g, 3) for g in info['adjacent_gaps']], flush=True)
    write(OUT, dict(seed=20261241, models=[m], note='Phase 4b development model (universality check in n only).'))


if __name__ == '__main__':
    main()
