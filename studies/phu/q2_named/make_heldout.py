"""Phase 4b Task A: the fresh held-out set PHU_U1-U9 (n = 4, 5, 6; 2D and 3D; normal, Chern, small gap), drawn once.

python make_heldout.py   (from this folder; refuses to overwrite) -> heldout_4b.json

Same model class and categories as Phase 4a (studies/phu/fourth_order/make_models.py, function draw, imported unchanged).
Only spectra and (2D) lattice Chern numbers are computed. The set is committed before any use and is evaluated once, in
Task E, after the named result is frozen. (The prefix U is new: PHU_W1-W6 belong to Phase 2b.)
"""
import numpy as np
from common4b import HELDOUT_4B, write
from make_models import draw   # Phase 4a generator (fourth_order/make_models.py)

SEED = 20261104
GROUPS = [(2, 4, [('normal', 1)]), (2, 5, [('chern', 1)]), (2, 6, [('small_gap', 1), ('chern', 1)]),
          (3, 4, [('small_gap', 1)]), (3, 5, [('normal', 1), ('small_gap', 1)]), (3, 6, [('normal', 2)])]


def main():
    if HELDOUT_4B.exists():
        print('heldout_4b.json exists; skipped (generated once)')
        return
    rng = np.random.default_rng(SEED)
    models = []
    for dimension, bands, cats in GROUPS:
        for category, count in cats:
            for _ in range(count):
                p, info = draw(rng, bands, dimension, category)
                models.append(dict(case_id=f'PHU_U{len(models)+1}', category=category, **p, characterization=info))
                print(models[-1]['case_id'], dimension, bands, category, [round(g, 3) for g in info['adjacent_gaps']],
                      [round(c, 3) for c in info.get('chern', [])], flush=True)
    write(HELDOUT_4B, dict(seed=SEED, models=models,
                           note='Phase 4b held-out set; generated before any geometric form, trace or label was evaluated on it.'))


if __name__ == '__main__':
    main()
