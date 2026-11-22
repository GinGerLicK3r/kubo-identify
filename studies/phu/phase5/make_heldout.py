"""Phase 5 Task A: the fresh held-out set PHU_E1-E9 (n = 4, 5, 6; 2D and 3D; normal, Chern, small gap), drawn once.

python make_heldout.py   (from this folder; refuses to overwrite) -> heldout_5.json

Same model class and categories as Phases 4a/4b (studies/phu/fourth_order/make_models.py, function draw, imported
unchanged). Only spectra and (2D) lattice Chern numbers are computed. The set is committed before any use and is evaluated
once, in Task G, after the correction (Task E) and the complete summand (Task H2) are frozen and committed.
Prefix E (user's OK, 2026-11-22): X belongs to Phase 0 (PHU_X1-X6); A B D F G H K M N P R S T U V W X Y Z are in use.
"""
import numpy as np
from common5 import HELDOUT_5, write
from make_models import draw   # Phase 4a generator (fourth_order/make_models.py)

SEED = 20261122
GROUPS = [(2, 4, [('normal', 1)]), (2, 5, [('chern', 1)]), (2, 6, [('small_gap', 1), ('chern', 1)]),
          (3, 4, [('small_gap', 1)]), (3, 5, [('normal', 1), ('small_gap', 1)]), (3, 6, [('normal', 2)])]


def main():
    if HELDOUT_5.exists():
        print('heldout_5.json exists; skipped (generated once)')
        return
    rng = np.random.default_rng(SEED)
    models = []
    for dimension, bands, cats in GROUPS:
        for category, count in cats:
            for _ in range(count):
                p, info = draw(rng, bands, dimension, category)
                models.append(dict(case_id=f'PHU_E{len(models)+1}', category=category, **p, characterization=info))
                print(models[-1]['case_id'], dimension, bands, category, [round(g, 3) for g in info['adjacent_gaps']],
                      [round(c, 3) for c in info.get('chern', [])], flush=True)
    write(HELDOUT_5, dict(seed=SEED, models=models,
                          note='Phase 5 held-out set; generated before any geometric form, trace or label was evaluated on it.'))


if __name__ == '__main__':
    main()
