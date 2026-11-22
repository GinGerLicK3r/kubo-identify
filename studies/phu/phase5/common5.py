"""Shared Phase 5 code (study code, user's lane): paths to the Phase 3b-4b machinery, model sets, timing/memory log.

Phase 5 imports the Phase 3b (interband), 4a (fourth_order) and 4b (q2_named) study code unchanged (never edited).
"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
Q2N = HERE.parent/'q2_named'
sys.path.insert(0, str(Q2N))
import common4b as c4b  # noqa: E402  (adds fourth_order and interband to sys.path)
from common4b import read, write, build, grid, sha256, log  # noqa: E402,F401

HELDOUT_5 = HERE/'heldout_5.json'
RESULTS = HERE/'results'


def models(which=None, dimension=None, bands=None):
    """Development sets of Phases 3a-4b (as Phase 4b); 'heldout_5' is the fresh Phase 5 held-out set PHU_E1-E9."""
    if which == 'heldout_5':
        out = {p['case_id']: p for p in read(HELDOUT_5)['models']}
        return {k: p for k, p in out.items()
                if (dimension is None or p['dimension'] == dimension) and (bands is None or p['bands'] == bands)}
    if which is None:
        return c4b.models(dimension=dimension, bands=bands)
    return c4b.models(which, dimension, bands)
