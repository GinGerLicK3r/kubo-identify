"""Shared Phase 3b code: model sets (3a and 3b), grids and I/O (study code, user's lane)."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MULTISTATE = HERE.parent/'multistate'
sys.path.insert(0, str(HERE.parent/'common'))
sys.path.insert(0, str(HERE.parent/'q1_exact_geometry'))
from multiband_model import build, grid, adjacent_gaps, ordered_assignments  # noqa: E402,F401
from study import read, write, sha256  # noqa: E402,F401

# Model sets: 3a files are reused unchanged; 3b adds development_3b and the fresh n = 5 held-out set.
MODEL_FILES = dict(development=MULTISTATE/'development.json', development_n5=MULTISTATE/'development_n5.json',
                   heldout=MULTISTATE/'heldout.json', two_band=MULTISTATE/'two_band.json',
                   development_3b=HERE/'development_3b.json', heldout_n5=HERE/'heldout_n5.json')


def models(which, dimension=None, bands=None):
    """{case_id: params} of one model set (or a tuple of sets), optionally restricted by dimension and band count."""
    out = {}
    for w in ((which,) if isinstance(which, str) else which):
        out.update({p['case_id']: p for p in read(MODEL_FILES[w])['models']})
    return {c: p for c, p in out.items()
            if (dimension is None or p['dimension'] == dimension) and (bands is None or p['bands'] == bands)}


def relative(a, b):
    return float(np.linalg.norm(np.ravel(a-b))/max(np.linalg.norm(np.ravel(b)), 1e-300))
