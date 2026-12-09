"""Shared Phase 4a code: model sets (3a, 3b, 4a), grids and I/O (study code, user's lane)."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MULTISTATE = HERE.parent/'multistate'
INTERBAND = HERE.parent/'interband'
sys.path.insert(0, str(HERE.parent/'common'))
sys.path.insert(0, str(HERE.parent/'q1_exact_geometry'))
from multiband_model import build, grid, adjacent_gaps, ordered_assignments  # noqa: E402,F401
from study import read, write, sha256  # noqa: E402,F401

# Model sets: 3a and 3b files are reused unchanged; 4a adds the n = 6 development set and a fresh held-out set.
MODEL_FILES = dict(development=MULTISTATE/'development.json', development_n5=MULTISTATE/'development_n5.json',
                   heldout=MULTISTATE/'heldout.json', two_band=MULTISTATE/'two_band.json',
                   development_3b=INTERBAND/'development_3b.json', heldout_n5=INTERBAND/'heldout_n5.json',
                   development_4a=HERE/'development_4a.json', heldout_4a=HERE/'heldout_4a.json')
DEVELOPMENT = ('development', 'development_n5', 'development_3b', 'development_4a')


def models(which=DEVELOPMENT, dimension=None, bands=None):
    """{case_id: params} of one model set (or a tuple of sets), optionally restricted by dimension and band count."""
    out = {}
    for w in ((which,) if isinstance(which, str) else which):
        out.update({p['case_id']: p for p in read(MODEL_FILES[w])['models']})
    return {c: p for c, p in out.items()
            if (dimension is None or p['dimension'] == dimension) and (bands is None or p['bands'] == bands)}


def relative(a, b):
    return float(np.linalg.norm(np.ravel(a-b))/max(np.linalg.norm(np.ravel(b)), 1e-300))
