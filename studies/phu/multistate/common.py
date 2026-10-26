"""Shared Phase 3 code: model sets, grids and I/O (study code, user's lane)."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent/'common'))
sys.path.insert(0, str(HERE.parent/'q1_exact_geometry'))
from multiband_model import build, grid, adjacent_gaps, ordered_assignments  # noqa: E402,F401
from study import read, write, sha256  # noqa: E402,F401

MODEL_FILES = dict(development='development.json', heldout='heldout.json', two_band='two_band.json',
                   development_n5='development_n5.json')


def models(which, dimension=None, bands=None):
    """{case_id: params} of one model set, optionally restricted to a dimension and band count."""
    out = {p['case_id']: p for p in read(HERE/MODEL_FILES[which])['models']}
    return {c: p for c, p in out.items()
            if (dimension is None or p['dimension'] == dimension) and (bands is None or p['bands'] == bands)}


def relative(a, b):
    return float(np.linalg.norm(np.ravel(a-b))/max(np.linalg.norm(np.ravel(b)), 1e-300))
