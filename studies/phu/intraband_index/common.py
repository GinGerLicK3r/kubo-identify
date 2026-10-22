"""Shared Phase 2b code: models, grids and I/O (study code, user's lane)."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent/'common'))
sys.path.insert(0, str(HERE.parent/'q1_exact_geometry'))
from two_energy_model import TwoEnergyModel, grid  # noqa: E402,F401
from study import read, write, sha256  # noqa: E402,F401

MODEL_FILES = dict(development_2d='development_2d.json', development_3d='development_3d.json',
                   heldout='heldout.json', two_band='two_band.json')


def models(which):
    """{case_id: params} of one model set (development_2d, development_3d, heldout, two_band)."""
    return {p['case_id']: p for p in read(HERE/MODEL_FILES[which])['models']}


def relative(a, b):
    return float(np.linalg.norm(np.ravel(a-b))/max(np.linalg.norm(np.ravel(b)), 1e-300))
