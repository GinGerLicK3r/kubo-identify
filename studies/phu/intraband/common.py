"""Shared Phase 2 code: models and grids (study code, user's lane)."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent/'common'))
sys.path.insert(0, str(HERE.parent/'q1_exact_geometry'))
from s2_family import S2Model, grid  # noqa: E402,F401
from general_two_band import GeneralTwoBand  # noqa: E402
from study import read, write, sha256  # noqa: E402,F401


def make_model(p):
    """S2 family (Phase 0/1 parameter dicts) or general two-band model (Phase 2)."""
    return GeneralTwoBand(p) if p.get('family') == 'general_two_band' else S2Model(p)


def s2_development_models():
    """H1-H6, PHU_X1-X6 and PHU_R1-R10 (fixed seed 20261022) as {case_id: params}."""
    out = {}
    for path in (ROOT/'configs/Q1_2B_T005.json', HERE.parent/'q1_exact_geometry'/'heldout.json',
                 HERE.parent/'q2_hall'/'extra_models.json'):
        for p in read(path)['models']:
            out[p['case_id']] = p
    return out


def development_models():
    """The 22 S2 development models plus the general two-band models PHU_G1-G12."""
    out = s2_development_models()
    for p in read(HERE/'development_general.json')['models']:
        out[p['case_id']] = p
    return out


def relative(a, b):
    return float(np.linalg.norm(np.ravel(a-b))/max(np.linalg.norm(np.ravel(b)), 1e-300))
