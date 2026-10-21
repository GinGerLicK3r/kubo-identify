"""Shared Phase 1 data code: models, exact library columns and Re K_A^(2) labels."""
from fractions import Fraction
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent/'common'))
sys.path.insert(0, str(HERE.parent/'q1_exact_geometry'))
from s2_family import S2Model, grid  # noqa: E402
from study import read, write, sha256  # noqa: E402
from qgeom.geometry.projector_jets import model_jets, multi_indices  # noqa: E402
from qgeom.geometry.library_generator import library_context, design_matrix  # noqa: E402
import qgeom.observables.q_kernel as qk  # noqa: E402

CONFIG = read(HERE/'config.json')


def development_models():
    """H1-H6, PHU_X1-X6 and PHU_R1-R10 as {case_id: params}."""
    out = {}
    for path in (ROOT/'configs/Q1_2B_T005.json', HERE.parent/'q1_exact_geometry'/'heldout.json', HERE/'extra_models.json'):
        for p in read(path)['models']:
            out[p['case_id']] = p
    return out


def columns_for(p, columns, n):
    """Design matrix (n*n, J) of library columns for one model, exact jets."""
    model, k = S2Model(p), grid(n)
    jets = model_jets(model, k, {}, multi_indices(2, 3))
    e, u = np.linalg.eigh(jets[()])
    context = library_context(e, u, jets, projector_order=3)
    return design_matrix(columns, context).reshape(-1, len(columns)), float(context['gap'].min())


def label_for(p, n):
    """Re K_A^(2) and the size of its imaginary part (route b, the observable)."""
    ka2 = qk.taylor_coefficients(S2Model(p), grid(n), (1, 0), order=2)['A'][2].ravel()
    return ka2, float(np.max(np.abs(ka2.imag))/np.max(np.abs(ka2.real)))


def nearest_fraction(x, max_denominator=48):
    f = Fraction(x).limit_denominator(max_denominator)
    return dict(p=f.numerator, q=f.denominator, value=float(f), deviation=float(x-f))
