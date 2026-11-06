"""Single-projector Hermitian forms of [M] Table I, evaluated from projector jets.

Conventions follow docs/notes/CONVENTIONS.md (code names as in its Section 2);
T and Gamma_tilde follow [H] Eqs. (35), (37)-(38). Every form is a combination of
traces Tr[X_I1 X_I2 ...] of projector derivatives X_I = d^I P (X_() = P), so the
momentum derivatives of a form follow exactly from the Leibniz rule.
Normal-bundle objects (N, K, Omega_tilde, g_tilde) are deliberately absent.

Rank 4 (conventions v14, Sections 2 and 6): the named object is the kurtosis tensor `Kurtosis`, Λ_aijk = Re[Q_(a,ijk)], totally
symmetric. `ReQ4`, `ImQ4` are Re[Q_{a,ijk}], Im[Q_{a,ijk}] (no names). `R_amb` is the intrinsic ambient curvature 𝓡_{ai,jk} (the
v13 symbol C_{ai,jk}). DEPRECATED: `Lambda` (= Re[Q_{a,ijk}]) and `Lambda_tilde` (= −2Im[Q_{a,ijk}]) are retired names, kept
with their old meaning so that old scripts, tests and frozen libraries still run; new results do not use them.
"""
import itertools
import numpy as np
from .structures import StructuralChannel

AXES = 'xyz'

# name -> (tensor rank, part taken, terms). A term is (coefficient, factors); each
# factor lists the tensor-index positions that differentiate P in that slot.
FORMS = {
    'Q2': (2, 'complex', ((1, ((), (0,), (1,))),)),
    'g': (2, 'real', ((.5, ((0,), (1,))),)),
    'Omega': (2, 'real', ((1j, ((), (0,), (1,))), (-1j, ((), (1,), (0,))))),
    'Q3': (3, 'complex', ((1, ((), (0,), (1, 2))),)),
    'Gamma': (3, 'real', ((.5, ((0,), (1, 2))),)),
    'ImQ3': (3, 'imag', ((1, ((), (0,), (1, 2))),)),
    'Q4': (4, 'complex', ((1, ((), (0,), (1, 2, 3))),)),
    'ReQ4': (4, 'real', ((1, ((), (0,), (1, 2, 3))),)),
    'ImQ4': (4, 'imag', ((1, ((), (0,), (1, 2, 3))),)),
    # R_{ai,jk} = 1/2 Tr[(P A P + (1 - P) A (1 - P)) B], A = d_a d_iP, B = d_j d_kP, with the bracket expanded.
    'R_amb': (4, 'real', ((1, ((), (0, 1), (), (2, 3))), (-.5, ((), (0, 1), (2, 3))), (-.5, ((0, 1), (), (2, 3))),
                          (.5, ((0, 1), (2, 3))))),
    # Deprecated aliases (v14): Lambda = ReQ4, Lambda_tilde = -2 ImQ4.
    'Lambda': (4, 'real', ((.5, ((0,), (1, 2, 3))),)),
    'Lambda_tilde': (4, 'real', ((1j, ((), (0,), (1, 2, 3))), (-1j, ((), (1, 2, 3), (0,))))),
    # Rank 5 (Phase 2): Q_{a,ijkl} = Tr[P d_aP d_i d_j d_k d_lP]; the user names its parts ReQ5 and ImQ5.
    'Q5': (5, 'complex', ((1, ((), (0,), (1, 2, 3, 4))),)),
    'ReQ5': (5, 'real', ((1, ((), (0,), (1, 2, 3, 4))),)),
    'ImQ5': (5, 'imag', ((1, ((), (0,), (1, 2, 3, 4))),)),
}
# Number of momentum derivatives acting on P (StructuralChannel.derivative_order).
BASE_ORDER = dict(Q2=2, g=2, Omega=2, Q3=3, Gamma=3, ImQ3=3, T=3, Gamma_tilde=3,
                  Q4=4, Lambda=4, Lambda_tilde=4, ReQ4=4, ImQ4=4, Kurtosis=4, R_amb=4, Q5=5, ReQ5=5, ImQ5=5)
REAL_FORMS = ('g', 'Omega', 'Gamma', 'ImQ3', 'T', 'Gamma_tilde', 'Lambda', 'Lambda_tilde', 'ReQ4', 'ImQ4', 'Kurtosis', 'R_amb',
              'ReQ5', 'ImQ5')
SEPARATED = ('ReQ4', 'ImQ4', 'ReQ5', 'ImQ5')   # channel labels with the first index set off by a comma, e.g. ReQ5_x,xxxy


def _axes(indices):
    return tuple(AXES.index(i) if isinstance(i, str) else int(i) for i in indices)


def projector_order(name, derivative=()):
    """Highest projector-derivative order needed for d^derivative of a form."""
    return BASE_ORDER[name]-1+len(derivative)


def _trace_derivative(jets, factors, derivative):
    """d^derivative Tr[X_f1 X_f2 ...], distributing each derivative over the factors."""
    total = 0
    for slots in itertools.product(range(len(factors)), repeat=len(derivative)):
        extended = [list(f) for f in factors]
        for axis, slot in zip(derivative, slots):
            extended[slot].append(axis)
        product = jets[tuple(sorted(extended[0]))]
        for f in extended[1:]:
            product = product@jets[tuple(sorted(f))]
        total = total+np.trace(product, axis1=-2, axis2=-1)
    return total


def hermitian_form(name, jets, indices, derivative=()):
    """Evaluate a Table I form at tensor indices, optionally differentiated.

    jets maps sorted multi-indices to d^I P (with () -> P), e.g. from
    projector_jets or periodic_projector_jets. indices follow the sheet's
    subscripts: Gamma_{a,ij} -> (a, i, j); axes may be ints or 'x', 'y', 'z'.
    Q2, Q3, Q4 are complex; every other form is real. Lambda and Lambda_tilde are deprecated (v14): use
    ReQ4, ImQ4 or the kurtosis tensor Kurtosis.
    """
    indices, derivative = _axes(indices), _axes(derivative)
    if name == 'T':
        a, i, j = indices
        return sum(hermitian_form('ImQ3', jets, p, derivative) for p in ((a, i, j), (i, j, a), (j, a, i)))/3
    if name == 'Gamma_tilde':
        a, i, j = indices
        return -(hermitian_form('Omega', jets, (a, j), derivative+(i,))
                 +hermitian_form('Omega', jets, (a, i), derivative+(j,)))/3
    if name == 'Kurtosis':
        a, i, j, k = indices
        return sum(hermitian_form('ReQ4', jets, p, derivative) for p in ((a, i, j, k), (i, j, k, a), (j, k, a, i), (k, a, i, j)))/4
    if name not in FORMS:
        raise ValueError(f'Unknown form {name}')
    rank, part, terms = FORMS[name]
    if len(indices) != rank:
        raise ValueError(f'{name} needs {rank} tensor indices')
    value = sum(c*_trace_derivative(jets, [tuple(indices[s] for s in slots) for slots in factors], derivative)
                for c, factors in terms)
    return value if part == 'complex' else value.imag if part == 'imag' else value.real


def form_channel(name, indices, derivative=(), band=0, label=None):
    """StructuralChannel for a real form, read from context['projector_jets'][band].

    Default label: 'g_xy', 'dx_g_xy', 'Gamma_xxy'; the tensor signature lists
    derivative axes first, as in the Q1 adapter's ('x','x','y') for dx_gxy.
    """
    if name not in REAL_FORMS:
        raise ValueError('Structural channels must be real: use g/Omega, Gamma/ImQ3 or Lambda/Lambda_tilde')
    indices, derivative = _axes(indices), _axes(derivative)
    letters = lambda axes: ''.join(AXES[a] for a in axes)
    index_label = letters(indices)
    if name in SEPARATED:
        index_label = index_label[0]+','+index_label[1:]
    label = label or (f'd{letters(derivative)}_' if derivative else '')+f'{name}_{index_label}'

    def evaluate(band_state, config):
        return hermitian_form(name, band_state.context['projector_jets'][band], indices, derivative)
    return StructuralChannel(label, tuple(AXES[a] for a in derivative+indices),
                             BASE_ORDER[name]+len(derivative), evaluate)
