"""Two-state and three-state forms of a non-degenerate multiband Hamiltonian (Phase 3, Task B).

Definitions follow docs/notes/CONVENTIONS.md v4, Section 3 (manuscript Table II and Eqs. (19)-(22)).
Band labels are code indices 0 .. n-1 of energy-ordered bands. `ctx` is a multiband_jets.band_jets
context. Every public object is gauge invariant:
  e_dip      e^{alpha beta}_i = i P^alpha d_iP^beta P^beta                      (a matrix)
  Q2_ab      Q^{alpha beta}_ij = Tr[P^beta d_iP^alpha d_jP^beta]
  g_ab       g^{alpha beta}_ij = 1/2 Tr[d_iP^alpha d_jP^beta]
  Omega_ab   Omega^{alpha beta}_ij = iTr[P^beta(d_iP^alpha d_jP^beta - d_jP^beta d_iP^alpha)]
  C_ab       C^{alpha beta}_{a,ij} = Tr[P^beta d_aP^alpha d_i d_jP^beta + P^beta d_aP^alpha d_iP^alpha d_jP^beta]
  Torsion_ab T^{alpha beta}_{a,ij} = C^{alpha beta}_{a,ij} - C^{alpha beta}_{a,ji}
             = Tr[P^beta d_aP^alpha d_iP^alpha d_jP^beta - P^beta d_aP^alpha d_jP^alpha d_iP^beta]
  triple     Tr[e^{alpha beta}_a e^{beta lambda}_i e^{lambda alpha}_k]   (no physical name yet)
  wilson     W^{alpha beta}_ij[k, q] = Tr[e^{beta alpha}_i[k] e^{alpha beta}_j[k + q]]
  cycle      A^{b0 b1}_{i0} A^{b1 b2}_{i1} ... A^{b(m-1) b0}_{i(m-1)}, a closed band cycle of interband
             Berry connections A^{alpha beta}_i = i<alpha|d_i beta> (each factor alone is gauge dependent)
Single-state forms of each band reuse hermitian_forms.hermitian_form on that band's jets.

Scope (conventions v14, Section 3). Q2_ab, g_ab, Omega_ab, C_ab, Torsion_ab are projector traces and hold for every pair, alpha =
beta included. e_dip is the definition of the dipole and is zero for alpha = beta (the delta identities use that value). The
forms that need distinct bands raise ValueError otherwise: triple, wilson, _connection, cycle and through it the energy-weighted
triples. Q^{ab}_ij = -Tr[e^{ba}_i e^{ab}_j] is only the alpha != beta part: the identity is delta^{ab} Q^a_ij - Tr[e^{ba}_i e^{ab}_j].

A form is a list of trace terms (coefficient, ((band, axes), ...)); a factor (band, axes) is
d^axes P^band, with axes () for P^band itself. Momentum derivatives of a form follow from the Leibniz
rule (band_trace), so d_h Q^{alpha beta}_ij and similar are exact.
"""
import itertools
import numpy as np
from .hermitian_forms import hermitian_form

TWO_STATE = ('Q2_ab', 'g_ab', 'Omega_ab', 'C_ab', 'Torsion_ab')
RANK = dict(Q2_ab=2, g_ab=2, Omega_ab=2, C_ab=3, Torsion_ab=3, triple=3)


def _tr(m):
    return np.trace(m, axis1=-2, axis2=-1)


def band_trace(ctx, factors, derivative=()):
    """d^derivative Tr[d^{I1}P^{b1} d^{I2}P^{b2} ...], derivatives distributed by the Leibniz rule."""
    p = ctx['P']
    total = 0
    for slots in itertools.product(range(len(factors)), repeat=len(derivative)):
        axes = [list(f[1]) for f in factors]
        for axis, slot in zip(derivative, slots):
            axes[slot].append(axis)
        product = p[factors[0][0]][tuple(sorted(axes[0]))]
        for (band, _), ax in zip(factors[1:], axes[1:]):
            product = product@p[band][tuple(sorted(ax))]
        total = total+_tr(product)
    return total


def terms(name, bands, indices):
    """Trace terms of a named multi-state form; bands = (alpha, beta) or (alpha, beta, lambda)."""
    if name == 'triple':
        a, b, l = bands
        i0, i1, i2 = indices
        # e^{ab}_x e^{bl}_y e^{la}_z = i^3 P^a d_xP^b P^b d_yP^l P^l d_zP^a P^a
        return [(-1j, ((a, ()), (b, (i0,)), (b, ()), (l, (i1,)), (l, ()), (a, (i2,)), (a, ())))]
    a, b = bands
    if name == 'Q2_ab':
        i, j = indices
        return [(1, ((b, ()), (a, (i,)), (b, (j,))))]
    if name == 'g_ab':
        i, j = indices
        return [(.5, ((a, (i,)), (b, (j,))))]
    if name == 'Omega_ab':
        i, j = indices
        return [(1j, ((b, ()), (a, (i,)), (b, (j,)))), (-1j, ((b, ()), (b, (j,)), (a, (i,))))]
    if name == 'C_ab':
        x, i, j = indices
        return [(1, ((b, ()), (a, (x,)), (b, tuple(sorted((i, j)))))), (1, ((b, ()), (a, (x,)), (a, (i,)), (b, (j,))))]
    if name == 'Torsion_ab':
        x, i, j = indices
        return [(1, ((b, ()), (a, (x,)), (a, (i,)), (b, (j,)))), (-1, ((b, ()), (a, (x,)), (a, (j,)), (b, (i,))))]
    raise KeyError(name)


def form(ctx, name, bands, indices, derivative=()):
    """Complex value of a named multi-state form (or its momentum derivative) at every point."""
    return sum(c*band_trace(ctx, f, derivative) for c, f in terms(name, bands, indices))


def single_form(ctx, name, band, indices, derivative=()):
    """A single-state form of manuscript Table I (g, Omega, Q3, Gamma, T, Lambda, ...) for one band."""
    return hermitian_form(name, ctx['P'][band], indices, derivative)


def _distinct(*bands):
    if any(bands[r] == bands[(r+1) % len(bands)] for r in range(len(bands))):
        raise ValueError(f'adjacent bands must differ: {bands}')


def e_dip(ctx, a, b, i):
    """e^{ab}_i = i P^a d_iP^b P^b, for every pair (zero for a = b)."""
    p = ctx['P']
    return 1j*p[a][()]@p[b][(i,)]@p[b][()]


def triple(ctx, a, b, l, x, i, k):
    _distinct(a, b, l)
    return _tr(e_dip(ctx, a, b, x)@e_dip(ctx, b, l, i)@e_dip(ctx, l, a, k))


def wilson(ctx_k, ctx_kq, a, b, i, j):
    """W^{alpha beta}_ij[k, q] from the jets at k and at k + q (same band ordering); alpha != beta only."""
    _distinct(a, b)
    return _tr(e_dip(ctx_k, b, a, i)@e_dip(ctx_kq, a, b, j))


def _connection(ctx, a, b, i):
    """A^{ab}_i = i<a|d_i b> = i<a|d_iH|b>/(eps^b - eps^a) for a != b. Gauge dependent: private."""
    _distinct(a, b)
    u, e = ctx['vectors'], ctx['energies']
    elem = np.einsum('...r,...rs,...s->...', u[..., :, a].conj(), ctx['H'][(i,)], u[..., :, b])
    return 1j*elem/(e[..., b]-e[..., a])


def cycle(ctx, bands, indices):
    """Closed cycle A^{b0 b1}_{i0} A^{b1 b2}_{i1} ... A^{b(m-1) b0}_{i(m-1)} (consecutive bands distinct)."""
    out = 1
    for r, i in enumerate(indices):
        out = out*_connection(ctx, bands[r], bands[(r+1) % len(bands)], i)
    return out


def others(ctx, *bands):
    return [m for m in range(ctx['bands']) if m not in bands]


def energy_weighted_triple(ctx, nu, ga, i, j, h):
    """sum_{mu != nu, gamma} (eps^mu - eps^nu) A^{gamma nu}_i A^{nu mu}_j A^{mu gamma}_h (cycle form)."""
    e = ctx['eps']
    return sum((e[m][()]-e[nu][()])*cycle(ctx, (ga, nu, m), (i, j, h)) for m in others(ctx, nu, ga))


def energy_weighted_triple_trace(ctx, nu, ga, i, j, h):
    """-i Tr[P^gamma d_iP^nu P^nu d_jH (1 - P^nu - P^gamma) d_hP^gamma P^gamma] (conventions v4, Section 3)."""
    p = ctx['P']
    rest = np.eye(ctx['bands'])-p[nu][()]-p[ga][()]
    m = p[ga][()]@p[nu][(i,)]@p[nu][()]@ctx['H'][(j,)]@rest@p[ga][(h,)]@p[ga][()]
    return -1j*_tr(m)


def band_sum(ctx, fixed, weight, value):
    """sum_{mu not in fixed} weight(mu) value(mu), with weight and value callables of the summed band."""
    return sum(weight(m)*value(m) for m in others(ctx, *fixed))
