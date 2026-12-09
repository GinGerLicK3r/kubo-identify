"""Phase 5: order-q² interband labels with the conserved current, and the correction (conserved minus midpoint).

Appendix B of the Phase 5 specification, units e = ħ = 1.
- Midpoint current (Phase 4b): j_i[k + q/2] = ∂_iH[k + q/2]. Expanded about k: Σ_A (1/2)^|A| ∂^A ∂_iH[k] q^A / A!.
- Conserved current (McKay et al.): j̃_i[k, q] = ∫₀¹ dλ ∂_iH[k + (1 − λ) q] = Σ_A (1/(|A| + 1)) ∂^A ∂_iH[k] q^A / A!
  (the λ integral gives 1/(n + 1) to the order-qⁿ Taylor term; A is a multiset of tangent indices, A! the product of the
  factorials of its multiplicities). The second vertex carries j̃_j[k + q, −q] = j̃_j[k, q], the same operator.
The summand (the convention of studies/phu/interband/labels.py, i.e. of Phase 4b; factor 1, no sign change):
  S_{νγ}[k, q] = −i ( F_{ij}[k, q]/(ε^γ[k+q] − ε^ν[k])² − F_{ji}[k, −q]/(ε^γ[k−q] − ε^ν[k])² ),
  F_{ij}[k, q] = Tr[P^ν[k] J_i[k, q] P^γ[k + q] J_j[k, q]],  J = the midpoint or the conserved current.
pair_coefficients below is labels.pair_coefficients with the current weight as a parameter (labels.py itself is imported,
not changed); with WEIGHT['midpoint'] it is identical to it (checked in b_labels.py).

Routes of Task B:
  B1 exact jets: correction_label = order-q² term of S with the conserved current minus the Phase 4b label (labels.py);
  B2 closed form (Appendix B3), both versions: closed_form_im, closed_form_trace;
  B3 finite q: literal_summand with a Gauss–Legendre λ integral (b_labels.py).
Tensor layout (as labels.py): (..., n_pairs, d, d, n_multisets), Y_{ij,hk} with Σ_{h,k} Y_{ij,hk} q^h q^k = order-q² term.
"""
import math
import numpy as np
from . import labels as lb
from .labels import monomials, multisets, decompositions, factorial, series_mul, inverse_square, pairs

WEIGHT = {
    'midpoint': lambda A, B, C: .5**(len(A)+len(C))/(factorial(A)*factorial(B)*factorial(C)),
    'conserved': lambda A, B, C: 1./((len(A)+1)*(len(C)+1)*factorial(A)*factorial(B)*factorial(C)),
}
# The summand is linear in F and F is linear in the weight array, so the series with the weight difference is exactly
# (conserved label) − (midpoint label), without the cancellation of subtracting two large labels (B1, as computed).
WEIGHT['difference'] = lambda A, B, C: WEIGHT['conserved'](A, B, C)-WEIGHT['midpoint'](A, B, C)


def pair_coefficients(ctx, nu, gamma, current='conserved', order=lb.MAX_ORDER):
    """{n: complex array (..., d, d, n_multisets)} of the order-qⁿ term of S_{νγ}, n = 0..order (labels.py layout)."""
    weight = WEIGHT[current]
    d, hj, P, eps = ctx['dimension'], ctx['H'], ctx['P'], ctx['eps']
    cur = lambda i, a: hj[tuple(sorted(a+(i,)))]
    shape = ctx['energies'].shape[:-1]
    F = {}
    for alpha in monomials(d, order):
        arr = np.zeros(shape+(d, d), dtype=complex)
        for A, B, C in decompositions(alpha, 3, d):
            w = weight(A, B, C)
            left = P[nu][()]
            for i in range(d):
                li = left@cur(i, A)@P[gamma][B]
                for j in range(d):
                    arr[..., i, j] += w*np.trace(li@cur(j, C), axis1=-2, axis2=-1)
        F[alpha] = arr
    D = {a: (eps[nu][()]-eps[gamma][()] if not a else -eps[gamma][a]/factorial(a)) for a in monomials(d, order)}
    inv = inverse_square(D, d, order)
    inv = {a: v[..., None, None] for a, v in inv.items()}
    T1 = series_mul(F, inv, d, order)
    out = {}
    for n in range(order+1):
        alphas = multisets(d, n)
        arr = np.zeros(shape+(d, d, len(alphas)), dtype=complex)
        for c, alpha in enumerate(alphas):
            t = T1[alpha]
            arr[..., c] = -1j*(t-(-1)**n*np.swapaxes(t, -1, -2))*factorial(alpha)/math.factorial(n)
        out[n] = arr
    return out


def all_pairs(ctx, current='conserved', order=lb.MAX_ORDER):
    per = [pair_coefficients(ctx, a, b, current, order) for a, b in pairs(ctx['bands'])]
    return {n: np.stack([p[n] for p in per], axis=-4) for n in range(order+1)}


def correction_label(ctx):
    """B1 (the stored correction label): the exact series of S with the weight difference (conserved minus midpoint),
    order-q² term. Equal in exact arithmetic to all_pairs(ctx, 'conserved')[2] − labels.all_pairs(ctx)[2] (also computed
    and compared in b_labels.py). Complex array."""
    return all_pairs(ctx, 'difference')[2]


def _hk(ctx, i, h, k):
    return ctx['H'][tuple(sorted((i, h, k)))]


def closed_form_im(ctx):
    """B2, first version: (1/(12 (ε^γ − ε^ν)²)) Im[⟨ν|∂_h∂_k∂_iH|γ⟩⟨γ|∂_jH|ν⟩ + ⟨ν|∂_iH|γ⟩⟨γ|∂_h∂_k∂_jH|ν⟩],
    as Tr[P^ν X P^γ Y] = ⟨ν|X|γ⟩⟨γ|Y|ν⟩. Real array (..., n_pairs, d, d, n_multisets)."""
    d, P, eps, H = ctx['dimension'], ctx['P'], ctx['eps'], ctx['H']
    ms = multisets(d, 2)
    out = []
    for nu, ga in pairs(ctx['bands']):
        gap2 = (eps[ga][()]-eps[nu][()])**2
        arr = np.zeros(ctx['energies'].shape[:-1]+(d, d, len(ms)))
        for c, (h, k) in enumerate(ms):
            for i in range(d):
                for j in range(d):
                    z = (np.trace(P[nu][()]@_hk(ctx, i, h, k)@P[ga][()]@H[(j,)], axis1=-2, axis2=-1)
                         + np.trace(P[nu][()]@H[(i,)]@P[ga][()]@_hk(ctx, j, h, k), axis1=-2, axis2=-1))
                    arr[..., i, j, c] = z.imag/(12*gap2)
        out.append(arr)
    return np.stack(out, axis=-4)


def closed_form_trace(ctx):
    """B2, second version: (1/(12 (ε^γ − ε^ν))) (Re[Tr[P^ν ∂_h∂_k∂_iH e^{γν}_j]] − Re[Tr[P^ν ∂_h∂_k∂_jH e^{γν}_i]]),
    e^{γν}_j = i P^γ ∂_jP^ν P^ν."""
    d, P, eps = ctx['dimension'], ctx['P'], ctx['eps']
    ms = multisets(d, 2)
    out = []
    for nu, ga in pairs(ctx['bands']):
        gap = eps[ga][()]-eps[nu][()]
        e = [1j*P[ga][()]@P[nu][(j,)]@P[nu][()] for j in range(d)]
        arr = np.zeros(ctx['energies'].shape[:-1]+(d, d, len(ms)))
        for c, (h, k) in enumerate(ms):
            for i in range(d):
                for j in range(d):
                    a = np.trace(P[nu][()]@_hk(ctx, i, h, k)@e[j], axis1=-2, axis2=-1).real
                    b = np.trace(P[nu][()]@_hk(ctx, j, h, k)@e[i], axis1=-2, axis2=-1).real
                    arr[..., i, j, c] = (a-b)/(12*gap)
        out.append(arr)
    return np.stack(out, axis=-4)


# --- B3: literal summand at finite q --------------------------------------------------------------------------------

def _proj(u, b):
    return u[..., :, b, None]*u[..., None, :, b].conj()


def literal_current(model, k, q, current, nodes):
    """List over tangent index a of the current operator at (k, q): midpoint ∂_aH[k + q/2], or the conserved current
    ∫₀¹ dλ ∂_aH[k + (1 − λ) q] by Gauss–Legendre quadrature with `nodes` nodes on [0, 1]."""
    d = k.shape[-1]
    if current == 'midpoint':
        return [model.derivative(k+q/2, a) for a in range(d)]
    x, w = np.polynomial.legendre.leggauss(nodes)
    lam, w = (x+1)/2, w/2
    return [sum(wm*model.derivative(k+(1-lm)*q, a) for lm, wm in zip(lam, w)) for a in range(d)]


def literal_summand(model, k, q, nu, gamma, current='conserved', nodes=12):
    """S_{νγ}[k, q] (..., d, d) at finite q with the chosen current at both vertices."""
    k = np.asarray(k, dtype=float)
    q = np.broadcast_to(np.asarray(q, dtype=float), k.shape)
    d = k.shape[-1]
    e0, u0 = np.linalg.eigh(model.hamiltonian(k))
    ep, up = np.linalg.eigh(model.hamiltonian(k+q))
    em, um = np.linalg.eigh(model.hamiltonian(k-q))

    def corr(qq, pb):
        j = literal_current(model, k, qq, current, nodes)
        pa = _proj(u0, nu)
        return np.stack([np.stack([np.trace(pa@j[a]@pb@j[b], axis1=-2, axis2=-1) for b in range(d)], -1)
                         for a in range(d)], -2)
    fp = corr(q, _proj(up, gamma))
    fm = np.swapaxes(corr(-q, _proj(um, gamma)), -1, -2)
    return -1j*(fp/((ep[..., gamma]-e0[..., nu])**2)[..., None, None]-fm/((em[..., gamma]-e0[..., nu])**2)[..., None, None])
