"""Normal frame of the single-projector immersion and its frame-free sums.

Definitions follow docs/notes/CONVENTIONS.md (v3) and manuscript Eqs. (7)-(9):
  N_{a'} = |V><a'| + |a'><V|,  <a'|V> = 0,  Re[<a'|b'>] = delta_{a'b'},
  sum_{a'} |a'><a'| = 2(1 - P) - g^{bc} d_bP P d_cP,   Tr[N_{a'} d_iP] = 0.
The states |a'> span W = {|w> in (1 - P)H : Re[<w|u_b>] = 0 for all b}, with
|u_b> = d_bP|V>. W has real dimension 2(n - 1) - d for n bands and d momentum axes
(2n - 4 in 2D); for two bands in 2D, W = {0} and every a'-sum is absent.

normal_frame builds |a'> by real orthonormalization (Householder QR, equivalent to
Gram-Schmidt up to an O(dim W) rotation) of (Re[<e_m|w>], Im[<e_m|w>]) after u_b.
Only a'-sums are meaningful. Frame objects use the trace definitions of the sheet:
  g_tilde = 1/2 Tr[N N],  K^{a'}_ij = 1/2 Tr[N_{a'} d_ijP],
  Omega_tilde_{aa'} = i Tr[P d_aP N_{a'}] - i Tr[P N_{a'} d_aP],
  Omega_perp_{a'b'} = i Tr[P N_{a'} N_{b'}] - i Tr[P N_{b'} N_{a'}].
frame_free_sums gives the same a'-sums (F1-F6 of the Phase 1b specification) from
P and its exact derivatives alone. Arrays containing g^{-1} are NaN wherever
det[g] <= mask_floor x median(det[g]).
"""
import numpy as np
from .hermitian_forms import hermitian_form


def _dagger(a):
    return np.swapaxes(a.conj(), -1, -2)


def _tr(a):
    return np.trace(a, axis1=-2, axis2=-1)


def geometric_tensors(pj, dimension):
    """g_ij, Omega_ij, Gamma_{c,ij}, Im[Q_{a,ij}] as arrays with trailing index axes."""
    d = range(dimension)
    g =np.stack([np.stack([hermitian_form('g', pj, (i, j)) for j in d], -1) for i in d], -2)
    omega = np.stack([np.stack([hermitian_form('Omega', pj, (i, j)) for j in d], -1) for i in d], -2)
    gamma = np.stack([np.stack([np.stack([hermitian_form('Gamma', pj, (c, i, j)) for j in d], -1) for i in d], -2) for c in d], -3)
    imq = np.stack([np.stack([np.stack([hermitian_form('ImQ3', pj, (a, i, j)) for j in d], -1) for i in d], -2) for a in d], -3)
    return dict(g=g, Omega=omega, Gamma=gamma, ImQ3=imq)


def inverse_metric(g, mask_floor=0.05, rank_floor=1e-8):
    """g^{-1} where det[g] > mask_floor x median(det[g]); NaN elsewhere. Returns (ginv, mask, det).

    Points with det[g] <= rank_floor x (median Tr[g]/d)^d are also masked, so a metric of
    deficient rank (e.g. a two-band model in 3D, where rank g <= 2) is never inverted.
    """
    det = np.linalg.det(g)
    d = g.shape[-1]
    scale = (np.median(np.trace(g, axis1=-2, axis2=-1))/d)**d
    mask = (det > mask_floor*np.median(det)) & (det > rank_floor*scale)
    ginv = np.full_like(g, np.nan)
    ginv[mask] = np.linalg.inv(g[mask])
    return ginv, mask, det


def normal_frame(vectors, pj, band=0):
    """States |a'> as an array (..., n, dim W) with real-orthonormal columns in W."""
    vectors = np.asarray(vectors)
    n = vectors.shape[-1]
    dimension = sum(1 for key in pj if len(key) == 1)
    other = [m for m in range(n) if m != band]
    v, e = vectors[..., :, band], vectors[..., :, other]
    u = np.stack([np.einsum('...ij,...j->...i', pj[(b,)], v) for b in range(dimension)], axis=-1)   # (..., n, d)
    c = _dagger(e)@u                                                                              # (..., n-1, d)
    real = np.concatenate((c.real, c.imag), axis=-2)                                               # (..., 2(n-1), d)
    m = real.shape[-2]
    if m <= dimension:
        return np.zeros(vectors.shape[:-1]+(0,), dtype=complex)
    q, _ = np.linalg.qr(real, mode='complete')
    rest = q[..., :, dimension:]
    z = rest[..., :n-1, :]+1j*rest[..., n-1:, :]
    return e@z


def mixing_operators(vectors, frame, band=0):
    """N_{a'} = |V><a'| + |a'><V| as an array (..., dim W, n, n)."""
    v = vectors[..., :, band]
    a = np.moveaxis(frame, -1, -2)                       # (..., f, n)
    half = v[..., None, :, None]*a.conj()[..., :, None, :]
    return half+_dagger(half)


def frame_objects(vectors, pj, frame, band=0):
    """g_tilde, K, Omega_tilde, Omega_perp from the trace definitions."""
    n_ops = mixing_operators(vectors, frame, band)
    dimension = sum(1 for key in pj if len(key) == 1)
    p = pj[()]
    pair = lambda i, j: pj[tuple(sorted((i, j)))]
    nn = n_ops[..., :, None, :, :]@n_ops[..., None, :, :, :]
    g_tilde = 0.5*_tr(nn).real
    k = np.stack([np.stack([0.5*_tr(n_ops@pair(i, j)[..., None, :, :]).real for j in range(dimension)], -1)
                  for i in range(dimension)], -2)                                       # (..., f, d, d)
    omega_tilde = np.stack([(1j*_tr(p[..., None, :, :]@pj[(a,)][..., None, :, :]@n_ops)
                             -1j*_tr(p[..., None, :, :]@n_ops@pj[(a,)][..., None, :, :])).real
                            for a in range(dimension)], -2)                              # (..., d, f)
    omega_perp = (1j*_tr(p[..., None, None, :, :]@nn)-1j*_tr(p[..., None, None, :, :]@np.swapaxes(nn, -3, -4))).real
    return dict(N=n_ops, g_tilde=g_tilde, K=k, Omega_tilde=omega_tilde, Omega_perp=omega_perp)


def frame_sums(frame, objects):
    """F1-F6 evaluated with an explicit frame (sums over a', b')."""
    k, ot, op, gt, n_ops = (objects[x] for x in ('K', 'Omega_tilde', 'Omega_perp', 'g_tilde', 'N'))
    return dict(
        F1=np.einsum('...fij,...fmn->...ijmn', k, n_ops),
        F2=np.einsum('...af,...fij->...aij', ot, k),
        F3=np.einsum('...fg,...fij,...gkl->...ijkl', gt, k, k),
        F4=np.einsum('...af,...bf->...ab', ot, ot),
        F5=np.einsum('...fg,...fij,...gkl->...ijkl', op, k, k),
        F6=np.einsum('...mf,...nf->...mn', frame, frame.conj()))


def frame_free_sums(pj, tensors, ginv, vectors, band=0):
    """F1-F6 from P and its derivatives alone (NaN where g^{-1} is masked)."""
    dimension = tensors['g'].shape[-1]
    p = pj[()]
    q = np.eye(p.shape[-1])-p
    v = vectors[..., :, band]
    pair = lambda i, j: pj[tuple(sorted((i, j)))]
    second = np.stack([np.stack([pair(i, j) for j in range(dimension)], -3) for i in range(dimension)], -4)   # (..., d, d, n, n)
    first = np.stack([pj[(b,)] for b in range(dimension)], -3)                                               # (..., d, n, n)
    g, omega, gamma, imq = tensors['g'], tensors['Omega'], tensors['Gamma'], tensors['ImQ3']
    gamma_up = np.einsum('...bc,...cij->...bij', ginv, gamma)
    f1 = (p[..., None, None, :, :]@second@q[..., None, None, :, :]+q[..., None, None, :, :]@second@p[..., None, None, :, :]
          -np.einsum('...bij,...bmn->...ijmn', gamma_up, first))
    f2 = -2*imq-np.einsum('...ab,...bij->...aij', omega, gamma_up)
    pq = _tr(p[..., None, None, None, None, :, :]@second[..., :, :, None, None, :, :]@q[..., None, None, None, None, :, :]
             @second[..., None, None, :, :, :, :]).real
    f3 = pq-np.einsum('...bij,...bkl->...ijkl', gamma_up, gamma)
    f4 = 4*g-np.einsum('...cd,...ac,...bd->...ab', ginv, omega, omega)
    u = np.einsum('...bmn,...n->...bm', first, v)
    w = np.einsum('...mn,...ijnr,...r->...ijm', q, second, v)
    pi = w-np.einsum('...bij,...bm->...ijm', gamma_up, u)
    f5 = -2*np.einsum('...ijm,...klm->...ijkl', pi.conj(), pi).imag
    f6 = 2*q-np.einsum('...bc,...bmn,...np,...cpr->...mr', ginv, first, p, first)
    return dict(F1=f1, F2=f2, F3=f3, F4=f4, F5=f5, F6=f6, Gamma_up=gamma_up)


def tangent_completeness(x, pj, ginv, dimension):
    """F0 right side: X - g^{bc} d_bP 1/2 Tr[d_cP X] for an off-diagonal Hermitian X."""
    first = np.stack([pj[(b,)] for b in range(dimension)], -3)
    coef = 0.5*_tr(first@x[..., None, :, :]).real
    return x-np.einsum('...bc,...bmn,...c->...mn', ginv, first, coef)


def block_decomposition(pj, tensors, ginv, frame_sum_f1, i, j):
    """Right side of d_ijP = Gamma^b_ij d_bP + sum K N - 2 g_ij P + Q(d_iP d_jP + d_jP d_iP)Q."""
    dimension = tensors['g'].shape[-1]
    p = pj[()]
    q = np.eye(p.shape[-1])-p
    gamma_up = np.einsum('...bc,...cij->...bij', ginv, tensors['Gamma'])
    tangent = sum(gamma_up[..., b, i, j, None, None]*pj[(b,)] for b in range(dimension))
    return (tangent+frame_sum_f1[..., i, j, :, :]-2*tensors['g'][..., i, j, None, None]*p
            +q@(pj[(i,)]@pj[(j,)]+pj[(j,)]@pj[(i,)])@q)


def two_band_block(pj, tensors, ginv, i, j):
    """B2 right side (two bands only): Gamma^b_ij d_bP - 2 g_ij (P - Q)."""
    dimension = tensors['g'].shape[-1]
    p = pj[()]
    q = np.eye(p.shape[-1])-p
    gamma_up = np.einsum('...bc,...cij->...bij', ginv, tensors['Gamma'])
    return sum(gamma_up[..., b, i, j, None, None]*pj[(b,)] for b in range(dimension))-2*tensors['g'][..., i, j, None, None]*(p-q)
