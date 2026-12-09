"""Random non-degenerate n-band Fourier Hamiltonians for Phase 3 (study code, user's lane).

H[k] = sum_nu M_nu exp(i nu.k), with harmonics (1,0), (0,1), (1,1), (1,-1), (2,0), (0,2) in 2D and
the 3D analogues (all (1,0,0)-type, (2,0,0)-type and (1,+-1,0)-type vectors). Bands are ordered by
energy, eps^1 < eps^2 < ... < eps^n; every adjacent pair must stay separated on the whole grid.
Parameters are stored as JSON (real and imaginary parts of each M_nu) so model files can be
committed before anything is evaluated on them.
"""
import itertools
import numpy as np
from .fourier_model import FourierModel, grid  # noqa: F401

HARMONICS = {2: ((1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2)),
             3: ((1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (0, 2, 0), (0, 0, 2),
                 (1, 1, 0), (1, -1, 0), (0, 1, 1), (0, 1, -1), (1, 0, 1), (1, 0, -1))}
GAP_GRID = {2: 64, 3: 24}


def random_parameters(rng, bands, dimension, spread, hopping):
    """Onsite levels linspace(-spread, spread) plus a random Hermitian onsite and random hoppings."""
    onsite = rng.normal(size=(bands, bands))+1j*rng.normal(size=(bands, bands))
    onsite = np.diag(np.linspace(-spread, spread, bands))+0.25*hopping*(onsite+onsite.conj().T)
    terms = [((0,)*dimension, onsite)]
    for nu in HARMONICS[dimension]:
        a = (rng.normal(size=(bands, bands))+1j*rng.normal(size=(bands, bands)))*hopping/(1+sum(abs(x) for x in nu))
        terms.append((nu, a))
    return dict(family='multiband_fourier', dimension=dimension, bands=bands, spread=float(spread),
                hopping=float(hopping),
                terms=[[list(nu), m.real.tolist(), m.imag.tolist()] for nu, m in terms])


def build(p):
    """FourierModel from stored parameters (each stored M_nu also gets its Hermitian partner M_{-nu})."""
    terms = {}
    for nu, re, im in p['terms']:
        m = np.asarray(re)+1j*np.asarray(im)
        nu = tuple(nu)
        if not any(nu):
            terms[nu] = 0.5*(m+m.conj().T)
            continue
        minus = tuple(-x for x in nu)
        terms[nu] = terms.get(nu, 0)+m
        terms[minus] = terms.get(minus, 0)+m.conj().T
    return FourierModel([(np.array(nu), m) for nu, m in terms.items()])


def adjacent_gaps(model, dimension, n=None):
    """Minimum over the grid of eps^{alpha+1} - eps^alpha, for each adjacent pair."""
    k = grid(n or GAP_GRID[dimension], dimension)
    e = np.linalg.eigvalsh(model.hamiltonian(k))
    return [float(g) for g in (e[..., 1:]-e[..., :-1]).reshape(-1, e.shape[-1]-1).min(axis=0)]


def lattice_chern(model, band, n=64):
    """Fukui-Hatsugai-Suzuki Chern number of one band in 2D (sign as in Omega = iTr[P(d_xP d_yP - d_yP d_xP)])."""
    k = grid(n, 2)
    _, u = np.linalg.eigh(model.hamiltonian(k))
    v = u[..., :, band]
    link = lambda axis: (lambda x: x/np.abs(x))(np.sum(v.conj()*np.roll(v, -1, axis=axis), axis=-1))
    ux, uy = link(0), link(1)
    phase = np.angle(ux*np.roll(uy, -1, axis=0)*np.conj(np.roll(ux, -1, axis=1))*np.conj(uy))
    return float(-phase.sum()/(2*np.pi))


def ordered_assignments(bands, slots):
    """Every ordered choice of `slots` distinct band indices (for nu, gamma, mu, lambda)."""
    return list(itertools.permutations(range(bands), slots))
