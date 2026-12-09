"""Exact projector and energy jets of every band of a non-degenerate Hamiltonian (Phase 3, Task A).

For band alpha, d^I P^alpha and d^I eps^alpha come from projector_jets.projector_jets and
energy_jets (the P^2 = P, [H, P] = 0 recursion), applied band by band in one eigenbasis. Bands are
ordered by energy, eps^1 < ... < eps^n (code index 0 .. n-1). Every band must be isolated from all
others at every point; a degeneracy raises, because the interband connections are then singular.

Multi-indices are sorted axis tuples as in projector_jets; () is the undifferentiated quantity.
"""
import itertools
import numpy as np
from .projector_jets import model_jets, projector_jets, energy_jets, multi_indices


def leibniz_splits(index):
    """All (A, B) splitting the positions of a sorted multi-index, A and B possibly empty."""
    n = len(index)
    for mask in range(2**n):
        yield (tuple(index[i] for i in range(n) if mask >> i & 1),
               tuple(index[i] for i in range(n) if not mask >> i & 1))


def band_jets(hjets, energies, vectors, dimension, order, gap_tol=1e-10):
    """{'P': [ {I: d^I P^alpha} ], 'eps': [ {I: d^I eps^alpha} ], 'H': hjets, ...} for every band.

    hjets maps sorted multi-indices to d^I H (at least the closure of all indices up to `order`).
    `vectors` may carry arbitrary eigenvector phases; every output is gauge invariant.
    """
    energies, vectors = np.asarray(energies), np.asarray(vectors)
    indices = multi_indices(dimension, order)
    nb = vectors.shape[-1]
    p = [projector_jets(energies, vectors, hjets, b, indices, gap_tol) for b in range(nb)]
    e = [energy_jets(energies, vectors, hjets, b, indices, gap_tol) for b in range(nb)]
    return dict(P=p, eps=e, H=hjets, dimension=dimension, order=order, bands=nb, energies=energies,
                vectors=vectors)


def model_band_jets(model, k, order, vectors=None, h_order=None, gap_tol=1e-10):
    """Band jets of a model with an analytic hamiltonian_jet, at momenta k (..., d).

    H jets are kept to h_order (default order + 1, so that d^I d_jH is available for velocity
    insertions). `vectors` (optional) replaces the eigenvectors of H, e.g. with random phases.
    """
    d = model.metadata.dimensionality
    hj = model_jets(model, k, {}, multi_indices(d, h_order or order+1))
    e, u = np.linalg.eigh(hj[()])
    return band_jets(hj, e, u if vectors is None else vectors, d, order, gap_tol)


def random_phases(vectors, rng):
    """Eigenvectors multiplied by independent random phases, column by column and point by point."""
    phases = np.exp(2j*np.pi*rng.random(vectors.shape[:-2]+(1, vectors.shape[-1])))
    return vectors*phases


def product_jet(jets_a, jets_b, index):
    """d^index (A B) by the Leibniz rule over derivative positions."""
    return sum(jets_a[a]@jets_b[b] for a, b in leibniz_splits(tuple(sorted(index))))


def structure_residuals(ctx):
    """Exact algebraic checks of the jets, as max abs residuals per derivative order.

    orthogonality: d^I (P^alpha P^beta) - delta^{alpha beta} d^I P^alpha, all alpha, beta;
    completeness:  sum_alpha d^I P^alpha - delta_{I, ()} 1;
    spectral:      sum_alpha d^I (eps^alpha P^alpha) - d^I H.
    """
    p, e, nb, d = ctx['P'], ctx['eps'], ctx['bands'], ctx['dimension']
    eye = np.eye(nb)
    out = {}
    for index in [()]+multi_indices(d, ctx['order']):
        o = len(index)
        r = out.setdefault(o, dict(orthogonality=0., completeness=0., spectral=0.))
        for a, b in itertools.product(range(nb), repeat=2):
            res = product_jet(p[a], p[b], index)-(p[a][index] if a == b else 0)
            r['orthogonality'] = max(r['orthogonality'], float(np.abs(res).max()))
        res = sum(p[a][index] for a in range(nb))-(eye if o == 0 else 0)
        r['completeness'] = max(r['completeness'], float(np.abs(res).max()))
        res = sum(e[a][s][..., None, None]*p[a][t] for a in range(nb) for s, t in leibniz_splits(index))
        r['spectral'] = max(r['spectral'], float(np.abs(res-ctx['H'][index]).max()))
    return out
