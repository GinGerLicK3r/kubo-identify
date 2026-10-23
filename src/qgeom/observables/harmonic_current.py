"""Clean highest-harmonic electric current for a complete Peierls lattice model.

Units: |electron charge| = hbar = lattice spacing = 1. H_A(k)=H(k+A),
J_A=-dH(k+A)/dk, A(t)=a exp(-i wt)+a* exp(i wt), E_+=i*w*a.
Only the leading n-th harmonic (degree n in a) is calculated, not Kerr,
rectification, a pulse spectrum, or a dissipative steady state.
"""
from math import factorial
import numpy as np
from qgeom.observables.liouville import solve_liouville


def highest_harmonic_current(hamiltonian_derivatives, frequency, max_order=5,
                             occupied_bands=1, denominator_tolerance=1e-10):
    """Return coefficients J[n*w]/a**n and J[n*w]/E_+**n.

    Input item r is the actual r-th derivative, not divided by r!.
    Derivatives through max_order+1 are required, including current contacts.
    The finite orbital basis and Peierls coupling define the complete model;
    arbitrary band truncations or k-dependent basis changes are not covered.
    """
    if isinstance(max_order, bool) or int(max_order) != max_order or max_order < 1:
        raise ValueError('Positive integer max_order required')
    max_order = int(max_order)
    jets = np.asarray(hamiltonian_derivatives, dtype=complex)
    if jets.ndim != 3 or jets.shape[1] != jets.shape[2] or len(jets) < max_order+2:
        raise ValueError('Require square Hamiltonian derivatives through order n+1')
    if not np.isfinite(jets).all() or not np.allclose(jets, jets.conj().swapaxes(-1,-2), atol=1e-12, rtol=0):
        raise ValueError('Finite Hermitian derivatives required')
    if not np.isfinite(frequency) or frequency <= 0:
        raise ValueError('Positive finite frequency required')
    if not np.isfinite(denominator_tolerance) or denominator_tolerance <= 0:
        raise ValueError('Positive denominator tolerance required')
    nband = jets.shape[-1]
    if isinstance(occupied_bands, bool) or int(occupied_bands) != occupied_bands or not 0 < occupied_bands < nband:
        raise ValueError('Require an integer filled subspace and an empty subspace')
    occupied_bands = int(occupied_bands)
    energy, vectors = np.linalg.eigh(jets[0])
    gap = float(energy[occupied_bands]-energy[occupied_bands-1])
    if max_order*frequency >= gap:
        raise ValueError('Pilot requires every output harmonic strictly below the direct gap')
    denominators = np.asarray([np.min(abs(n*frequency-energy[:,None]+energy[None,:]))
                              for n in range(1,max_order+1)])
    if np.min(denominators) <= denominator_tolerance:
        raise ValueError('Resonant full Liouvillian; this implementation does not regularize it')
    p = vectors[:,:occupied_bands]@vectors[:,:occupied_bands].conj().T
    rho = [p]
    residuals = []
    for n in range(1,max_order+1):
        source = sum((jets[r]@rho[n-r]-rho[n-r]@jets[r])/factorial(r)
                     for r in range(1,n+1))
        solved = solve_liouville(jets[0], source, n*frequency, eta=0.)
        rho.append(solved['density'])
        residuals.append(float(solved['relative_residual']))
    contacts = np.zeros((max_order+1,max_order+1), dtype=complex)
    for n in range(max_order+1):
        for r in range(n+1):
            contacts[n,r] = -np.trace(jets[r+1]@rho[n-r])/factorial(r)
    vector_potential = contacts.sum(axis=1)
    conductivity = np.asarray([vector_potential[n]/(1j*frequency)**n
                               for n in range(1,max_order+1)])
    purity = [float(np.linalg.norm(sum(rho[r]@rho[n-r] for r in range(n+1))-rho[n]))
              for n in range(1,max_order+1)]
    return dict(rho=np.asarray(rho), vector_potential_coefficients=vector_potential,
                conductivity=conductivity, current_contact_sectors=contacts,
                equation_relative_residuals=np.asarray(residuals),
                trace_errors=np.asarray([abs(np.trace(r)) for r in rho[1:]]),
                projector_coefficient_errors=np.asarray(purity), gap=gap,
                minimum_denominators=denominators,
                preparation='clean adiabatically continued filled-band projector')


def lehmann_highest_harmonics(hamiltonian_derivatives, frequency, max_order=5,
                              occupied_bands=1):
    """Entrywise spectral check; independent of the orbital Liouvillian solver.

    This checks vectorization and contraction, not an independent microscopic
    response definition. The direct finite-field Floquet check supplies that.
    """
    h = np.asarray(hamiltonian_derivatives, dtype=complex)
    energy, u = np.linalg.eigh(h[0])
    if frequency <= 0 or max_order*frequency >= energy[occupied_bands]-energy[occupied_bands-1]:
        raise ValueError('Require positive frequency below every output threshold')
    h = np.asarray([u.conj().T@v@u for v in h])
    rho = [np.diag(np.arange(len(energy)) < occupied_bands).astype(complex)]
    for n in range(1,max_order+1):
        source = np.zeros_like(h[0])
        for r in range(1,n+1):
            source += (h[r]@rho[n-r]-rho[n-r]@h[r])/factorial(r)
        rho.append(source/(n*frequency-energy[:,None]+energy[None,:]))
    return np.asarray([-sum(np.trace(h[r+1]@rho[n-r])/factorial(r) for r in range(n+1))
                       for n in range(max_order+1)])
