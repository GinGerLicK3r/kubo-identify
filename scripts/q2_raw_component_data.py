"""Independent jets of local three-band Hamiltonians, and a microscopic xy,xx label.

Each sample is a germ H(k) = exp(K(k)) diag(e(k)) exp(-K(k)) about k=0.
No numerical differences, eigenvector gauges, or named-geometry formulas enter.
"""
from itertools import combinations_with_replacement
from math import factorial, comb
import numpy as np


def indices(order):
    return [a for n in range(order+1) for a in combinations_with_replacement(range(2), n)]


def splits(index):
    nx, ny = index.count(0), index.count(1)
    for i in range(nx+1):
        for j in range(ny+1):
            yield (0,)*i+(1,)*j, (0,)*(nx-i)+(1,)*(ny-j), comb(nx,i)*comb(ny,j)


def generator_coefficients(count, seed, bands=3):
    """Taylor coefficients of the skew-Hermitian polynomial K(k), with K(0)=0."""
    rng = np.random.default_rng(seed)
    keys = indices(4)
    identity = np.broadcast_to(np.eye(bands), (count,bands,bands))
    generators = {}
    for key in keys[1:]:
        a = rng.normal(size=identity.shape) + 1j*rng.normal(size=identity.shape)
        anti = (a-a.conj().swapaxes(-2,-1)) / np.sqrt(4*bands)
        generators[key] = anti/(factorial(key.count(0))*factorial(key.count(1)))
    return generators


def geometry_jets(count, seed, bands=3):
    """P[band][axis_tuple] contains count independent projector jets; U(0)=I."""
    keys = indices(4)
    identity = np.broadcast_to(np.eye(bands),(count,bands,bands))
    generators = generator_coefficients(count,seed,bands)
    # Ordinary Taylor coefficients of the unitary exponential through degree four.
    u = {():identity}
    power = dict(u)
    for exponent in range(1,5):
        new = {}
        for key in keys:
            pieces = [power[a]@generators[b] for a,b,_ in splits(key)
                      if a in power and b in generators]
            if pieces:
                new[key] = sum(pieces)
                u[key] = u.get(key,0)+new[key]/factorial(exponent)
        power = new
    projectors = []
    for band in range(bands):
        p = {}
        for key in keys:
            coeff = sum(u[a][...,:,band,None]*u[b][...,None,:,band].conj()
                        for a,b,_ in splits(key))
            p[key] = coeff*factorial(key.count(0))*factorial(key.count(1))
        projectors.append(p)
    return projectors


def spectrum_jets(count, seed, bands=3, gap_range=(.45,2.4)):
    """Independent adjacent positive gaps, a random common shift, and free energy jets."""
    rng = np.random.default_rng(seed)
    base = rng.normal(scale=.7,size=count)
    gaps = rng.uniform(*gap_range,size=(count,bands-1))
    values = np.concatenate([base[:,None],base[:,None]+np.cumsum(gaps,axis=1)],axis=1)
    return [{():values[:,b], **{k:rng.normal(scale=.75,size=count) for k in indices(3)[1:]}}
            for b in range(bands)]


def geometry_context(p):
    g,bands,_ = p[0][()].shape
    return dict(P=p, dimension=2, order=4, bands=bands,
                energies=np.broadcast_to(np.arange(bands),(g,bands)),
                vectors=np.broadcast_to(np.eye(bands),(g,bands,bands)))


def _entry(p,eps,index,i,j):
    """Cartesian G x S table of (d^index H)_ij in the local eigenframe."""
    return sum(f*np.outer(pb[b][:,i,j],eb[a])
               for pb,eb in zip(p,eps) for a,b,f in splits(index))


def label_matrix(p,eps,nu=0,gamma=1):
    # Difference of microscopic vertices at qx^2: the identical zero/first
    # order pieces cancel; either current contributes (1/3 - 1/4)/2!.
    t1 = _entry(p,eps,(0,0,0),nu,gamma)*_entry(p,eps,(1,),gamma,nu)
    t2 = _entry(p,eps,(0,),nu,gamma)*_entry(p,eps,(0,0,1),gamma,nu)
    return (t1+t2).imag/(12*(eps[gamma][()]-eps[nu][()])[None,:]**2)


def verify_reference(p,eps,cr=None,nu=0,gamma=1):
    """Spot check (first three geometries x three spectra) against full Kubo series."""
    if cr is None:
        import sys
        from pathlib import Path
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from third_party.phu_phase5.runtime import correction as cr
    psmall = [{k:v[:3] for k,v in pb.items()} for pb in p]
    esmall = [{k:v[:3] for k,v in e.items()} for e in eps]
    g = len(psmall[0][()])
    s = len(esmall[0][()])
    ps = [{k:np.repeat(v,s,axis=0) for k,v in pb.items()} for pb in psmall]
    es = [{k:np.tile(v,g) for k,v in e.items()} for e in esmall]
    ctx = geometry_context(ps)
    ctx['eps'] = es
    ctx['energies'] = np.stack([e[()] for e in es],axis=-1)
    ctx['H'] = {k:sum(f*e[a][:,None,None]*pb[b] for e,pb in zip(es,ps) for a,b,f in splits(k))
                for k in indices(3)}
    ref = cr.pair_coefficients(ctx,nu,gamma,'difference',2)[2][:,0,1,0]
    ours = label_matrix(psmall,esmall,nu,gamma).ravel()
    np.testing.assert_allclose(ref,ours,rtol=3e-12,atol=1e-12)
    return float(np.max(abs(ref-ours)))
