"""Independent finite-q xy,xx labels by literal conserved and midpoint vertices.

U(k)=exp(K(k)), with K a fourth-degree skew-Hermitian polynomial, and each
band energy is a cubic polynomial. Models are local and need no spatial grid.
Only seed-level model parameters are shared with the projector jet code.
"""
from math import factorial
import numpy as np
from q2_raw_component_data import generator_coefficients, geometry_jets, spectrum_jets


def _adj(m):
    return m.conj().swapaxes(-2,-1)


def _evaluate(coeff, t, derivative=None):
    """Polynomial or its x/y derivative at (t,0); coefficients include factorials."""
    values=[]
    for key,v in coeff.items():
        nx,ny=key.count(0),key.count(1)
        if derivative == 0 and ny == 0 and nx:
            values.append(nx*t**(nx-1)*v)
        elif derivative == 1 and ny == 1:
            values.append(t**nx*v)
        elif derivative is None and ny == 0:
            values.append(t**nx*v)
    return sum(values)


def _eigensystem(generators, t, derivatives):
    k=_evaluate(generators,t)
    h,v=np.linalg.eigh(-1j*k)
    u=(v*np.exp(1j*h)[:,None,:])@_adj(v)
    if not derivatives:
        return u
    # Divided difference of exp at two imaginary eigenvalues, continued through equality.
    a,b=h[:,:,None],h[:,None,:]
    factor=np.exp(.5j*(a+b))*np.sinc((a-b)/(2*np.pi))
    du=[v@(factor*(_adj(v)@_evaluate(generators,t,i)@v))@_adj(v) for i in (0,1)]
    return u,du


def _currents(generators, energies, t):
    u,du=_eigensystem(generators,t,True)
    e=_evaluate(energies,t)
    if np.min(np.diff(e,axis=-1))<=0:
        raise ValueError("Finite-q path crosses a band degeneracy")
    # Return derivatives of U diag(e) U^dagger, using only the finite-k model.
    u=u[:,None]
    weighted=u*e[None,:,None,:]
    out=[]
    for i in range(2):
        off=(du[i][:,None]*e[None,:,None,:])@_adj(u)
        out.append(off+_adj(off)+(u*_evaluate(energies,t,i)[None,:,None,:])@_adj(u))
    return np.stack(out)


def _one_side(generators,energies,t,nodes,weights):
    u=_eigensystem(generators,t,False)
    e=_evaluate(energies,t)
    if np.min(np.diff(e,axis=-1))<=0:
        raise ValueError("Shifted endpoint crosses a band degeneracy")
    gap=e[:,1]-energies[()][:,0]
    if np.min(abs(gap))<1e-6:
        raise ValueError("Singular finite-q denominator")
    endpoints=u[:,:,1]
    conserved=sum(w*_currents(generators,energies,t*z) for z,w in zip(nodes,weights))
    midpoint=_currents(generators,energies,t/2)
    def response(j):
        # <nu(0)|J|gamma(t)> with |nu(0)>=e_0 and gamma=1.
        a=np.einsum("dgsb,gb->dgs",j[:,:,:,0,:],endpoints)
        return (a[0]*a[1].conj()).imag/gap[None,:]**2
    return response(conserved)-response(midpoint)


def finite_q_holdout(n_geometry=12,n_spectra=12,geometry_seed=8265301,
                     spectrum_seed=8265302,steps=(.06,.03,.015),gap_range=(.55,2.1)):
    if len(steps)!=3 or not np.allclose(np.asarray(steps[:-1])/steps[1:],2):
        raise ValueError("Three successively halved q steps are required")
    gen=generator_coefficients(n_geometry,geometry_seed)
    p=geometry_jets(n_geometry,geometry_seed)
    eps=spectrum_jets(n_spectra,spectrum_seed,gap_range=gap_range)
    e={key:np.stack([eb[key] for eb in eps],axis=1)/(factorial(key.count(0))*factorial(key.count(1))) for key in eps[0]}
    nodes,weights=np.polynomial.legendre.leggauss(8)
    nodes,weights=(nodes+1)/2,weights/2
    val=[sum(_one_side(gen,e,sign*h,nodes,weights) for sign in (1,-1))/h**2 for h in steps]
    # Average over +/- q of -i(F_xy(q)-F_yx(-q)) yields Im(F_xy(q)+F_xy(-q)).
    # The q=0 difference vanishes. These two extrapolations remove q^2 and q^4 bias.
    rich=[(4*fine-coarse)/3 for coarse,fine in zip(val[:-1],val[1:])]
    y=(16*rich[1]-rich[0])/15
    norm=np.linalg.norm(y)
    diag=dict(steps=list(steps),quadrature_nodes=8,pairs=n_geometry*n_spectra,
              raw_relative_differences=[float(np.linalg.norm(v-y)/norm) for v in val],
              richardson_relative_differences=[float(np.linalg.norm(v-y)/norm) for v in rich])
    return p,eps,y,diag
