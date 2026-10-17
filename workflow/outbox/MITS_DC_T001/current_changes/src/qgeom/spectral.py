"""Scalar Lorentzian primitives from permitted Eq. (58); no label dependency."""
import numpy as np

def lorentzian(energy,band_energy,mu,gamma):
    return (gamma/np.pi)/((energy+mu-band_energy)**2+gamma**2)

def primitive_integrals(energies,nodes,weights,temperature,mu,gamma,chunk=32):
    shape=energies.shape[:-1];e=np.asarray(energies).reshape(-1,2)
    result=np.zeros((len(e),3))
    for start in range(0,len(nodes),chunk):
        en=nodes[start:start+chunk,None]
        ap=lorentzian(en,e[None,:,1],mu,gamma)
        am=lorentzian(en,e[None,:,0],mu,gamma)
        w=weights[start:start+chunk,None]/(4*temperature*np.cosh(en/(2*temperature))**2)
        result[:,0]+=np.sum(w*ap*ap,axis=0)
        result[:,1]+=np.sum(w*am*am,axis=0)
        result[:,2]+=np.sum(w*ap*am,axis=0)
    return {name:result[:,i].reshape(shape) for i,name in enumerate(('Ipp','Imm','Ipm'))}
