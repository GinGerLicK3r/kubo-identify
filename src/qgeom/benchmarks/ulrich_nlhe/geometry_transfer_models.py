"""T009 input models only: fixed quadratic jets and smooth Fourier textures."""
import numpy as np
from qgeom.core.model import ModelMetadata

PAULI=np.array([[[1,0],[0,1]],[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
METADATA=ModelMetadata(dimensionality=2,domain=((-np.pi,np.pi),(-np.pi,np.pi)),band_count=2)


def pauli_matrix(coefficients):
    return np.einsum('...v,vij->...ij',coefficients,PAULI)


def generate_local_bank(cfg):
    """One generator, prescribed anchor/J/K draw order; no rejection."""
    spec=cfg['new_local_probes'];rng=np.random.Generator(np.random.PCG64(spec['seed']))
    hs=[];js=[];ks=[];uj=[];uk=[]
    for anchor in spec['spectral_anchors']:
        j=rng.uniform(-1,1,size=(32,2,4));k=rng.uniform(-1,1,size=(32,3,4))
        uj.append(j);uk.append(k)
        hs.append(np.broadcast_to(np.diag(anchor),(32,2,2)).copy())
        js.append(pauli_matrix(j*np.asarray(spec['first_scales'])))
        independent=pauli_matrix(k*np.asarray(spec['second_scales']))
        full=np.empty((32,2,2,2,2),complex)
        full[:,0,0]=independent[:,0];full[:,0,1]=full[:,1,0]=independent[:,1];full[:,1,1]=independent[:,2]
        ks.append(full)
    return dict(H0=np.stack(hs),J=np.stack(js),K=np.stack(ks),
                unscaled_J=np.stack(uj),unscaled_K=np.stack(uk),local_indices=np.arange(32),
                anchors=np.asarray(spec['spectral_anchors']))


class LocalQuadraticModel:
    metadata=METADATA
    def __init__(self,h,j,k):self.h,self.j,self.k=map(np.asarray,(h,j,k))
    def hamiltonian(self,q,params):
        return self.h+np.einsum('...a,...aij->...ij',q,self.j)+.5*np.einsum('...a,...b,...abij->...ij',q,q,self.k)
    def derivative(self,q,axis,params):
        return self.j[...,axis,:,:]+np.einsum('...b,...bij->...ij',q,self.k[...,axis,:,:,:])
    def second_derivative(self,q,a,b,params):return self.k[...,a,b,:,:]


def fourier_jet(k,constant,terms):
    k=np.asarray(k);shape=k.shape[:-1]
    value=np.full(shape,constant,dtype=float);first=np.zeros(shape+(2,));second=np.zeros(shape+(2,2))
    for amplitude,kind,lx,ly in terms:
        wave=np.array([lx,ly]);angle=k@wave
        if kind=='sin':v=np.sin(angle);dv=np.cos(angle)
        elif kind=='cos':v=np.cos(angle);dv=-np.sin(angle)
        else:raise ValueError('Unknown frozen Fourier term')
        value+=amplitude*v
        first+=amplitude*dv[...,None]*wave
        second-=amplitude*v[...,None,None]*np.outer(wave,wave)
    return value,first,second


def _normalized_jet(d,first,second):
    """Ordinary model chain rule; spatial axes precede vector components."""
    rho=np.linalg.norm(d,axis=-1);n=d/rho[...,None]
    rho_i=np.einsum('...v,...iv->...i',n,first)
    rho_ij=(np.einsum('...iv,...jv->...ij',first,first)-rho_i[..., :,None]*rho_i[...,None,:])/rho[...,None,None]
    rho_ij+=np.einsum('...v,...ijv->...ij',n,second)
    ni=(first-n[...,None,:]*rho_i[..., :,None])/rho[...,None,None]
    nij=(second-n[...,None,None,:]*rho_ij[...,None]
         -ni[..., :,None,:]*rho_i[...,None,:,None]
         -ni[...,None,:,:]*rho_i[..., :,None,None])/rho[...,None,None,None]
    return n,ni,nij,rho


class PeriodicTextureModel:
    metadata=METADATA
    def __init__(self,spec,spectrum):
        self.spec=spec;self.spectrum=spectrum;self._cache_k=None;self._cache=None
    def jets(self,k):
        # The adapters never mutate a coordinate array after passing it here.
        if self._cache_k is k:return self._cache
        spectrum=self.spectrum;spec=self.spec
        c,ci,cij=fourier_jet(k,0.,spectrum['c0_terms'])
        r,ri,rij=fourier_jet(k,spectrum['r_constant'],spectrum['r_terms'])
        ds=[fourier_jet(k,spec['d_constant'][i],spec['d_terms'][name]) for i,name in enumerate(('x','y','z'))]
        d=np.stack([v[0] for v in ds],axis=-1)
        di=np.stack([v[1] for v in ds],axis=-1);dij=np.stack([v[2] for v in ds],axis=-1)
        n,ni,nij,rho=_normalized_jet(d,di,dij)
        vector=r[...,None]*n
        vi=ri[...,None]*n[...,None,:]+r[...,None,None]*ni
        vij=(rij[...,None]*n[...,None,None,:]+ri[..., :,None,None]*ni[...,None,:,:]
             +ri[...,None,:,None]*ni[..., :,None,:]+r[...,None,None,None]*nij)
        result=dict(H=pauli_matrix(np.concatenate((c[...,None],vector),axis=-1)),
            J=pauli_matrix(np.concatenate((ci[...,None],vi),axis=-1)),
            K=pauli_matrix(np.concatenate((cij[...,None],vij),axis=-1)),
            center=c,radius=r,norm=rho,n=n,ni=ni,nij=nij)
        self._cache_k=k;self._cache=result
        return result
    def hamiltonian(self,k,params):
        return self.jets(k)['H']+float(params.get('center_offset',0.))*np.eye(2)
    def derivative(self,k,axis,params):return self.jets(k)['J'][...,axis,:,:]
    def second_derivative(self,k,a,b,params):return self.jets(k)['K'][...,a,b,:,:]


def shifted_grid(n,cfg):
    shift=cfg['periodic_sampling']['fractional_cell_shift']
    indices=np.stack(np.meshgrid(np.arange(n),np.arange(n),indexing='ij'),axis=-1).reshape(-1,2)
    k=-np.pi+2*np.pi*(indices+np.asarray(shift))/n
    return k,indices
