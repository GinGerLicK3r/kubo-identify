"""Generic convex smooth coefficient surfaces from raw coordinates and structures.

No response backend, physical identity, spectral primitive, or named benchmark
is imported. Input mappings are explicit and may contain no extra coordinates.
"""
import json
import warnings
from pathlib import Path
import numpy as np
from scipy import linalg, sparse
from qgeom.discovery.spline_basis import clamped_knots, single_surface_roughness, tensor_basis


class SpectralDomainError(ValueError):
    pass


class SmoothCoefficientModel:
    def __init__(self,spectral_names,structure_names,degree,n_basis,spectral_domain):
        self.spectral_names=tuple(spectral_names);self.structure_names=tuple(structure_names)
        self.degrees=tuple([degree]*len(spectral_names) if np.isscalar(degree) else degree)
        self.counts=tuple(n_basis);self.domain=np.array(spectral_domain,dtype=float)
        if not (len(self.spectral_names)==len(self.counts)==len(self.degrees)==len(self.domain)):
            raise ValueError('Inconsistent spectral dimensions')
        self.knots=[clamped_knots(c,d,*bounds) for c,d,bounds in zip(self.counts,self.degrees,self.domain)]
        self.size=int(np.prod(self.counts));self.theta=np.zeros((len(self.structure_names),self.size))
        self.structure_scales=np.ones(len(self.structure_names));self.target_scale=1.
        self.lambda_s=None;self.lambda_g=None

    def basis(self,spectral):
        if set(spectral)!=set(self.spectral_names):raise ValueError('Unexpected or missing raw spectral coordinates')
        arrays=[np.asarray(spectral[n],dtype=float).reshape(-1) for n in self.spectral_names]
        if not arrays or len({a.size for a in arrays})!=1:raise ValueError('Coordinate shapes differ')
        x=np.column_stack(arrays)
        if not np.isfinite(x).all():raise SpectralDomainError('Nonfinite coordinates')
        if np.any(x<self.domain[:,0]) or np.any(x>self.domain[:,1]):
            raise SpectralDomainError(json.dumps(dict(observed_min=x.min(axis=0).tolist(),
                observed_max=x.max(axis=0).tolist(),fixed_domain=self.domain.tolist())))
        return tensor_basis(x,self.knots,self.degrees)

    def structures(self,structures):
        if set(structures)!=set(self.structure_names):raise ValueError('Unexpected or missing structural channels')
        g=np.column_stack([np.asarray(structures[n],dtype=float).reshape(-1) for n in self.structure_names])
        if not np.isfinite(g).all():raise ValueError('Nonfinite structural inputs')
        return g

    def design(self,spectral,structures):
        b=self.basis(spectral);g=self.structures(structures)/self.structure_scales
        if len(g)!=b.shape[0]:raise ValueError('Coordinate and structural rows differ')
        return sparse.hstack([b.multiply(g[:,a,None]) for a in range(len(self.structure_names))],format='csr')

    def prepare(self,spectral,structures,target):
        """Training-only RMS normalization and sparse sufficient statistics."""
        y=np.asarray(target,dtype=float).reshape(-1);g=self.structures(structures)
        if len(g)!=len(y) or not np.isfinite(y).all():raise ValueError('Invalid target')
        self.target_scale=float(np.sqrt(np.mean(y*y)))
        if self.target_scale==0:raise ValueError('Zero training target RMS')
        rms=np.sqrt(np.mean(g*g,axis=0));self.structure_scales=np.where(rms>0,rms,1.)
        z=self.design(spectral,structures);ys=y/self.target_scale
        gram=(z.T@z).toarray()/len(y);rhs=np.asarray(z.T@ys).ravel()/len(y)
        weights=np.sqrt(np.maximum(np.diag(gram).reshape(len(rms),self.size).sum(axis=1),0))
        rough=linalg.block_diag(*([single_surface_roughness(self.counts)]*len(rms)))
        return dict(gram=gram,rhs=rhs,roughness=rough,weights=weights,y_square=float(np.mean(ys*ys)),
            rows=len(y),zero_structures=np.flatnonzero(rms==0).tolist(),design_nnz=int(z.nnz))

    @property
    def active_channels(self):
        return tuple(n for n,t in zip(self.structure_names,self.theta) if np.linalg.norm(t)>0)

    def set_fit(self,theta,lambda_s,lambda_g=0.):
        self.theta=np.asarray(theta,dtype=float).reshape(len(self.structure_names),self.size)
        self.lambda_s=float(lambda_s);self.lambda_g=float(lambda_g)
        return self

    def coefficients(self,spectral):
        return np.asarray(self.basis(spectral)@self.theta.T)*(self.target_scale/self.structure_scales)

    def coefficient(self,channel,**spectral):
        return self.coefficients(spectral)[:,self.structure_names.index(channel)]

    def predict(self,spectral,structures):
        return np.sum(self.coefficients(spectral)*self.structures(structures),axis=1)

    def to_dict(self):
        return dict(spectral_names=list(self.spectral_names),structure_names=list(self.structure_names),
            degree=list(self.degrees),n_basis=list(self.counts),spectral_domain=self.domain.tolist(),
            knots=[k.tolist() for k in self.knots],theta=self.theta.tolist(),
            structure_scales=self.structure_scales.tolist(),target_scale=self.target_scale,
            lambda_s=self.lambda_s,lambda_g=self.lambda_g,active_channels=list(self.active_channels))

    @classmethod
    def from_dict(cls,data):
        obj=cls(**{k:data[k] for k in ('spectral_names','structure_names','degree','n_basis','spectral_domain')})
        if any(not np.array_equal(k,v) for k,v in zip(obj.knots,data['knots'])):raise ValueError('Knot definition mismatch')
        obj.theta=np.asarray(data['theta'],dtype=float);obj.structure_scales=np.asarray(data['structure_scales'])
        obj.target_scale=float(data['target_scale']);obj.lambda_s=data['lambda_s'];obj.lambda_g=data['lambda_g']
        return obj

    def save(self,path):
        Path(path).write_text(json.dumps(self.to_dict(),indent=2,allow_nan=False)+'\n',encoding='utf-8')

    @classmethod
    def load(cls,path):return cls.from_dict(json.loads(Path(path).read_text(encoding='utf-8')))


def quadratic_solve(h,b):
    """No ridge floor: fall back to a minimum-norm solve if singular."""
    with warnings.catch_warnings():
        warnings.simplefilter('error',linalg.LinAlgWarning)
        try:return linalg.solve(h,b,assume_a='pos',check_finite=False), 'positive_solve'
        except (linalg.LinAlgError,linalg.LinAlgWarning):
            return linalg.lstsq(h,b,cond=1e-12,lapack_driver='gelsd',check_finite=False)[0], 'minimum_norm_lstsq'


def kkt_residual(h,b,x,lam,weights,size):
    gradient=(h@x-b).reshape(-1,size);groups=x.reshape(-1,size);norms=np.linalg.norm(groups,axis=1)
    residual=[]
    for a,norm in enumerate(norms):
        if weights[a]==0:residual.append(float(np.linalg.norm(gradient[a])));continue
        residual.append(float(np.linalg.norm(gradient[a]+lam*weights[a]*groups[a]/norm)) if norm>0
                        else max(float(np.linalg.norm(gradient[a]))-lam*weights[a],0.))
    denominator=max(float(np.linalg.norm(b)),lam*float(np.linalg.norm(weights)),1e-30)
    return float(np.linalg.norm(residual)/denominator),residual,denominator


def refit(problem,lambda_s,support,size,tolerance=1e-8):
    h=problem['gram']+lambda_s*problem['roughness'];b=problem['rhs'];theta=np.zeros_like(b)
    ids=np.concatenate([np.arange(a*size,(a+1)*size) for a in support]) if support else np.array([],dtype=int)
    method='empty'
    if len(ids):theta[ids],method=quadratic_solve(h[np.ix_(ids,ids)],b[ids])
    residual=float(np.linalg.norm((h@theta-b)[ids])/max(np.linalg.norm(b[ids]),1e-30)) if len(ids) else 0.
    result=dict(theta=theta.tolist(),support=list(support),lambda_s=float(lambda_s),lambda_g=0.,
        kkt_normalized=residual,converged=residual<=tolerance,method=method,
        objective=float(.5*theta@h@theta-b@theta+.5*problem['y_square']))
    return result


def group_prox(value,thresholds,size):
    groups=value.reshape(-1,size);norms=np.linalg.norm(groups,axis=1)
    factors=np.maximum(1.-thresholds/np.maximum(norms,1e-300),0.)
    return (groups*factors[:,None]).reshape(-1)


def fit_groups(problem,lambda_s,lambda_g,size,settings,start=None,progress=None):
    """Deterministic FISTA with global KKT checks and objective-decreasing Newton steps."""
    h=problem['gram']+lambda_s*problem['roughness'];b=problem['rhs'];w=problem['weights']
    x=np.zeros_like(b) if start is None else np.asarray(start).copy();z=x.copy();t=1.
    lipschitz=max(float(np.max(np.sum(np.abs(h),axis=1))),1e-30)
    objective=lambda v:float(.5*v@h@v-b@v+.5*problem['y_square']+lambda_g*np.dot(w,np.linalg.norm(v.reshape(-1,size),axis=1)))
    old=objective(x);polishes=0;history=[]
    for iteration in range(settings['max_iterations']+1):
        residual,blocks,den=kkt_residual(h,b,x,lambda_g,w,size)
        if iteration%50==0 or residual<=settings['kkt_tolerance']:
            history.append(dict(iteration=iteration,objective=old,kkt_normalized=residual))
        if residual<=settings['kkt_tolerance'] or iteration==settings['max_iterations']:break
        candidate=group_prox(z-(h@z-b)/lipschitz,lambda_g*w/lipschitz,size)
        candidate.reshape(-1,size)[w==0]=0
        value=objective(candidate)
        if value>old:
            z=x.copy();t=1.
            candidate=group_prox(z-(h@z-b)/lipschitz,lambda_g*w/lipschitz,size)
            candidate.reshape(-1,size)[w==0]=0;value=objective(candidate)
        next_t=(1+np.sqrt(1+4*t*t))/2
        next_z=candidate+(t-1)/next_t*(candidate-x)
        if np.dot(z-candidate,candidate-x)>0:next_t=1.;next_z=candidate.copy()
        x,z,t,old=candidate,next_z,next_t,value
        if (iteration+1)%settings['newton_every']==0:
            norms=np.linalg.norm(x.reshape(-1,size),axis=1);active=np.flatnonzero(norms>0)
            if len(active):
                ids=np.concatenate([np.arange(a*size,(a+1)*size) for a in active])
                hx=h[np.ix_(ids,ids)].copy();gradient=(h@x-b)[ids]
                for j,a in enumerate(active):
                    sl=slice(j*size,(j+1)*size);u=x[a*size:(a+1)*size]/norms[a]
                    gradient[sl]+=lambda_g*w[a]*u
                    hx[sl,sl]+=lambda_g*w[a]/norms[a]*(np.eye(size)-np.outer(u,u))
                delta,_=quadratic_solve(hx,-gradient)
                step=1.;slope=float(gradient@delta)
                if slope<0:
                    for _ in range(settings['backtracking_max']):
                        candidate=x.copy();candidate[ids]+=step*delta;value=objective(candidate)
                        if value<=old+1e-4*step*slope:
                            x=candidate;z=x.copy();t=1.;old=value;polishes+=1;break
                        step*=.5
        if progress and (iteration+1)%500==0:progress(dict(iteration=iteration+1,kkt_normalized=residual,objective=old))
    support=np.flatnonzero(np.linalg.norm(x.reshape(-1,size),axis=1)>0).tolist()
    return dict(theta=x.tolist(),support=support,lambda_s=float(lambda_s),lambda_g=float(lambda_g),
        iterations=iteration,newton_polishes=polishes,kkt_normalized=residual,kkt_blocks=blocks,kkt_denominator=den,
        converged=residual<=settings['kkt_tolerance'],objective=old,lipschitz=lipschitz,history=history)
