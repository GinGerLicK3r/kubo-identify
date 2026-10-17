"""Generic smooth coefficient-table fitting; no Hamiltonian or response knowledge."""
import json
from pathlib import Path
import numpy as np
from scipy import linalg
from qgeom.discovery.spline_basis import clamped_knots, tensor_basis, single_surface_roughness


def second_difference_operator(counts):
    """Stack the same C-order operators used by single_surface_roughness."""
    operators=[]
    for axis, count in enumerate(counts):
        operator=np.ones((1,1))
        for j,c in enumerate(counts):
            operator=np.kron(operator,np.diff(np.eye(c),n=2,axis=0) if j==axis else np.eye(c))
        operators.append(operator)
    return np.vstack(operators)


def coefficient_errors(prediction, target, epsilon):
    delta=np.asarray(prediction)-np.asarray(target)
    norms=np.linalg.norm(target,axis=0)
    return [dict(relative_l2=float(np.linalg.norm(delta[:,j])/max(norms[j],epsilon[j])),
                 absolute_rms=float(np.sqrt(np.mean(delta[:,j]**2))),
                 target_norm=float(norms[j]),epsilon_C=float(epsilon[j]),
                 near_zero=bool(norms[j]<epsilon[j])) for j in range(delta.shape[1])]


class SmoothCoefficientTableModel:
    """Cubic tensor surfaces with raw public coordinates and internal asinh warp."""
    def __init__(self,spectral_names,coefficient_names,spectral_domain,
                 coordinate_warp='asinh',energy_scale=.18,degree=3,n_basis=(18,18)):
        self.spectral_names=list(spectral_names)
        self.coefficient_names=list(coefficient_names)
        self.domain=np.asarray(spectral_domain,dtype=float)
        self.warp=coordinate_warp; self.scale=float(energy_scale)
        self.degree=int(degree); self.counts=list(n_basis)
        if self.warp not in ('asinh','identity') or self.scale<=0 or not np.isfinite(self.scale):
            raise ValueError('Require identity/asinh warp and finite positive scale')
        if self.domain.shape != (len(self.spectral_names),2) or len(self.counts)!=len(self.spectral_names):
            raise ValueError('Inconsistent spectral domain')
        self.knots=[clamped_knots(c,self.degree,*self.warp_coordinates(d)) for c,d in zip(self.counts,self.domain)]
        self.theta=None

    def warp_coordinates(self,values):
        return np.arcsinh(values/self.scale) if self.warp=='asinh' else np.asarray(values)

    def basis(self,spectral):
        if set(spectral)!=set(self.spectral_names):
            raise ValueError('Only named raw spectral coordinates are accepted')
        x=np.column_stack([np.asarray(spectral[n],dtype=float) for n in self.spectral_names])
        if not len(x) or not np.isfinite(x).all():
            raise ValueError('Require finite nonempty coordinates')
        if np.any(x<self.domain[:,0]) or np.any(x>self.domain[:,1]):
            raise ValueError('Raw coordinate outside fixed domain; no clipping/extrapolation')
        return tensor_basis(self.warp_coordinates(x),self.knots,[self.degree]*len(self.knots))

    def fit(self,spectral,coefficients,validation,lambda_path):
        """Select each output independently on validation; never receives test data."""
        basis=self.basis(spectral).toarray()
        vb=self.basis(validation['spectral'])
        values=np.asarray(coefficients,dtype=float)
        vv=np.asarray(validation['coefficients'],dtype=float)
        if values.shape!=(len(basis),len(self.coefficient_names)) or not np.isfinite(values).all():
            raise ValueError('Invalid coefficient table')
        if vv.shape!=(vb.shape[0],values.shape[1]) or not np.isfinite(vv).all():
            raise ValueError('Invalid validation coefficient table')
        self.train_rms=np.sqrt(np.mean(values**2,axis=0))
        scales=np.maximum(self.train_rms,1e-30)
        self.epsilon=1e-8*scales
        target=values/scales
        operator=second_difference_operator(self.counts)
        roughness=single_surface_roughness(self.counts)
        rhs=basis.T@target/len(basis)
        candidates=[]; records=[]
        for lam in lambda_path:
            if lam<0: raise ValueError('Negative smoothness')
            design=basis/np.sqrt(len(basis))
            response=target/np.sqrt(len(basis))
            if lam:
                design=np.vstack((design,np.sqrt(lam)*operator))
                response=np.vstack((response,np.zeros((len(operator),target.shape[1]))))
            cutoff=np.finfo(float).eps*max(design.shape)
            theta,_,rank,singular=linalg.lstsq(design,response,cond=cutoff,lapack_driver='gelsd',check_finite=False)
            gradient=basis.T@(basis@theta-target)/len(basis)+lam*roughness@theta
            kkt=np.linalg.norm(gradient,axis=0)/np.maximum(np.linalg.norm(rhs,axis=0),1e-30)
            physical=theta*scales
            errors=coefficient_errors(vb@physical,vv,self.epsilon)
            train_errors=coefficient_errors(basis@physical,values,self.epsilon)
            candidates.append(physical)
            for j,name in enumerate(self.coefficient_names):
                records.append(dict(coefficient=name,lambda_s=float(lam),**errors[j],
                    training_relative_l2=train_errors[j]['relative_l2'],training_absolute_rms=train_errors[j]['absolute_rms'],
                    kkt_normalized=float(kkt[j]),rank=int(rank),design_rows=int(design.shape[0]),
                    design_columns=int(design.shape[1]),svd_cutoff=float(cutoff),
                    retained_condition=float(singular[0]/singular[rank-1]) if rank else None))
        self.selected=[]
        self.theta=np.empty_like(candidates[0])
        for j,name in enumerate(self.coefficient_names):
            record=min((r for r in records if r['coefficient']==name),key=lambda r:(r['relative_l2'],-r['lambda_s']))
            index=list(lambda_path).index(record['lambda_s'])
            self.theta[:,j]=candidates[index][:,j]
            self.selected.append(dict(record))
        return dict(path=records,selected=self.selected,candidates=np.asarray(candidates))

    def predict(self,spectral):
        if self.theta is None: raise RuntimeError('No fitted coefficient table')
        return self.basis(spectral)@self.theta

    def save(self,path):
        value=dict(spectral_names=self.spectral_names,coefficient_names=self.coefficient_names,
            spectral_domain=self.domain.tolist(),coordinate_warp=self.warp,energy_scale=self.scale,
            degree=self.degree,n_basis=self.counts,theta=self.theta.tolist(),train_rms=self.train_rms.tolist(),
            epsilon=self.epsilon.tolist(),selected=self.selected,knots=[k.tolist() for k in self.knots])
        Path(path).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')

    @classmethod
    def load(cls,path):
        value=json.loads(Path(path).read_text(encoding='utf-8'))
        obj=cls(**{k:value[k] for k in ('spectral_names','coefficient_names','spectral_domain','coordinate_warp','energy_scale','degree','n_basis')})
        for actual,saved in zip(obj.knots,value['knots']):
            if not np.array_equal(actual,saved): raise ValueError('Spline knot mismatch')
        obj.theta=np.asarray(value['theta']); obj.train_rms=np.asarray(value['train_rms'])
        obj.epsilon=np.asarray(value['epsilon']); obj.selected=value['selected']
        return obj
