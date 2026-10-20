"""Generic continuous-domain validation."""
import numpy as np
from scipy.spatial import cKDTree
class CoverageError(ValueError): pass


class CoverageGuard:
    def __init__(self,dependency,domains,training,scale=.18,constraints=(),warp='asinh',support_policy='observed_box'):
        self.dependency=list(dependency); self.domains=np.asarray(domains,dtype=float)
        self.training=np.asarray(training,dtype=float); self.scale=float(scale); self.constraints=list(constraints)
        self.warp=warp
        if support_policy not in ('observed_box','declared_domain'): raise ValueError('Unknown support policy')
        self.support_policy=support_policy
        if warp not in ('identity','asinh') or not np.isfinite(scale) or scale<=0: raise ValueError('Invalid coordinate warp')
        if self.training.ndim!=2 or self.training.shape[1]!=len(dependency) or not np.isfinite(self.training).all():
            raise ValueError('Invalid training support')
        self.minimum=self.training.min(axis=0); self.maximum=self.training.max(axis=0)

    def coordinates(self,spectral):
        if set(self.dependency)-set(spectral): raise CoverageError('Required raw coordinate missing')
        x=np.column_stack([np.atleast_1d(spectral[n]) for n in self.dependency]).astype(float)
        if not len(x) or not np.isfinite(x).all(): raise CoverageError('Nonfinite/empty raw coordinates')
        if np.any(x<self.domains[:,0]) or np.any(x>self.domains[:,1]): raise CoverageError('Outside fixed raw domain')
        if self.support_policy=='observed_box' and (np.any(x<self.minimum) or np.any(x>self.maximum)):
            raise CoverageError('Outside actual training min/max')
        for constraint in self.constraints:
            weights=np.array([constraint['weights'].get(n,0.) for n in self.dependency])
            if np.any(x@weights<=constraint['lower_exclusive']): raise CoverageError('Outside admissible linear domain')
        return x

    def nearest(self,spectral):
        x=self.coordinates(spectral)
        transform=lambda a:np.arcsinh(a/self.scale) if self.warp=='asinh' else a
        bounds=transform(self.domains)
        normalize=lambda a:(transform(a)-bounds[:,0])/(bounds[:,1]-bounds[:,0])
        distances=cKDTree(normalize(self.training)).query(normalize(x),workers=1)[0]
        return dict(rows=len(x),median=float(np.median(distances)),q95=float(np.quantile(distances,.95,method='linear')),
                    maximum=float(np.max(distances)),units='normalized_warped_Euclidean',threshold=None)

    def to_dict(self):
        return dict(dependency=self.dependency,domains=self.domains.tolist(),training=self.training.tolist(),scale=self.scale,warp=self.warp,
                    constraints=self.constraints,actual_train_minimum=self.minimum.tolist(),actual_train_maximum=self.maximum.tolist(),support_policy=self.support_policy)

    @classmethod
    def from_dict(cls,value):
        obj=cls(**{n:value[n] for n in ('dependency','domains','training','scale','constraints')},warp=value.get('warp','asinh'),support_policy=value.get('support_policy','observed_box'))
        if not np.array_equal(obj.minimum,value['actual_train_minimum']) or not np.array_equal(obj.maximum,value['actual_train_maximum']):
            raise ValueError('Frozen support mismatch')
        return obj
