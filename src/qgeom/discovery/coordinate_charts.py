"""Serializable invertible affine/monotone charts on declared raw rectangles."""
from itertools import product
import numpy as np
from qgeom.validation.coverage import CoverageError


class AffineMonotoneChart:
    def __init__(self,raw_names,domains,matrix,offset,output_names,warp='asinh',fixed_parameters=None,provenance=None):
        self.raw_names=list(raw_names);self.domains=np.asarray(domains,dtype=float)
        self.matrix=np.asarray(matrix,dtype=float);self.offset=np.asarray(offset,dtype=float)
        self.output_names=list(output_names);self.warp=warp
        self.fixed_parameters=dict(fixed_parameters or {});self.provenance=dict(provenance or {})
        n=len(self.raw_names)
        if (n==0 or len(set(self.raw_names))!=n or len(self.output_names)!=n or len(set(self.output_names))!=n or
            self.domains.shape!=(n,2) or self.matrix.shape!=(n,n) or self.offset.shape!=(n,) or
            not all(np.isfinite(a).all() for a in (self.domains,self.matrix,self.offset)) or
            np.any(self.domains[:,0]>=self.domains[:,1]) or np.linalg.matrix_rank(self.matrix)!=n or warp not in ('asinh','identity')):
            raise ValueError('Invalid invertible coordinate chart')

    def raw_coordinates(self,values):
        if set(values)-set(self.raw_names)-set(self.fixed_parameters): raise CoverageError('Unknown raw chart coordinate')
        if set(self.raw_names)-set(values): raise CoverageError('Missing raw chart coordinate')
        for key,value in self.fixed_parameters.items():
            if key in values and not np.all(np.asarray(values[key])==value): raise CoverageError('Fixed parameter changed: '+key)
        arrays=np.broadcast_arrays(*[np.atleast_1d(np.asarray(values[n],dtype=float)) for n in self.raw_names])
        if any(a.ndim!=1 for a in arrays): raise CoverageError('Chart coordinates must be one-dimensional')
        x=np.column_stack(arrays)
        if not len(x) or not np.isfinite(x).all() or np.any(x<self.domains[:,0]) or np.any(x>self.domains[:,1]):
            raise CoverageError('Outside declared raw chart domain')
        return x

    def forward(self,values):
        x=self.raw_coordinates(values)@self.matrix.T+self.offset
        u=np.arcsinh(x) if self.warp=='asinh' else x
        return {n:u[:,i] for i,n in enumerate(self.output_names)}

    def inverse(self,values):
        if set(values)!=set(self.output_names): raise CoverageError('Chart output coordinate mismatch')
        u=np.column_stack([np.atleast_1d(values[n]) for n in self.output_names])
        if not np.isfinite(u).all(): raise CoverageError('Nonfinite chart coordinate')
        with np.errstate(over='ignore',invalid='ignore'):
            x=np.sinh(u) if self.warp=='asinh' else u
        raw=np.linalg.solve(self.matrix,(x-self.offset).T).T
        result={n:raw[:,i] for i,n in enumerate(self.raw_names)}
        self.raw_coordinates(result)
        return result

    def image_domains(self):
        corners=np.asarray(list(product(*self.domains)))@self.matrix.T+self.offset
        u=np.arcsinh(corners) if self.warp=='asinh' else corners
        return np.column_stack((u.min(axis=0),u.max(axis=0)))

    def to_dict(self):
        return dict(raw_names=self.raw_names,domains=self.domains.tolist(),matrix=self.matrix.tolist(),offset=self.offset.tolist(),
                    output_names=self.output_names,warp=self.warp,fixed_parameters=self.fixed_parameters,provenance=self.provenance)

    @classmethod
    def from_dict(cls,value): return cls(**value)
