"""Shared knot and roughness utilities extracted from the NN002 spline branch."""
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline


def clamped_knots(count, degree=3, lower=-1., upper=1.):
    if count <= degree or lower >= upper:
        raise ValueError('Invalid spline basis count or domain')
    return np.r_[np.full(degree+1, lower),
                 np.linspace(lower, upper, count-degree+1)[1:-1],
                 np.full(degree+1, upper)]


def single_surface_roughness(counts):
    """C-order second-difference roughness; same convention as historical NN002."""
    size=int(np.prod(counts));penalty=np.zeros((size,size))
    for axis,count in enumerate(counts):
        d=np.diff(np.eye(count),n=2,axis=0);operator=np.ones((1,1))
        for j,c in enumerate(counts):
            operator=np.kron(operator,d if j==axis else np.eye(c))
        penalty+=operator.T@operator
    return penalty


def tensor_basis(coordinates, knots, degrees):
    """Sparse rowwise tensor product, without extrapolation; last index fastest."""
    parts=[sparse.csr_matrix(BSpline.design_matrix(coordinates[:,j],k,d,extrapolate=False))
           for j,(k,d) in enumerate(zip(knots,degrees))]
    result=parts[0];rows=len(coordinates)
    for part in parts[1:]:
        widths=np.diff(result.indptr);other=np.diff(part.indptr)
        if not (np.all(widths==widths[0]) and np.all(other==other[0])):
            raise ValueError('Unexpected variable local spline support')
        width=int(widths[0]);right=int(other[0])
        data=(result.data.reshape(rows,width,1)*part.data.reshape(rows,1,right)).reshape(-1)
        indices=(result.indices.reshape(rows,width,1)*part.shape[1]+part.indices.reshape(rows,1,right)).reshape(-1)
        result=sparse.csr_matrix((data,indices,np.arange(rows+1)*width*right),shape=(rows,result.shape[1]*part.shape[1]))
    result.eliminate_zeros()
    return result
