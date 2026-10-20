"""Paper-independent algebra for input-symmetric quadratic response tensors."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class QuadraticTensorProjection:
    ohmic: np.ndarray
    hall: np.ndarray


def _real_tensor(tensor):
    value = np.asarray(tensor)
    if value.dtype.kind not in 'biuf' or value.ndim < 3 or value.size == 0:
        raise ValueError('Expected a nonempty real tensor with trailing (a,b,c) axes')
    d = value.shape[-1]
    if d < 1 or value.shape[-3:] != (d,d,d):
        raise ValueError('The three trailing tensor axes must have equal positive dimension')
    value = value.astype(np.float64, copy=False)
    if not np.isfinite(value).all():
        raise ValueError('Tensor entries must be finite')
    return value


def project_quadratic_tensor(sigma, *, input_symmetric=True, rtol=1e-12, atol=1e-12):
    """Project (...,d,d,d) onto fully symmetric Ohmic and complementary Hall parts.

    The source must already be symmetric in its last two field indices. Invalid
    input is rejected; it is never repaired by silently averaging those indices.
    """
    value = _real_tensor(sigma)
    if input_symmetric is not True:
        raise ValueError('Projection requires an input-symmetric tensor')
    if not np.isfinite([rtol,atol]).all() or rtol < 0 or atol < 0:
        raise ValueError('Symmetry tolerances must be finite and nonnegative')
    if not np.allclose(value, value.swapaxes(-1,-2), rtol=rtol, atol=atol):
        raise ValueError('The two input-field indices are not exchange symmetric')
    prefix = tuple(range(value.ndim-3))
    a,b,c = range(value.ndim-3,value.ndim)
    ohmic = (value + value.transpose(prefix+(b,c,a)) + value.transpose(prefix+(c,a,b)))/3
    return QuadraticTensorProjection(ohmic=ohmic, hall=value-ohmic)


def quadratic_current(tensor, field):
    """Contract the last two tensor axes with one finite real field vector."""
    value = _real_tensor(tensor)
    field = np.asarray(field)
    if field.dtype.kind not in 'biuf' or field.shape != (value.shape[-1],) or not np.isfinite(field).all():
        raise ValueError('Field must be one finite real vector matching tensor dimension')
    return np.einsum('...abc,b,c->...a', value, field, field)


def cubic_power(tensor, field):
    """Return E dot j^(2) without imposing any interpretation on the tensor."""
    current = quadratic_current(tensor, field)
    return np.einsum('...a,a->...', current, np.asarray(field))
