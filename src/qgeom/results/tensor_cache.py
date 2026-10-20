"""Declared tensor-cache schema with identity, exposure and row-alignment checks."""
import hashlib
from pathlib import Path
import numpy as np
from qgeom.validation.freeze import freeze_record


class CacheSchemaError(ValueError):
    """A saved array does not satisfy the declared cache schema."""


def require_allowed_id(point_id, allowed_ids):
    if type(point_id) is not int or point_id not in allowed_ids:
        raise PermissionError('Reserved or invalid point ID: rejected before file I/O')


def verify_hashes(root, hashes):
    """Check immutable inputs without changing any bytes."""
    for name, expected in hashes.items():
        path = Path(root)/name
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise PermissionError('Frozen input changed: '+name)
    return dict(hashes)


def load_tensor_block(path, *, point_id, allowed_ids, tensor_shapes,
                      expected_local_ids, index_key='local_indices',
                      expected_sha256=None):
    """Return tensors aligned to the explicitly requested local-index order.

    Path and schemas are supplied by the adapter. There is no physics fallback,
    inferred aggregate filename, or assumption about on-disk row order.
    """
    require_allowed_id(point_id, allowed_ids)
    path = Path(path)
    expected = tuple(expected_local_ids)
    if not expected or len(set(expected)) != len(expected):
        raise CacheSchemaError('Declared local IDs must be nonempty and unique')
    try:
        if expected_sha256 is not None:
            if hashlib.sha256(path.read_bytes()).hexdigest() != expected_sha256:
                raise PermissionError('Tensor cache identity mismatch: '+str(path))
        with np.load(path, allow_pickle=False) as archive:
            keys = set(tensor_shapes) | {index_key}
            if not keys.issubset(archive.files):
                raise CacheSchemaError('Missing tensor/index keys in '+str(path))
            arrays = {key:archive[key] for key in keys}
    except FileNotFoundError as exc:
        raise CacheSchemaError('Missing declared tensor cache: '+str(path)) from exc
    indices = arrays[index_key]
    if (indices.shape != (len(expected),) or indices.dtype.kind not in 'iu'
            or len(set(indices.tolist())) != len(expected)
            or set(indices.tolist()) != set(expected)):
        raise CacheSchemaError('Duplicate, missing or invalid local_indices in '+str(path))
    for key, shape in tensor_shapes.items():
        value = arrays[key]
        if value.shape != tuple(shape) or value.dtype != np.dtype('float64') or not np.isfinite(value).all():
            raise CacheSchemaError('Wrong tensor shape, dtype or finite-value schema for '+key+' in '+str(path))
        if value.shape[0] != len(expected):
            raise CacheSchemaError('Tensor row count and local IDs differ')
    positions = {int(value):i for i,value in enumerate(indices)}
    permutation = np.asarray([positions[i] for i in expected], dtype=int)
    return {key:arrays[key][permutation] for key in tensor_shapes} | {
        index_key:np.asarray(expected, dtype=int),
        'storage_local_indices':indices.copy(), 'row_permutation':permutation}


def freeze_if_valid(path, payload, *, checks_passed, root, input_hashes):
    """A failed replay or input mutation cannot produce a candidate freeze."""
    if checks_passed is not True:
        raise ValueError('Candidate freeze refused: validation did not pass')
    verify_hashes(root, input_hashes)
    return freeze_record(path, payload)
