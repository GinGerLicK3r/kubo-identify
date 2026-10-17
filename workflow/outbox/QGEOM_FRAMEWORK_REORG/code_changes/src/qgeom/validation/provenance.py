"""Canonical JSON and definition hashes for portable, inspectable results."""
from dataclasses import asdict, is_dataclass
import hashlib
import inspect
import json
import numpy as np


def jsonable(value):
    if isinstance(value,(complex,np.complexfloating)): return {'real':float(value.real),'imag':float(value.imag)}
    if isinstance(value,np.ndarray): return jsonable(value.tolist())
    if isinstance(value,np.generic): return value.item()
    if is_dataclass(value): return jsonable(asdict(value))
    if isinstance(value,dict): return {str(k):jsonable(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)): return [jsonable(v) for v in value]
    return value


def content_hash(value):
    return hashlib.sha256(json.dumps(jsonable(value),sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def definition_hash(obj):
    """Fail explicitly if source cannot be inspected; never hash an opaque repr."""
    source=inspect.getsource(obj if inspect.isfunction(obj) or inspect.isclass(obj) else type(obj))
    return hashlib.sha256(source.encode()).hexdigest()
