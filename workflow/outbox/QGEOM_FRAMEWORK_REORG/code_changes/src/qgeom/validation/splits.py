"""Explicit split membership; final targets never enter fitting APIs."""
import numpy as np


def validate_split(split_ids, size):
    if set(split_ids)!={'train','validation','final'}:
        raise ValueError('Declare train, validation and final IDs (final may be empty)')
    groups=[list(split_ids[k]) for k in ('train','validation','final')]
    flat=[i for group in groups for i in group]
    if not groups[0] or not groups[1] or len(flat)!=len(set(flat)):
        raise ValueError('Require disjoint nonempty training/validation sets')
    if any(not isinstance(i,(int,np.integer)) or not 0<=i<size for i in flat):
        raise ValueError('Invalid split index')
    return {k:np.asarray(v,dtype=int) for k,v in split_ids.items()}
