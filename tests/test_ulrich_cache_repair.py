"""Tiny cache fixtures only; no physical evaluator or fitting is executed."""
import hashlib
from pathlib import Path
from unittest.mock import patch
import numpy as np
from qgeom.results.tensor_cache import (
    load_tensor_block, CacheSchemaError, freeze_if_valid, verify_hashes)


def run_controls(directory, record):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    tensor = np.arange(6*8, dtype=float).reshape(6,2,2,2)
    schema = {k:(3,2,2,2) for k in ('raw','hall','ohmic')}
    def write(name, ids, values):
        path = directory/name
        np.savez_compressed(path, local_indices=np.asarray(ids), **{key:values for key in schema})
        return path
    def load(path, ids):
        return load_tensor_block(path, point_id=0, allowed_ids=range(128),
            tensor_shapes=schema, expected_local_ids=ids)
    for name,ids in [('calibration',[0,1,2]),('validation',[3,4,5])]:
        path = write(name+'.npz', ids, tensor[ids])
        block = load(path,ids)
        assert np.array_equal(block['raw'], tensor[ids])
        assert np.array_equal(block['local_indices'],ids)
    record('valid_calibration_validation',True)
    permuted = [5,3,4]
    path = write('permuted.npz',permuted,tensor[permuted])
    block = load(path,[3,4,5])
    assert np.array_equal(block['raw'],tensor[block['local_indices']])
    assert block['row_permutation'].tolist()==[1,2,0]
    record('permuted_rows_align_by_local_indices',True)
    cases = [('duplicate.npz',[0,0,2],tensor[:3]),
             ('missing.npz',[0,1],tensor[:2]),
             ('wrong_shape.npz',[0,1,2],tensor[:3,:,:,:1])]
    for name,ids,values in cases:
        path=write(name,ids,values)
        try:load(path,[0,1,2])
        except CacheSchemaError:pass
        else:raise AssertionError('Invalid schema accepted: '+name)
    record('duplicate_missing_wrong_shape_rejected',True)
    with patch('pathlib.Path.read_bytes',side_effect=AssertionError('I/O before ID guard')) as read_bytes, \
         patch('numpy.load',side_effect=AssertionError('Array access before ID guard')) as read_array:
        try:
            load_tensor_block(directory/'absent.npz',point_id=128,allowed_ids=range(128),
                tensor_shapes=schema,expected_local_ids=[0,1,2],expected_sha256='unused')
        except PermissionError:pass
        else:raise AssertionError('Reserved ID accepted')
        read_bytes.assert_not_called();read_array.assert_not_called()
    record('reserved_id_rejected_before_io',True)
    with patch('qgeom.observables.nonlinear_dc.quadratic_dc_at_energy',
               side_effect=AssertionError('Physical evaluator invoked')) as physical:
        try:load(directory/'missing_file.npz',[0,1,2])
        except CacheSchemaError as exc:assert 'Missing declared tensor cache' in str(exc)
        else:raise AssertionError('Missing file accepted')
        physical.assert_not_called()
    record('missing_file_schema_error_no_physics_fallback',True)
    target=directory/'must_not_freeze.json'
    with patch('qgeom.results.tensor_cache.freeze_record',side_effect=AssertionError('Freeze called after failure')) as writer:
        try:freeze_if_valid(target,{},checks_passed=False,root=directory,input_hashes={})
        except ValueError:pass
        else:raise AssertionError('Failed validation accepted')
        writer.assert_not_called()
    assert not target.exists()
    record('mocked_failure_prevents_freeze',True)
    model=directory/'mock_model.json';model.write_text('{"coefficient":1}',encoding='utf-8')
    hashes={'mock_model.json':hashlib.sha256(model.read_bytes()).hexdigest()}
    assert verify_hashes(directory,hashes)==hashes
    model.write_text('{"coefficient":2}',encoding='utf-8')
    try:freeze_if_valid(target,{},checks_passed=True,root=directory,input_hashes=hashes)
    except PermissionError:pass
    else:raise AssertionError('Changed model accepted')
    assert not target.exists()
    record('changed_frozen_model_prevents_freeze',True)
