"""Accounted, fail-fast construction controls; called by the bounded adapter."""
import copy
import inspect
from unittest.mock import patch
import numpy as np
from qgeom.discovery.spectral_ir import SpectralGraph, UnsupportedTargetFamily
from qgeom.discovery.spectral_factors import compile_spectral_factors
from qgeom.discovery.factored_reconstruction import fail_fast
from qgeom.observables.nonlinear_dc import quadratic_dc_at_energy
from qgeom.observables.tensor_projection import project_quadratic_tensor


def toy_graph(order=0, shift=.3):
    return dict(variables=['u','v'],band_labels=['first','second'],
        settings=dict(temperature=0.,gamma=.7,chemical_potential=0.),definitions={},
        kernel=dict(node='RealPart',arg=dict(node='Trace',arg=dict(node='EnergyDerivative',order=order,
            arg=dict(node='Resolvent',branch='retarded',energy_shift=shift)))))


def toy_certificate(degrees=None):
    return dict(positive_affine_scale=True,fixed_full_rank_base=True,
        unregularized_column_scaled_lstsq=True,degrees=degrees or [0],
        scale_factor=dict(kind='linear',coefficients=dict(u=-1.,v=1.),constant=0.,
                          nonvanishing='v-u>=0.7 on the declared rectangle'))


def raw_correspondence(ctx):
    fixture=np.load(ctx['work']/'synthetic_matrices.npz',allow_pickle=False)
    discrepancies=[]
    for h,j,k in zip(fixture['H'],fixture['J'],fixture['K']):
        actual=np.empty((2,2,2)); reference=np.empty_like(actual)
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    actual[a,b,c]=SpectralGraph(ctx['graph']).evaluate({'H':h,('a',):j[a],('b',):j[b],('c',):j[c],('b','c'):k[b,c]})
                    reference[a,b,c]=quadratic_dc_at_energy(h,j[a],j[b],j[c],k[b,c],energy=0.,chemical_potential=0.,gamma=.18)
        error=np.linalg.norm(actual-reference); norm=np.linalg.norm(reference)
        relative=float(error/max(norm,1e-12))
        projected=actual-(actual+actual.transpose(1,2,0)+actual.transpose(2,0,1))/3
        projected_reference=project_quadratic_tensor(reference).hall
        projection_error=float(np.linalg.norm(projected-projected_reference)/max(np.linalg.norm(projected_reference),1e-12))
        discrepancies.append(dict(relative=relative,absolute=float(error),projection_relative=projection_error))
        ctx['save']('raw_correspondence_progress.json',discrepancies)
        assert (error<=1e-12 if norm<=1e-12 else relative<=1e-12) and projection_error<=1e-12
    return dict(fixtures=len(discrepancies),errors=discrepancies)


def pole_ledger(ctx):
    cert=toy_certificate(); base=toy_graph(); r=base['kernel']['arg']['arg']['arg']
    records=[]
    for kind,expected in [('Sum',1),('OrderedProduct',2)]:
        graph=copy.deepcopy(base);graph['kernel']['arg']['arg']=dict(node=kind,args=[r,r])
        m=compile_spectral_factors(graph,cert)
        assert m['raw_envelope']==[expected,expected]
        records.append(dict(operation=kind,envelope=m['raw_envelope']))
    derivative=compile_spectral_factors(toy_graph(3,1.25),cert)
    assert derivative['raw_envelope']==[4,4]
    assert all(f['shift']==1.25 and f['pre_pair_counts']==dict(retarded=4,advanced=4) for f in derivative['factors'])
    # Compiler input boundary: both synthetic target columns are rejected.
    before=compile_spectral_factors(ctx['graph'],ctx['certificate'])
    for targets in ([1.,2.],[-8.,9.]):
        try:compile_spectral_factors(ctx['graph'],ctx['certificate'],targets=targets)
        except TypeError:pass
        else:raise AssertionError('Compiler accepted coefficient targets')
    assert before==compile_spectral_factors(ctx['graph'],ctx['certificate'])
    assert list(inspect.signature(compile_spectral_factors).parameters)==['raw_graph','basis_map']
    return dict(operations=records,shifted_derivative=derivative,compiler_target_boundary_passed=True)


def affine_certificate(ctx):
    rng=np.random.default_rng(91);phi=rng.normal(size=(32,5));y=rng.normal(size=32)
    degrees=np.array([0,1,2,0,1]);d0=np.sqrt(np.mean(phi**2,axis=0))
    lhs=np.linalg.lstsq(phi,y,rcond=None)[0]
    errors=[]
    for scale in (.5,1.3,2.):
        changed=phi*scale**degrees;d=d0*scale**degrees;b=np.sqrt(np.mean(y*y))
        beta=b*np.linalg.lstsq(changed/d,y/b,rcond=None)[0]/d
        expected=lhs/scale**degrees
        errors.append(float(np.linalg.norm(beta-expected)/np.linalg.norm(expected)))
        assert errors[-1]<=1e-12
    assert ctx['metadata']['inheritance']['status']=='PROVEN_FOR_DECLARED_AFFINE_DESIGN'
    return dict(relative_errors=errors,physical_certificate=ctx['metadata']['inheritance'])


def exposure_and_failure(ctx):
    from qgeom.benchmarks.ulrich_nlhe.structured_spectral_run import allowed_ids, load_exposed
    for ids in ([128],[159],[0,128],[-1],[True]):
        with patch('numpy.load',side_effect=AssertionError('File I/O before ID validation')) as io:
            try:load_exposed(ctx['work'],ids)
            except PermissionError:pass
            else:raise AssertionError('Reserved ID accepted')
            io.assert_not_called()
    assert allowed_ids(range(128))==list(range(128))
    calls=[]
    try:fail_fast([lambda:(calls.append('first') or False),lambda:(calls.append('later') or True)],lambda:calls.append('physical'))
    except RuntimeError:pass
    else:raise AssertionError('Mock required failure did not stop')
    assert calls==['first']
    return dict(rejected_before_io=True,mocked_calls=calls,
        historical_T007R_patch='Untested in its original task; this runtime test covers the new common guard, not the old failed recurrence.')


def unsupported_family(ctx):
    graph=toy_graph();graph['kernel']=dict(node='ThermalIntegral',arg=graph['kernel'])
    try:compile_spectral_factors(graph,toy_certificate())
    except UnsupportedTargetFamily as exc:assert exc.status=='UNSUPPORTED_TARGET_FAMILY'
    else:raise AssertionError('Thermal integral silently reduced')
    return dict(status='UNSUPPORTED_TARGET_FAMILY',passed=True)
