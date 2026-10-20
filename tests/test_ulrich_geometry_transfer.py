"""Focused T009 controls, executed only by its accounted runner."""
import ast
from pathlib import Path
import sys
from unittest.mock import Mock
import numpy as np
from qgeom.validation.freeze import freeze_record
from qgeom.benchmarks.ulrich_nlhe.geometry_transfer_models import PeriodicTextureModel


def guard_tests(directory,authorize,save,sha,profile,sources,root,task_id):
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=False)
    model=directory/'model.json';model.write_text('{"unrelated":1}',encoding='utf-8')
    candidate=directory/'candidate.json';record=freeze_record(candidate,dict(status='construction_informed_candidate_on_exposed_data'))
    plan=dict(task_id=task_id,config={'batch_order':['first','second']},input_hashes={'model.json':sha(model),'candidate.json':sha(candidate)},
        source_hashes={},candidate={'path':'candidate.json','payload_sha256':record['sha256']})
    plan_path=directory/'T009_GEOMETRY_PLAN_FREEZE.json';frozen=freeze_record(plan_path,plan)
    save(directory/'controls.json',dict(passed=True,plan_payload_sha256=frozen['sha256']))
    save(directory/'metrics.json',dict(status='IMPLEMENTING'))
    originals={p:p.read_bytes() for p in (model,candidate,plan_path)}
    assert authorize(directory,directory,'first',task_id)==plan
    checks=[]
    for case in ('missing_model','mutated_model','missing_candidate','mutated_candidate','missing_plan','mutated_plan','wrong_task','scientific_failure'):
        for p,data in originals.items():p.write_bytes(data)
        save(directory/'metrics.json',dict(status='IMPLEMENTING'))
        target={'model':model,'candidate':candidate,'plan':plan_path}
        if case.startswith('missing_'):target[case[8:]].rename(directory/('removed_'+case[8:]+'.json'))
        if case.startswith('mutated_'):target[case[8:]].write_text('{}',encoding='utf-8')
        if case=='scientific_failure':save(directory/'batches/first/COMPLETE.json',dict(passed=False,hashes={}))
        callback=Mock(side_effect=AssertionError('Forbidden batch callback reached'))
        try:
            authorize(directory,directory,'second' if case=='scientific_failure' else 'first',
                'wrong' if case=='wrong_task' else task_id)
            callback()
        except (PermissionError,FileNotFoundError,ValueError,KeyError):pass
        else:raise AssertionError(case)
        callback.assert_not_called();checks.append(dict(case=case,passed=True,callback_calls=0))
    for source in sources:
        if '/geometry_transfer_' not in source:continue
        tree=ast.parse((Path(root)/source).read_text(encoding='utf-8'))
        for node in ast.walk(tree):
            if isinstance(node,ast.ImportFrom):
                assert all(not any(word in alias.name.lower() for word in ('fit','search','tomography')) for alias in node.names)
    checks.append(dict(case='no_learner_entrypoint_imports',passed=True,callback_calls=0))
    original=sys.getprofile()
    for name in ('fit_forbidden','search_forbidden','tomography_forbidden'):
        namespace={'__name__':'qgeom.mock_forbidden','body':Mock()}
        exec('def '+name+'():\n    body()\n',namespace)
        sys.setprofile(profile)
        try:namespace[name]()
        except PermissionError:pass
        else:raise AssertionError('Runtime learner fence failed')
        finally:sys.setprofile(original)
        namespace['body'].assert_not_called()
        checks.append(dict(case=name,passed=True,callback_calls=0))
    return checks


def derivative_tests(cfg,directory):
    spec=cfg['derivative_wiring_control'];k=np.asarray(spec['points']);rows=[]
    for definition in cfg['periodic_models']:
        model=PeriodicTextureModel(definition,cfg['common_periodic_spectrum'])
        center=model.jets(k);saved={name:center[name] for name in ('H','J','K','n','ni','nij','norm')}
        for step_index,step in enumerate(spec['first_difference_steps']):
            for axis in range(2):
                shift=np.eye(2)[axis]*step
                numerical=(model.hamiltonian(k+shift,{})-model.hamiltonian(k-shift,{}))/(2*step)
                refs=[('first',axis,center['J'][:,axis],numerical)]
                for first_axis in range(2):
                    numerical_second=(model.derivative(k+shift,first_axis,{})-model.derivative(k-shift,first_axis,{}))/(2*step)
                    refs.append(('second',first_axis,center['K'][:,first_axis,axis],numerical_second))
                for kind,first_axis,reference,numerical in refs:
                    errors=np.linalg.norm(numerical-reference,axis=(-2,-1))/np.maximum(1.,np.linalg.norm(reference,axis=(-2,-1)))
                    saved[f'{kind}_{first_axis}_{axis}_step{step_index}']=numerical
                    for point,value in enumerate(errors):
                        rows.append(dict(model=definition['id'],check=kind,point=point,axis=first_axis,derivative_axis=axis,
                            step=step,normalized_error=float(value),threshold=spec['tolerance'],
                            required=step_index==1,passed=bool(np.isfinite(value) and (step_index==0 or value<=spec['tolerance']))))
        identities={
            'unit_norm':np.sum(center['n']**2,axis=-1)-1,
            'unit_first':np.einsum('...v,...iv->...i',center['n'],center['ni']),
            'unit_second':np.einsum('...v,...ijv->...ij',center['n'],center['nij'])+np.einsum('...iv,...jv->...ij',center['ni'],center['ni']),
            'mixed_Hessian':center['K']-center['K'].swapaxes(-4,-3)}
        for name,value in identities.items():
            error=float(np.max(np.abs(value)));tol=cfg['gates']['geometry_algebra_normalized_max']
            rows.append(dict(model=definition['id'],check=name,point='all',axis='all',derivative_axis='all',
                step=0.,normalized_error=error,threshold=tol,required=True,passed=error<=tol))
        assert np.min(center['norm'])>=definition['norm_lower_bound']-cfg['gates']['geometry_algebra_normalized_max']
        np.savez_compressed(Path(directory)/(definition['id']+'_derivative_control.npz'),k=k,**saved)
    return rows
