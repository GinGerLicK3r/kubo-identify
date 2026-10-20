"""Mock access tests; no physical targets, model evaluation or Kubo calls."""
from pathlib import Path
from unittest.mock import Mock
from qgeom.validation.freeze import freeze_record


def guard_controls(directory, authorize, save, sha, task_id):
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=False)
    model=directory/'unrelated_model.json';model.write_text('{"unrelated": 1}',encoding='utf-8')
    candidate=directory/'candidate.json'
    frozen=freeze_record(candidate,dict(status='construction_informed_candidate_on_exposed_data'))
    plan=dict(task_id=task_id,batches=[list(range(128,136))],
        input_hashes={'unrelated_model.json':sha(model),'candidate.json':sha(candidate)},
        source_hashes={},candidate_path='candidate.json',candidate_payload_sha256=frozen['sha256'])
    plan_path=directory/'T008_VERIFICATION_PLAN_FREEZE.json'
    record=freeze_record(plan_path,plan)
    save(directory/'controls.json',dict(passed=True,plan_payload_sha256=record['sha256']))
    assert authorize(directory,directory,list(range(128,136)),task_id)==plan
    original_model=model.read_bytes();original_plan=plan_path.read_bytes();original_candidate=candidate.read_bytes()
    checks=[]
    # Missing and mutated models, candidates, plans, plus absent task authority,
    # must block the callback representing reserved numerical evaluation.
    cases=['missing_model','mutated_model','missing_candidate','mutated_candidate',
           'missing_plan','mutated_plan','wrong_task']
    for case in cases:
        model.write_bytes(original_model);plan_path.write_bytes(original_plan);candidate.write_bytes(original_candidate)
        if case=='missing_model':model.rename(directory/'removed_model.json')
        if case=='mutated_model':model.write_text('{"unrelated": 2}',encoding='utf-8')
        if case=='missing_candidate':candidate.rename(directory/'removed_candidate.json')
        if case=='mutated_candidate':candidate.write_text('{}',encoding='utf-8')
        if case=='missing_plan':plan_path.rename(directory/'removed_plan.json')
        if case=='mutated_plan':plan_path.write_text('{}',encoding='utf-8')
        backend=Mock(side_effect=AssertionError('Reserved callback should remain closed'))
        try:
            authorize(directory,directory,list(range(128,136)),'WRONG_TASK' if case=='wrong_task' else task_id)
            backend()
        except (PermissionError,FileNotFoundError,ValueError,KeyError):pass
        else:raise AssertionError('Guard did not reject '+case)
        backend.assert_not_called();checks.append(dict(case=case,passed=True,callback_calls=0))
    return checks
