"""I/O-only preflight. No target parsing, numerical imports or calculations."""
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parents[1]
TASK = 'ULRICH_NLHE_T007S_STRUCTURED_SPECTRAL'
WORK = ROOT/'workflow/work'/TASK
INBOX = ROOT/'workflow/inbox'/TASK


def sha(data):
    return hashlib.sha256(data).hexdigest()


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2)+'\n', encoding='utf-8')


def main():
    if WORK.exists() or INBOX.exists():
        raise RuntimeError('Existing task: inspect and reuse; do not repeat preflight')
    state = json.loads((ROOT/'workflow/state.json').read_text(encoding='utf-8'))
    assert TASK not in state['per_task_consumption'] and not state['unreconciled_runs']
    archive = Path('D:/downloads D/ULRICH_NLHE_T007S_STRUCTURED_SPECTRAL_HANDOFF.zip')
    with zipfile.ZipFile(archive) as z:
        prefix = TASK+'_HANDOFF/'
        manifest = json.loads(z.read(prefix+'MANIFEST_SHA256.json'))
        for name, record in manifest.items():
            data = z.read(prefix+name)
            assert sha(data) == record['sha256'] and len(data) == record['bytes'], name
        for name in z.namelist():
            if name.endswith('/'):
                continue
            assert name.startswith(prefix) and '/' not in name[len(prefix):]
            target = INBOX/name[len(prefix):]
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(z.read(name))
    expected = json.loads((INBOX/'INPUT_PROVENANCE.json').read_text(encoding='utf-8'))
    verified = {}
    for name, record in expected['archives'].items():
        data = (ROOT/'workflow/outbox'/name).read_bytes()
        assert sha(data) == record['sha256'] and len(data) == record['bytes'], name
        verified[name] = record
    drift = {}
    for key, record in expected['members'].items():
        name, member = key.split('::')
        with zipfile.ZipFile(ROOT/'workflow/outbox'/name) as z:
            data = z.read(member)
        assert sha(data) == record['sha256'] and len(data) == record['bytes'], key
        verified[key] = record
        if '/src/' in member:
            live = 'src/'+member.split('/src/', 1)[1]
            drift[live] = dict(expected=record['sha256'], live=sha((ROOT/live).read_bytes()))
            assert drift[live]['live'] == drift[live]['expected'], live
    protected = {str(p.relative_to(ROOT)).replace('\\','/'): sha(p.read_bytes())
                 for p in (ROOT/'workflow/outbox').rglob('*') if p.is_file()}
    protected.update({str(p.relative_to(ROOT)).replace('\\','/'): sha(p.read_bytes())
                      for p in (ROOT/'src').rglob('*.py')})
    WORK.mkdir(parents=True)
    (WORK/'protected_evidence.json.gz').write_bytes(gzip.compress(json.dumps(protected).encode()))
    for name in ['AGENTS.md','workflow/state.json','workflow/budget_ledger.csv','scripts/run_framework_checks.py']:
        p = WORK/'before'/name
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT/name, p)
    git = lambda *args: subprocess.check_output(['git', *args], cwd=ROOT).decode('utf-8')
    save(WORK/'git_before.json', dict(head=git('rev-parse','HEAD').strip(), branch=git('branch','--show-current').strip(), status=git('status','--short'), remote=git('remote','-v')))
    handoff_r = Path('D:/downloads D/ULRICH_NLHE_T007R_SOLVER_AUDIT_HANDOFF.zip')
    old = json.loads((ROOT/'workflow/outbox/ULRICH_NLHE_T007R_SOLVER_AUDIT/preflight.json').read_text(encoding='utf-8'))
    assert sha(handoff_r.read_bytes()) == old['input_zip_sha256']
    save(WORK/'PRIOR_HASH_RECONCILIATION.json', dict(
        historical_field=old, actual_referenced_file=str(handoff_r), handoff_hash=sha(handoff_r.read_bytes()),
        t007_return_hash=verified['ULRICH_NLHE_T007_return.zip']['sha256'],
        conclusion='Different artifacts, not repackaging: ambiguous input_zip_sha256 names the T007R handoff. T007 return and its member hashes separately match the supplied provenance. Historical metadata retained unchanged.'))
    save(WORK/'preflight.json', dict(task_id=TASK, existing_attempts=False, inputs_verified=verified,
        source_comparison=drift, handoff_sha256=sha(archive.read_bytes()),
        starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
        effective_remaining_seconds=state['remaining_project_seconds'], coefficient_targets_opened=False))
    save(WORK/'INFORMATION_REGIME.json', dict(mode='construction_informed_no_final_answer',
        raw_construction_permitted=True, final_answer_supplied=False,
        history='Prior chat and source exposure retained; no claim of historical or psychological blinding.',
        train_ids=[0,95], exposed_development_ids=[96,127], reserved_closed_ids=[128,159]))
    shutil.copyfile(INBOX/'CONFIG_ULRICH_NLHE_T007S.json', ROOT/'configs'/f'{TASK}.json')
    shutil.copyfile(INBOX/'RAW_CONSTRUCTION_DECLARATION.json', WORK/'RAW_CONSTRUCTION_DECLARATION.json')
    save(WORK/'SYNTHETIC_CONTROL_SPEC.json', dict(seed=7319, matrix_fixtures=3,
        coordinates='TRAIN 96 uniform PRNG points u in [-0.8,0.8], v in [1.5,2.5]; distinct evaluation 51 points, same PRNG stream',
        functions=[dict(name='repeated_positive', expression='(u - 0.2*v)/((u-0.3)^2+0.7^2)^5', degree=1),
                   dict(name='excluded_gap', expression='(1+u*v)/(v-u)^2', degree=2)],
        renamed_variables=['u','v'], thermal_expected='UNSUPPORTED_TARGET_FAMILY',
        limits=dict(synthetic_relative=1e-10, serialization=1e-12, raw_conversion=1e-10)))
    state['previous_active_task_before_structured_spectral'] = state['active_task_id']
    state['active_task_id'] = TASK
    state['state_version'] += 1
    state['current_ulrich_structured_task'] = dict(task_id=TASK, version='1.0', status='IMPLEMENTING',
        task_limit_seconds=30, per_command_seconds=10, threads=2, workers=1, repairs_allowed=1,
        no_new_physics=True, reserved_access_allowed=False, next_task_authorized=False, push_authorized=False)
    state['per_task_consumption'][TASK] = dict(status='IMPLEMENTING', task_limit_seconds=30,
        numerical_subprocess_seconds=0, repair_cycles_consumed=0, test_commands=0)
    save(ROOT/'workflow/state.json', state)
    print(json.dumps(dict(verified_inputs=len(verified), protected_files=len(protected), remaining=state['remaining_project_seconds'])))


if __name__ == '__main__':
    main()
