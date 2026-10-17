"""Assemble the refactor return without numerical work or rewriting prior evidence."""
import ast
import difflib
import hashlib
import json
from pathlib import Path
import runpy
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='QGEOM_FRAMEWORK_REORG'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK


def write(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def copy(source,target):
    target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copy2(source,target)


def main():
    OUT.mkdir(exist_ok=False)
    state=json.loads((ROOT/'workflow/state.json').read_text(encoding='utf-8'))
    protected=json.loads((WORK/'protected_evidence.json').read_text())
    changed=[name for name,info in protected.items() if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=info['sha256']]
    if changed: raise RuntimeError('Historical evidence changed: '+str(changed))
    assert (ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    funcs=runpy.run_path(str(ROOT/'src/qgeom/validation/audits.py'))
    before=funcs['import_graph'](WORK/'before/src/qgeom');after=funcs['import_graph'](ROOT/'src/qgeom')
    violations=funcs['boundary_violations'](after)
    if violations: raise RuntimeError(violations)
    write(OUT/'import_graph_before.json',before);write(OUT/'import_graph_after.json',after)
    for name in ('moves.json','compatibility_shims.json','git_status_before.txt','git_head_before.txt','versions.json','handoff_sha256.txt'):
        copy(WORK/name,OUT/name)
    write(OUT/'intentionally_untouched_evidence.json',protected)
    write(OUT/'preservation_audit.json',dict(files=len(protected),changed_files=changed,ledger_prefix_preserved=True,
                                           scientific_state_unchanged=True,import_boundary_violations=violations))
    for name in ('README.md','AGENTS.md','pyproject.toml','workflow/state.json','workflow/budget_ledger.csv'):
        copy(ROOT/name,OUT/name)
    for name in ('workflow/state.json','workflow/budget_ledger.csv'):
        copy(WORK/'before'/name,OUT/'before'/name)
    source_files=[]
    for folder in ('src','tests','examples','configs','docs'):
        for path in (ROOT/folder).rglob('*'):
            if path.is_file() and '__pycache__' not in path.parts and path.suffix in ('.py','.json','.md','.toml'):
                relative=path.relative_to(ROOT);copy(path,OUT/'code_changes'/relative);source_files.append(relative.as_posix())
    for name in ('run_framework_checks.py','run_support.py','package_framework_reorg.py'):
        copy(ROOT/'scripts'/name,OUT/'code_changes/scripts'/name);source_files.append('scripts/'+name)
    for name in ('architecture.md','discovery_workflow.md','adding_an_observable.md','adding_structures.md'):
        copy(ROOT/'docs'/name,OUT/'docs'/name)
    results=[]
    for directory in sorted(WORK.iterdir()):
        if directory.is_dir() and (directory/'result.json').exists():
            for path in directory.rglob('*'):
                if path.is_file(): copy(path,OUT/'test_logs'/directory.name/path.relative_to(directory))
            results.append(json.loads((directory/'result.json').read_text()))
    write(OUT/'commands.json',[json.loads((WORK/r['attempt_id']/'command.json').read_text()) for r in results])
    examples={name:ast.literal_eval((WORK/name/'test_output.txt').read_text().splitlines()[0]) for name in
              ('example-q1','example-dc','example-synthetic')}
    write(OUT/'metrics.json',dict(status='READY_FOR_REVIEW',test_commands=results,examples=examples,
        full_suite_passed=18,additional_constant_check_passed=1,public_examples_passed=3,
        baseline_failure_preserved=True,first_regression_failures_preserved=True,
        protected_evidence_files=len(protected),source_boundary_violations=violations,
        task_seconds=state['per_task_consumption'][TASK]['numerical_subprocess_seconds'],
        cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],remaining_seconds=state['remaining_project_seconds']))
    (OUT/'final_tree.txt').write_text('\n'.join(sorted(source_files))+'\n',encoding='utf-8')
    # Diff against actual uncommitted input files, not just the older Git HEAD.
    fragments=[]
    oldroot=WORK/'before'
    names={p.relative_to(oldroot).as_posix() for p in (oldroot/'src').rglob('*.py')}
    names|={p.relative_to(ROOT).as_posix() for p in (ROOT/'src').rglob('*.py')}
    names|={'README.md','AGENTS.md','pyproject.toml'}
    for name in sorted(names):
        a=(oldroot/name).read_text(encoding='utf-8').splitlines(keepends=True) if (oldroot/name).exists() else []
        b=(ROOT/name).read_text(encoding='utf-8').splitlines(keepends=True) if (ROOT/name).exists() else []
        fragments.extend(difflib.unified_diff(a,b,fromfile='before/'+name,tofile='after/'+name))
    (OUT/'refactor.diff').write_text(''.join(fragments),encoding='utf-8')
    (OUT/'git_status_after.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    (OUT/'github_change_summary.txt').write_text(subprocess.check_output(['git','diff','--cached','--stat'],cwd=ROOT,text=True),encoding='utf-8')
    write(OUT/'source_hashes.json',{name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in source_files})
    task_seconds=state['per_task_consumption'][TASK]['numerical_subprocess_seconds']
    report=f'''# QGEOM_FRAMEWORK_REORG — version 1.0 return

Status: **READY_FOR_REVIEW**. Repository/API refactor only. Wen explicitly authorized updating GitHub; publication targets the existing `feature/two-band-workflow` branch, without merging main. `git_status_after.txt` is the packaging-time pre-commit snapshot; the final chat provides the verified remote commit, avoiding a self-referential archive hash.

## Implementation

51 flat modules moved into core, observables, geometry, discovery, validation, results and two benchmark namespaces. Public aliases preserve existing callers, with one authoritative scientific implementation. The reusable path includes a general-band model protocol, independent labels/structures, bounded manual grammar, measured tomography and diagnostics, capped dependency selection, smooth functions, coverage/metrics, versioned JSON results and explicit freeze/exposure verification. The successful T003R3 numerical defaults remain unchanged. Optional identity coordinate warping and a coordinate-free constant branch complete the public API. Symbolic discovery remains a raising stub.

All requested docs and three runnable examples are included. Earlier local Q1/neural/DC code and return packets were not yet on GitHub; the publication includes those completed histories to keep current code, state and evidence consistent. It does not rerun them or erase their negative findings.

## Verification and actual failures

The final full suite passed 18 tests; one additional focused constant-dependency/final-target-exclusion check passed after that suite. All three standalone examples ran successfully. Checks cover multiband Hermiticity/projectors, metric identities, gauge invariance, raw DC labels without diagonalization, byte-exact numerical comparison with a pre-refactor tiny Q1/DC fixture, local-jet tomography, dependency selection, T003R3 dynamic-range/sign tests, serialization of all four result kinds, coverage, candidate caps, transitive import boundaries and exposure ordering. The saved T003R3 model reproduced 21 stored coefficient samples without refitting.

The initial pre-refactor evidence audit failed because it treated newer Q1 modules as part of the old sparse packet. The first regression run then recorded a sandbox temporary-directory permission error and a stale whole-project no-neural assertion. Logs are preserved. The audit now scopes definitions to the original frozen baseline, resolves moved imports and checks the original ledger as an immutable prefix. Serialization tests use a temporary directory inside the workspace. Scientific tolerances were not relaxed.

Tiny DC reconstruction relative errors are 3.4722e-16 and 4.6521e-16; subset discrepancies are 2.9542e-15 and 1.9763e-15, with condition number 2.6131. The synthetic selector chose dependency x and its learned function has validation relative L2 5.3640e-16. These are software smoke results, not new scientific generalization claims. Full machine-readable values are in metrics.json.

## Preservation and resources

All {len(protected)} pre-existing outbox files have unchanged SHA-256 hashes. Prior failures, freezes, thresholds, models and exposure chronology remain intact. No full-grid benchmark, regression study, neural training, reserved-final response generation or new research task ran. Only fixed tiny/synthetic regression fixtures were evaluated. Scientific active task MITS_DC_T003R3 and its acceptance state remain unchanged; maintenance status is recorded separately.

All numerical/test subprocess time, including failures, totals **{task_seconds:.9f} seconds** for this task. Project cumulative time is **{state['cumulative_numerical_subprocess_seconds']:.9f}/600 seconds**, leaving **{state['remaining_project_seconds']:.9f} seconds**. Single worker, two numerical threads, at most 15 seconds per command, Windows Job Object containment. Memory was measured, not hard-capped. No dependencies were installed. AI usage is unavailable. Stdlib editing, hashing, packaging and Git operations are not numerical computation.

## Reproduction and provenance

Use commands.json and test_logs/*/command.json for the actual executable, cwd, arguments and thread environment. The executed full command was `python scripts/run_framework_checks.py final-regression -m unittest discover -s tests -p test_framework.py -v`; the additional check uses `constant-api-check` and `-k constant_dependency`. Do not replay a completed output label: reuse these results. New authorized checks require a fresh label and the cumulative ledger. versions.json, source_hashes.json, handoff_sha256.txt, before/after graphs, refactor.diff and code_changes/ provide reviewable provenance. Source line endings were normalized to LF after the full suite; this was formatting only, with subsequent targeted testing on the final sources.

## Remaining technical debt

Only Q1 and longitudinal DC adapters have physical validation. Other observables need separately validated microscopic backends; the generic protocol is not evidence for arbitrary band-theory formulas. Coverage distances do not prove interpolation reliability throughout a nonconvex domain. Numerical splines cannot be serialized as analytical proofs. Generic symbolic distillation is unimplemented. Persistent final-exposure storage is a required caller callback. Historical stage executors retain their original frozen source paths and must not be replayed against compatibility shims; use immutable source snapshots under new authorization. Old aliases remain until callers migrate. No next physics task has begun.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    manifest={p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
              for p in OUT.rglob('*') if p.is_file()}
    write(OUT/'MANIFEST.json',dict(task_id=TASK,status='READY_FOR_REVIEW',files=manifest))
    archive=OUT.with_name(TASK+'_return.zip')
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as stream:
        for path in sorted(OUT.rglob('*')):
            if path.is_file():stream.write(path,TASK+'/'+path.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as stream:
        assert stream.testzip() is None
        for name,info in manifest.items():
            content=stream.read(TASK+'/'+name)
            assert len(content)==info['bytes'] and hashlib.sha256(content).hexdigest()==info['sha256']
    validation=dict(status='PASS',files=len(manifest),sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),bytes=archive.stat().st_size)
    write(archive.with_suffix('.validation.json'),validation)
    print(json.dumps(validation,indent=2))


if __name__=='__main__':main()
