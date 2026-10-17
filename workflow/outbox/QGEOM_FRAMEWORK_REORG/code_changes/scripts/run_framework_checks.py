"""Bounded maintenance tests; append to the existing scientific budget ledger."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import uuid
from run_support import ROOT, STATE, THREAD_ENV, WindowsJob, peak_memory, append_event, save_json, utc_now

TASK = 'QGEOM_FRAMEWORK_REORG'


def run():
    parser = argparse.ArgumentParser()
    parser.add_argument('label')
    parser.add_argument('command', nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = [sys.executable, '-B'] + args.command
    state = json.loads(STATE.read_text())
    task = state['per_task_consumption'][TASK]
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as stream:
        rows=list(csv.DictReader(stream))
    started={r['command_id'] for r in rows if r['status']=='STARTED'}
    finished={r['command_id'] for r in rows if r['status']!='STARTED'}
    if started-finished: raise RuntimeError('Unmatched ledger STARTED event requires reconciliation')
    state['cumulative_numerical_subprocess_seconds']=max(state['cumulative_numerical_subprocess_seconds'],
        sum(float(r['elapsed_seconds']) for r in rows if r['status']!='STARTED'))
    if state.get('unreconciled_runs'):
        raise RuntimeError('Reconcile prior run before proceeding')
    timeout = min(15., 600 - state['cumulative_numerical_subprocess_seconds'])
    if timeout < 1:
        raise RuntimeError('Cumulative budget exhausted')
    output = ROOT / 'workflow/work' / TASK / args.label
    output.mkdir(parents=True, exist_ok=False)
    identifier = uuid.uuid4().hex
    env = dict(os.environ, **THREAD_ENV, PYTHONPATH=str(ROOT/'src'), CUDA_VISIBLE_DEVICES='')
    env['QGEOM_REORG_OUTPUT'] = str(output)
    start = utc_now()
    row = dict(task_id=TASK, attempt_id=args.label, command_id=identifier,
               command=subprocess.list2cmdline(command), start_utc=start, end_utc='',
               elapsed_seconds=0, status='STARTED', repair_cycle=0, threads=2, workers=1,
               peak_memory_bytes='', task_cumulative_seconds=task['numerical_subprocess_seconds'],
               project_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
               ai_usage_value='', ai_usage_unit='', notes=json.dumps({'timeout_seconds':timeout}))
    append_event(row)
    state['unreconciled_runs'] = [identifier]
    save_json(STATE, state)
    save_json(output/'command.json', dict(command=command,cwd=str(ROOT),timeout_seconds=timeout,
                                       environment={k:env[k] for k in (*THREAD_ENV,'PYTHONPATH','CUDA_VISIBLE_DEVICES')}))
    clock = time.perf_counter()
    error = None
    code = -1
    memory = None
    process = None
    job = None
    try:
        job = WindowsJob()
        with (output/'test_output.txt').open('w', encoding='utf-8') as log:
            process = subprocess.Popen(command,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT)
            job.assign(process)
            code = process.wait(timeout=timeout)
            memory = peak_memory(process)
    except Exception as exc:
        error = repr(exc)
        if process is not None:
            process.kill()
            process.wait()
    finally:
        if job is not None:
            job.close()
    elapsed = time.perf_counter()-clock
    task['numerical_subprocess_seconds'] += elapsed
    task['test_commands'] = task.get('test_commands',0)+1
    state['cumulative_numerical_subprocess_seconds'] += elapsed
    state['remaining_project_seconds'] = 600-state['cumulative_numerical_subprocess_seconds']
    # Preserve legacy field spelling used by the project runner.
    state['remaining_numerical_subprocess_seconds'] = state['remaining_project_seconds']
    state['unreconciled_runs'] = []
    row.update(end_utc=utc_now(),elapsed_seconds=elapsed,status='PASSED' if code==0 and error is None else 'FAILED',
               peak_memory_bytes=memory,task_cumulative_seconds=task['numerical_subprocess_seconds'],
               project_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
               notes=json.dumps(dict(error=error,returncode=code,timeout_seconds=timeout,memory_limit='advisory')))
    append_event(row)
    save_json(STATE,state)
    save_json(output/'result.json',row)
    print((output/'test_output.txt').read_text() if (output/'test_output.txt').exists() else error)
    print(json.dumps(row,indent=2))
    return 0 if row['status']=='PASSED' else 1


def main():
    lock=ROOT/'workflow/work/runner.lock'
    descriptor=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY)
    os.close(descriptor)
    try:
        if list((ROOT/'workflow/work').glob('*/runner.lock')):
            raise RuntimeError('Another historical task worker holds a lock')
        return run()
    finally:
        lock.unlink()


if __name__ == '__main__':
    raise SystemExit(main())
