"""Explicit task authorization/accounting, reusing the verified Windows controls.

This entry point preserves the project-wide lock, historical ledger,
and explicit per-ticket authorization for the two-band workflow.
"""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import uuid

from run_support import ROOT, LEDGER, STATE, THREAD_ENV, WindowsJob, peak_memory, append_event, save_json, utc_now


TASKS = {
    'MITS_DC_T003R3': dict(task_seconds=75, command_seconds=30, project_seconds=600,
                     repair_cycles=2, ticket_hash='e117dc22da509ad60f12e1ce0f5d9fb1f611a4a0176c2e55352f4b62877ad2e2',
                     test_pattern='test_mits_dc_continuous.py', plot_script=None, stages=['preflight', 'tomography', 'fit', 'spectral_test', 'test_m9', 'test_m10']),
    'MITS_DC_T003R2': dict(task_seconds=65, command_seconds=30, project_seconds=600,
                     repair_cycles=2, ticket_hash='820313c0ff8d9a807983d33f81e1bea588c4bff34fba6dda742d7408cebf5b8b',
                     test_pattern='test_mits_dc_dependencies.py', plot_script=None, stages=['preflight', 'selection', 'spectral_test', 'test_m7', 'test_m8']),
    'MITS_DC_T003R': dict(task_seconds=95, command_seconds=30, project_seconds=600,
                     repair_cycles=2, ticket_hash='390f2c1a863c19dcd953440b2afbd3c7b45a6a665eeab5976fd602ef1e2cd75b',
                     test_pattern='test_mits_dc_tomography.py', plot_script=None, stages=['preflight', 'tomography', 'fit', 'spectral_test', 'diagnostics', 'test_m7', 'test_m8']),
    'MITS_DC_T003': dict(task_seconds=120, command_seconds=35, project_seconds=600,
                     repair_cycles=2, ticket_hash="089a81870d3b22f7e7db7484c4c0a67cb7d8b7742de71bfe0adc8238d166eb05",
                     test_pattern="test_mits_dc_smooth.py", plot_script=None, stages=['preflight', 'data', 'fit', 'groups_0', 'groups_1', 'groups_2', 'freeze', 'diagnostics', 'test_m7', 'test_m8']),
    'MITS_DC_T002': dict(task_seconds=90, command_seconds=30, project_seconds=600,
                     repair_cycles=2, ticket_hash="aaf79f6e22674a2072133997a0ce818689a8978c9c6671a456885fdaf2ce3a35",
                     test_pattern="test_mits_dc_bias.py", plot_script=None, stages=['preflight','data','fit','final']),
    'MITS_DC_T001': dict(task_seconds=150, command_seconds=45, project_seconds=600,
                     repair_cycles=2, ticket_hash="4b39ff9431592fdd60315273580be0e3845beddea70a0c7b2183823981435e86",
                     test_pattern="test_mits_dc.py", plot_script=None, stages=['preflight','data','fit','final']),
    'Q1_2B_ID001': dict(task_seconds=180, command_seconds=165, project_seconds=600,
                     repair_cycles=1, ticket_hash="57105d0a60a347f73f0367f92fc0e64a9f1ee72ff547848fa9ec4840219f25b8",
                     test_pattern="test_q1_identifiability.py", plot_script=None),
    'Q1_2B_NN002': dict(task_seconds=300, command_seconds=295, project_seconds=600,
                     repair_cycles=1, ticket_hash="789288ef4bfff1b1b5a481e0acc2aecf9d9e560d0786801bee8691a2e1380746",
                     test_pattern="test_q1_function.py", plot_script=None),
    'Q1_2B_NN001': dict(task_seconds=240, command_seconds=180, project_seconds=600,
                     repair_cycles=1, ticket_hash="16c5f4caa22c147c855b59a6a1b176a59ec66b20fc9cc162986d973bbaacda8d",
                     test_pattern="test_q1_neural.py", plot_script=None),
    'Q1_2B_T006': dict(task_seconds=45, command_seconds=30, project_seconds=600,
                     repair_cycles=1, ticket_hash="f6868b4eab23217a2441c95f3ddf476e7f8670aceefa7b21da7b1bb954f649cb",
                     test_pattern="test_q1_finaltest.py", plot_script=None),
    'Q1_2B_T005': dict(task_seconds=120, command_seconds=45, project_seconds=600,
                     repair_cycles=1, ticket_hash="d9e2886769521c11ce7e762244c39788842500e7643a0a56a00ef8f40ca90477",
                     test_pattern="test_q1_discovery.py", plot_script=None),
    'Q1_2B_T004': dict(task_seconds=60, command_seconds=30, project_seconds=600,
                     repair_cycles=1, ticket_hash="4a8b538dbcf04c911c07a03bde2213b69b9652ba530ca6a76040860e1fc1c685",
                     test_pattern="test_q1_refinement.py", plot_script=None),
    'Q1_2B_T003': dict(task_seconds=60, command_seconds=30, project_seconds=600,
                     repair_cycles=1, ticket_hash="5e0808188faf3e4f81d566a6fb629a327ee9a2ec7b7ce22875af99b69a98a8a0",
                     test_pattern="test_q1_transfer.py", plot_script=None),
    'Q1_2B_T002': dict(task_seconds=30, command_seconds=15, project_seconds=600,
                     repair_cycles=1, ticket_hash="f149a5374c11837fef9ba5d35333d8cf7d08ebb3baf7f049395bf692da411237",
                     test_pattern="test_q1_fit.py", plot_script=None),
    'Q1_2B_T001': dict(task_seconds=90, command_seconds=45, project_seconds=600,
                     repair_cycles=1, ticket_hash="bc919c7445bbd977eeb6f768c31f61bec6de371ed9f269b3081877421d547ee3",
                     test_pattern="test_q1_2b.py", plot_script=None),
}


def execute(task_id, phase, repair_reason):
    limits = TASKS[task_id]
    stages = limits.get('stages', [])
    if phase not in ['controls', 'science', 'plots', 'audit'] + stages:
        raise RuntimeError('Phase is not implemented for this task.')
    if stages and phase not in ['controls'] + stages:
        raise RuntimeError('Use the prescribed stages for this task.')
    state = json.loads(STATE.read_text(encoding="utf-8"))
    if state["active_task_id"] != task_id or task_id not in state["authorized_task_ids"]:
        raise RuntimeError("Task is not the active user-authorized task.")
    if hashlib.sha256((ROOT / "workflow/inbox" / (task_id + ".md")).read_bytes()).hexdigest() != limits["ticket_hash"]:
        raise RuntimeError("The authorized ticket hash changed.")
    with LEDGER.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    starts = {r["command_id"] for r in rows if r["status"] == "STARTED"}
    ends = [r for r in rows if r["status"] != "STARTED"]
    unmatched = starts - {r["command_id"] for r in ends}
    if unmatched or len(ends) != len({r["command_id"] for r in ends}):
        state["unreconciled_runs"] = sorted(unmatched)
        save_json(STATE, state)
        raise RuntimeError("Ledger needs conservative reconciliation; no worker started.")
    task_rows = [r for r in ends if r["task_id"] == task_id]
    consumption = state["per_task_consumption"][task_id]
    project_spent = max(state["cumulative_numerical_subprocess_seconds"], sum(float(r["elapsed_seconds"]) for r in ends))
    task_spent = max(consumption["numerical_subprocess_seconds"], sum(float(r["elapsed_seconds"]) for r in task_rows))
    project_limit = min(limits["project_seconds"], state.get("project_numerical_ceiling_seconds", limits["project_seconds"]))
    task_limit = min(limits["task_seconds"], consumption["task_limit_seconds"])
    remaining = min(task_limit - task_spent, project_limit - project_spent)
    if remaining <= 0:
        raise RuntimeError("Task or project numerical budget exhausted.")
    phase_rows = [r for r in task_rows if r["attempt_id"].startswith(phase + "-")]
    if phase == "controls" and phase_rows:
        raise RuntimeError("Only one Q1 control probe is permitted.")
    repairs = max(consumption["repair_cycles_consumed"], max((int(r["repair_cycle"]) for r in task_rows), default=0))
    if phase_rows:
        if not repair_reason or repairs >= limits["repair_cycles"]:
            raise RuntimeError("A repeat requires one available repair cycle and a diagnosed reason.")
        repairs += 1
    elif repair_reason:
        raise RuntimeError("A first phase execution is not a repair.")
    if phase != "controls" and not any(r["status"] == "CONTROL_VERIFIED" for r in task_rows):
        raise RuntimeError("Verify the changed task accounting with the single control probe first.")
    work = ROOT / "workflow/work" / task_id
    if stages and phase in stages:
        if phase_rows and phase_rows[-1]['status'] == 'PASSED':
            raise RuntimeError('Valid completed stage exists; reuse it instead of repeating.')
        if (work / 'STOP.json').exists():
            raise RuntimeError('Scientific stop recorded; return for review without another stage.')
        if phase_rows and (work / 'events.jsonl').exists():
            if any(json.loads(line)['event'] == 'FINAL_TEST_EXPOSURE_START'
                   for line in (work / 'events.jsonl').read_text(encoding='utf-8').splitlines()):
                raise RuntimeError('Final test is already exposed; no rerun authorized.')
        for required in stages[:stages.index(phase)]:
            if not any(r['attempt_id'].startswith(required+'-') and r['status']=='PASSED' for r in task_rows):
                raise RuntimeError('Complete the prerequisite stage first: '+required)
    if task_id == "Q1_2B_T006" and phase == "science" and (work / "exposure_events.jsonl").exists():
        if any(json.loads(line)["event"] == "FINAL_TEST_EXPOSURE_START"
               for line in (work / "exposure_events.jsonl").read_text(encoding="utf-8").splitlines()):
            raise RuntimeError("Final-test exposure is irreversible; scientific reruns require a new decision.")
    science_rows = [r for r in task_rows if r["attempt_id"].startswith("science-") or
                    any(r['attempt_id'].startswith(s+'-') for s in stages)]
    plot_input = None
    if phase == "plots":
        if limits["plot_script"] is None:
            raise RuntimeError("This ticket returns numeric tables; no plot command implemented.")
        if not science_rows:
            raise RuntimeError("No saved scientific attempt exists to plot.")
        plot_input = ROOT / json.loads(science_rows[-1]["notes"])["output"] / "metrics.json"
        if not plot_input.is_file():
            raise RuntimeError("No saved metrics; plots cannot run physics.")
    elif phase == "science" and science_rows:
        previous = ROOT / json.loads(science_rows[-1]["notes"])["output"] / "metrics.json"
        if previous.exists():
            old = json.loads(previous.read_text(encoding="utf-8"))
            if old.get("stop_reason") in ("REQUIRED_SCIENTIFIC_CRITERION_FAILED", "MANIFEST_CHECK_FAILED",
                                           "INPUT_INTEGRITY_STOP", "CONDITIONING_STOP", "SCALING_STOP", "ZERO_REFERENCE_STOP",
                                           "NUMERICAL_QUALITY_STOP", "EXPOSURE_STOP", "SOURCE_STOP",
                                           "UNSAFE_SPECTRUM_STOP", "CONVERGENCE_STOP", "ARTIFACT_LIMIT_STOP",
                                           "RANK_STOP", "LINEAR_ALGEBRA_STOP", "MISSING_INPUT_STOP"):
                raise RuntimeError("A scientific/integrity stop requires review; no repeat authorized.")
            if old.get("complete") and not old.get("required_failures"):
                raise RuntimeError("Valid complete evidence exists; reuse it instead of rerunning.")
    attempt = f"{phase}-{len(phase_rows)+1:02d}"
    command_id = uuid.uuid4().hex
    output = work / f"{attempt}-{command_id[:8]}"
    output.mkdir(parents=True, exist_ok=False)
    timeout = min(limits["command_seconds"], consumption["command_limit_seconds"], remaining)
    env = os.environ.copy()
    env.update(THREAD_ENV)
    env.update(PYTHONPATH=str(ROOT / "src"), PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg",
               MPLCONFIGDIR=str(work / "matplotlib"), QGEOM_OUTPUT_DIR=str(output),
               QGEOM_TASK_ID=task_id, QGEOM_ACCOUNTED_RUN=command_id,
               CUDA_VISIBLE_DEVICES="", OMP_DYNAMIC="FALSE", MKL_DYNAMIC="FALSE")
    if phase == "controls":
        timeout = min(timeout, 1.0)
        code = "import os,time; names=" + repr(list(THREAD_ENV)) + "; assert os.environ['QGEOM_TASK_ID']==" + repr(task_id) + "; assert all(os.environ[n]=='2' for n in names); print('Q1_CAPS_OK',flush=True); time.sleep(30)"
        command = [sys.executable, "-B", "-c", code]
    elif phase == "audit":
        if task_id != "Q1_2B_NN002":
            raise RuntimeError("Saved-source audit is scoped to NN002 only.")
        timeout = min(timeout, 15.0)
        command = [sys.executable, "-B", "scripts/audit_q1_function.py"]
    elif phase == "science":
        command = [sys.executable, "-B", "-m", "unittest", "discover", "-s", "tests", "-p", limits["test_pattern"], "-v"]
    elif phase in stages:
        env['QGEOM_STAGE'] = phase
        command = [sys.executable, '-B', '-m', 'unittest', 'discover', '-s', 'tests', '-p', limits['test_pattern'], '-v']
    else:
        command = [sys.executable, "-B", limits["plot_script"], str(plot_input)]
    job = WindowsJob()
    row = dict(task_id=task_id, attempt_id=attempt, command_id=command_id,
               command=subprocess.list2cmdline(command), start_utc=utc_now(), end_utc="", elapsed_seconds="0",
               status="STARTED", repair_cycle=repairs, threads=2, workers=1, peak_memory_bytes="",
               task_cumulative_seconds=task_spent, project_cumulative_seconds=project_spent,
               ai_usage_value="", ai_usage_unit="", notes=json.dumps({"reserved_timeout_seconds": timeout,
               "output": output.relative_to(ROOT).as_posix(), "repair_reason": repair_reason}))
    append_event(row)
    save_json(output / "command.json", dict(argv=command, cwd=str(ROOT), thread_environment=THREAD_ENV,
              timeout_seconds=timeout, phase=phase, task_id=task_id, task_limit_seconds=task_limit,
              project_limit_seconds=project_limit, prior_task_seconds=task_spent, prior_project_seconds=project_spent))
    process, memory, returncode, error = None, None, None, None
    status = "ERROR"
    started = time.perf_counter()
    try:
        with (output / "test_output.txt").open("wb") as log:
            process = subprocess.Popen(command, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
            job.assign(process)
            try:
                returncode = process.wait(timeout=max(0.001, timeout - (time.perf_counter() - started)))
                status = "PASSED" if returncode == 0 else "FAILED"
            except subprocess.TimeoutExpired:
                job.close()
                process.wait()
                returncode, status = process.returncode, "TIMED_OUT"
            memory = peak_memory(process)
    except BaseException as exc:
        error = repr(exc)
        status = "INTERRUPTED" if isinstance(exc, KeyboardInterrupt) else "ERROR"
    finally:
        job.close()
        if process is not None and process.poll() is None:
            process.kill()
            process.wait()
        elapsed = time.perf_counter() - started
        if phase == "controls" and status == "TIMED_OUT" and "Q1_CAPS_OK" in (output / "test_output.txt").read_text(errors="replace"):
            status = "CONTROL_VERIFIED"
        elif phase == "controls" and status == "PASSED":
            status = "CONTROL_FAILED"
        row.update(end_utc=utc_now(), elapsed_seconds=f"{elapsed:.9f}", status=status,
                   peak_memory_bytes=memory if memory is not None else "", task_cumulative_seconds=f"{task_spent+elapsed:.9f}",
                   project_cumulative_seconds=f"{project_spent+elapsed:.9f}", notes=json.dumps({"timeout_seconds": timeout,
                   "output": output.relative_to(ROOT).as_posix(), "returncode": returncode, "error": error,
                   "repair_reason": repair_reason, "memory_method": "Windows PeakWorkingSetSize; memory target advisory"}))
        append_event(row)
        state["cumulative_numerical_subprocess_seconds"] = project_spent + elapsed
        consumption.update(numerical_subprocess_seconds=task_spent+elapsed, repair_cycles_consumed=repairs,
                           scientific_attempts=len(science_rows)+int(phase=="science" or phase in stages),
                           remaining_seconds=min(task_limit-task_spent-elapsed, project_limit-project_spent-elapsed))
        state["last_execution"] = row
        state["scientific_status"] = "EXECUTED_AWAITING_RETURN" if phase != "controls" else "CONTROLS_VERIFIED" if status == "CONTROL_VERIFIED" else "BLOCKED"
        save_json(STATE, state)
        save_json(output / "execution.json", row)
    print(json.dumps(dict(status=status, task_id=task_id, output=str(output), elapsed_seconds=elapsed,
                         task_remaining_seconds=task_limit-task_spent-elapsed, project_remaining_seconds=project_limit-project_spent-elapsed,
                         error=error), indent=2))
    return 0 if status in ("PASSED", "CONTROL_VERIFIED") else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--task", choices=list(TASKS), required=True)
    parser.add_argument("--phase", choices=sorted(set(["controls", "science", "plots", "audit"] + [s for t in TASKS.values() for s in t.get("stages", [])])), required=True)
    parser.add_argument("--repair-reason")
    args = parser.parse_args()
    work = ROOT / "workflow/work"
    lock = work / "runner.lock"
    descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    try:
        os.write(descriptor, json.dumps(dict(pid=os.getpid(), task=args.task)).encode())
        os.fsync(descriptor)
        if list(work.glob("*/runner.lock")):
            raise RuntimeError("A legacy task lock exists; refuse a concurrent worker.")
        return execute(args.task, args.phase, args.repair_reason)
    finally:
        os.close(descriptor)
        lock.unlink()


if __name__ == "__main__":
    sys.exit(main())
