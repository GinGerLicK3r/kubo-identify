"""Accounted, single-worker CP1 execution. Uses only Python's standard library.

STARTED and terminal events are appended and fsynced to the persistent CSV.
An unmatched STARTED event blocks further execution pending conservative manual
reconciliation; its reserved timeout is recorded, never silently reset.
On Windows a kill-on-close Job Object contains the worker, including children.
"""

import argparse
import csv
import ctypes
from ctypes import wintypes
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import uuid


ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / "workflow/budget_ledger.csv"
STATE = ROOT / "workflow/state.json"
WORK = ROOT / "workflow/work/CP1_T001"
THREAD_ENV = {
    name: "2" for name in (
        "OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS",
        "BLIS_NUM_THREADS",
    )
}


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def save_json(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def append_event(row):
    with LEDGER.open(newline="", encoding="utf-8") as stream:
        fields = next(csv.reader(stream))
    with LEDGER.open("a", newline="", encoding="utf-8") as stream:
        csv.DictWriter(stream, fieldnames=fields).writerow(row)
        stream.flush()
        os.fsync(stream.fileno())


class WindowsJob:
    """The job is not inherited, so parent death closes it and kills the worker."""

    def __init__(self):
        if os.name != "nt":
            raise RuntimeError("This runner requires Windows Job Objects.")
        size_t = ctypes.c_size_t

        class BasicLimits(ctypes.Structure):
            _fields_ = [
                ("PerProcessUserTimeLimit", ctypes.c_longlong),
                ("PerJobUserTimeLimit", ctypes.c_longlong),
                ("LimitFlags", wintypes.DWORD),
                ("MinimumWorkingSetSize", size_t), ("MaximumWorkingSetSize", size_t),
                ("ActiveProcessLimit", wintypes.DWORD), ("Affinity", size_t),
                ("PriorityClass", wintypes.DWORD), ("SchedulingClass", wintypes.DWORD),
            ]

        class IOCounters(ctypes.Structure):
            _fields_ = [(name, ctypes.c_ulonglong) for name in (
                "ReadOperationCount", "WriteOperationCount", "OtherOperationCount",
                "ReadTransferCount", "WriteTransferCount", "OtherTransferCount",
            )]

        class ExtendedLimits(ctypes.Structure):
            _fields_ = [
                ("BasicLimitInformation", BasicLimits), ("IoInfo", IOCounters),
                ("ProcessMemoryLimit", size_t), ("JobMemoryLimit", size_t),
                ("PeakProcessMemoryUsed", size_t), ("PeakJobMemoryUsed", size_t),
            ]

        self.kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        self.kernel.CreateJobObjectW.argtypes = [ctypes.c_void_p, wintypes.LPCWSTR]
        self.kernel.CreateJobObjectW.restype = wintypes.HANDLE
        self.kernel.SetInformationJobObject.argtypes = [wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p, wintypes.DWORD]
        self.kernel.AssignProcessToJobObject.argtypes = [wintypes.HANDLE, wintypes.HANDLE]
        self.kernel.CloseHandle.argtypes = [wintypes.HANDLE]
        self.handle = self.kernel.CreateJobObjectW(None, None)
        if not self.handle:
            raise ctypes.WinError(ctypes.get_last_error())
        limits = ExtendedLimits()
        # KILL_ON_JOB_CLOSE plus ACTIVE_PROCESS, with exactly one worker.
        limits.BasicLimitInformation.LimitFlags = 0x2000 | 0x0008
        limits.BasicLimitInformation.ActiveProcessLimit = 1
        if not self.kernel.SetInformationJobObject(self.handle, 9, ctypes.byref(limits), ctypes.sizeof(limits)):
            self.close()
            raise ctypes.WinError(ctypes.get_last_error())

    def assign(self, process):
        if not self.kernel.AssignProcessToJobObject(self.handle, wintypes.HANDLE(int(process._handle))):
            raise ctypes.WinError(ctypes.get_last_error())

    def close(self):
        if self.handle:
            self.kernel.CloseHandle(self.handle)
            self.handle = None


def peak_memory(process):
    class Counters(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [
            (name, ctypes.c_size_t) for name in (
                "PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage",
                "QuotaPagedPoolUsage", "QuotaPeakNonPagedPoolUsage", "QuotaNonPagedPoolUsage",
                "PagefileUsage", "PeakPagefileUsage",
            )
        ]
    counters = Counters()
    counters.cb = ctypes.sizeof(counters)
    api = ctypes.WinDLL("psapi", use_last_error=True)
    api.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.c_void_p, wintypes.DWORD]
    ok = api.GetProcessMemoryInfo(wintypes.HANDLE(int(process._handle)), ctypes.byref(counters), counters.cb)
    return int(counters.PeakWorkingSetSize) if ok else None


def execute(phase):
    state = json.loads(STATE.read_text(encoding="utf-8"))
    if state["active_task_id"] != "CP1_T001" or "CP1_T001" not in state["authorized_task_ids"]:
        raise RuntimeError("CP1_T001 must be the active authorized ticket.")
    with LEDGER.open(newline="", encoding="utf-8") as stream:
        events = list(csv.DictReader(stream))
    started = {e["command_id"] for e in events if e["status"] == "STARTED"}
    finished = {e["command_id"] for e in events if e["status"] != "STARTED"}
    unmatched = sorted(started - finished)
    if unmatched:
        state["unreconciled_runs"] = unmatched
        save_json(STATE, state)
        raise RuntimeError("Unreconciled STARTED records; charge reserved time conservatively before any retry: " + str(unmatched))
    terminal = [e for e in events if e["status"] != "STARTED"]
    project_spent = max(float(state["cumulative_numerical_subprocess_seconds"]), sum(float(e["elapsed_seconds"]) for e in terminal))
    task_spent = max(float(state["per_task_consumption"]["CP1_T001"]["numerical_subprocess_seconds"]), sum(float(e["elapsed_seconds"]) for e in terminal if e["task_id"] == "CP1_T001"))
    remaining = 600.0 - max(task_spent, project_spent)
    if remaining <= 0:
        raise RuntimeError("600-second cumulative budget exhausted.")
    science_events = [e for e in terminal if e["task_id"] == "CP1_T001" and e["attempt_id"].startswith("science-")]
    plot_events = [e for e in terminal if e["task_id"] == "CP1_T001" and e["attempt_id"].startswith("plot-")]
    repairs = max(0, len(science_events) - 1) + len(plot_events)
    is_repair = phase == "plot" or (phase == "science" and bool(science_events))
    if is_repair and repairs >= 2:
        raise RuntimeError("Two repair cycles already consumed.")
    if phase in ("science", "plot") and not any(e["status"] == "CONTROL_VERIFIED" for e in terminal):
        raise RuntimeError("Run verify-controls before the first scientific command.")
    plot_input = None
    if phase == "plot":
        if not science_events:
            raise RuntimeError("No recorded scientific batch to plot.")
        plot_input = ROOT / json.loads(science_events[-1]["notes"])["output"] / "metrics.json"
        if not json.loads(plot_input.read_text(encoding="utf-8"))["complete"]:
            raise RuntimeError("Incomplete scientific batch; no convergence plot repair.")
    phase_count = len(science_events) if phase == "science" else len(plot_events) if phase == "plot" else len(terminal)
    attempt = f"{phase}-{phase_count + 1:02d}"
    command_id = uuid.uuid4().hex
    output = WORK / f"{attempt}-{command_id[:8]}"
    output.mkdir(parents=True, exist_ok=False)
    timeout = min(180.0, remaining)
    env = os.environ.copy()
    env.update(THREAD_ENV)
    env.update({
        "PYTHONPATH": str(ROOT / "src"), "PYTHONDONTWRITEBYTECODE": "1",
        "MPLBACKEND": "Agg", "MPLCONFIGDIR": str(WORK / "matplotlib"),
        "QGEOM_OUTPUT_DIR": str(output), "QGEOM_ACCOUNTED_RUN": command_id,
        "CUDA_VISIBLE_DEVICES": "", "OMP_DYNAMIC": "FALSE", "MKL_DYNAMIC": "FALSE",
    })
    if phase == "verify-controls":
        timeout = min(timeout, 1.0)
        code = "import os,time; names=" + repr(list(THREAD_ENV)) + "; assert all(os.environ[x]=='2' for x in names); print('THREAD_CAPS_OK', flush=True); time.sleep(30)"
        command = [sys.executable, "-B", "-c", code]
    elif phase == "plot":
        command = [sys.executable, "-B", "scripts/plot_cp1.py", str(plot_input)]
    else:
        command = [sys.executable, "-B", "-m", "unittest", "discover", "-s", "tests", "-p", "test_cp1.py", "-v"]
    job = WindowsJob()  # Fail before starting work if process containment is unavailable.
    row = dict(task_id="CP1_T001", attempt_id=attempt, command_id=command_id,
               command=subprocess.list2cmdline(command), start_utc=utc_now(), end_utc="",
               elapsed_seconds="0", status="STARTED", repair_cycle=repairs + int(is_repair),
               threads=2, workers=1, peak_memory_bytes="", task_cumulative_seconds=task_spent,
               project_cumulative_seconds=project_spent, ai_usage_value="", ai_usage_unit="",
               notes=json.dumps({"reserved_timeout_seconds": timeout, "output": output.relative_to(ROOT).as_posix()}))
    append_event(row)
    save_json(output / "command.json", {"argv": command, "cwd": str(ROOT), "thread_environment": THREAD_ENV, "timeout_seconds": timeout, "phase": phase})
    process = None
    status, error, memory, returncode = "ERROR", None, None, None
    start = time.perf_counter()
    try:
        with (output / "test_output.txt").open("wb") as log:
            process = subprocess.Popen(command, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
            job.assign(process)
            try:
                returncode = process.wait(timeout=max(0.001, timeout - (time.perf_counter() - start)))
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
        elapsed = time.perf_counter() - start
        if phase == "verify-controls":
            log_text = (output / "test_output.txt").read_text(encoding="utf-8", errors="replace")
            if status == "TIMED_OUT" and "THREAD_CAPS_OK" in log_text:
                status = "CONTROL_VERIFIED"
            elif status == "PASSED":
                status = "CONTROL_FAILED"
        row.update(end_utc=utc_now(), elapsed_seconds=f"{elapsed:.9f}", status=status,
                   peak_memory_bytes=memory if memory is not None else "",
                   task_cumulative_seconds=f"{task_spent + elapsed:.9f}", project_cumulative_seconds=f"{project_spent + elapsed:.9f}",
                   notes=json.dumps({"timeout_seconds": timeout, "returncode": returncode, "error": error, "output": output.relative_to(ROOT).as_posix(), "memory_method": "Windows GetProcessMemoryInfo PeakWorkingSetSize; no memory cap"}))
        append_event(row)
        state["cumulative_numerical_subprocess_seconds"] = project_spent + elapsed
        state["per_task_consumption"]["CP1_T001"].update(
            numerical_subprocess_seconds=task_spent + elapsed,
            scientific_attempts=len(science_events) + int(phase == "science"),
            repair_cycles_consumed=repairs + int(is_repair),
        )
        state["last_execution"] = row
        state["scientific_status"] = "EXECUTED_AWAITING_RETURN" if phase in ("science", "plot") else "AUTHORIZED_CONTROLS_VERIFIED" if status == "CONTROL_VERIFIED" else "BLOCKED"
        save_json(STATE, state)
        save_json(output / "execution.json", row)
    print(json.dumps({"status": status, "output": str(output), "elapsed_seconds": elapsed,
                      "remaining_seconds": 600 - max(task_spent + elapsed, project_spent + elapsed), "error": error}, indent=2))
    return 0 if status in ("PASSED", "CONTROL_VERIFIED") else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", choices=["verify-controls", "science", "plot"], required=True)
    args = parser.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    lock = WORK / "runner.lock"
    descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    try:
        os.write(descriptor, str(os.getpid()).encode("ascii"))
        return execute(args.phase)
    finally:
        os.close(descriptor)
        lock.unlink()


if __name__ == "__main__":
    sys.exit(main())
