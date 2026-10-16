"""Repeatable local verification using this interpreter; no dependency downloads."""
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import time


def main():
    root = Path(__file__).resolve().parents[1]
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    output = root/"artifacts"/f"verification_{stamp}"
    output.mkdir(parents=True)
    env = dict(os.environ, PYTHONPATH=str(root/"src"), OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    commands = [
        ("tests", [sys.executable, "-m", "unittest", "discover", "-s", "tests", "-v"]),
        ("demo_pointwise", [sys.executable, "-m", "kubo_identify", "demo", "--output", str(output/"demo_pointwise")]),
        ("demo_integrated", [sys.executable, "-m", "kubo_identify", "demo", "--mode", "integrated", "--output", str(output/"demo_integrated")]),
        ("custom_problem", [sys.executable, "-m", "kubo_identify", "run", "examples/custom_problem.py", "--output", str(output/"custom_problem")]),
        ("zero_frequency_limit", [sys.executable, "-m", "kubo_identify", "run", "examples/zero_frequency_limit.py", "--output", str(output/"zero_frequency_limit")]),
    ]
    records = []
    for name, command in commands:
        start = time.perf_counter()
        completed = subprocess.run(command, cwd=root, env=env, capture_output=True, text=True, timeout=60)
        seconds = time.perf_counter()-start
        log = output/f"{name}.log"
        log.write_text(completed.stdout+completed.stderr, encoding="utf-8")
        records.append({"name": name, "command": command, "exit_code": completed.returncode,
                        "wall_seconds": seconds, "log": log.name,
                        "log_sha256": sha256(log.read_bytes()).hexdigest()})
        print(f"{name}: exit {completed.returncode}, {seconds:.3f}s")
        if completed.returncode:
            print(completed.stdout+completed.stderr)
    source_hashes = {str(path.relative_to(root)).replace("\\", "/"): sha256(path.read_bytes()).hexdigest()
                     for folder in ("src", "tests", "examples", "tools")
                     for path in sorted((root/folder).rglob("*.py"))}
    record = {"created_utc": stamp, "python": sys.version, "commands": records,
              "all_passed": all(r["exit_code"] == 0 for r in records),
              "source_sha256": source_hashes}
    (output/"verification.json").write_text(json.dumps(record, indent=2)+"\n", encoding="utf-8")
    print(f"Evidence: {output}")
    return 0 if record["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
