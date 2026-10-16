"""Build locally and smoke-test the installed wheel without changing the environment."""
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import zipfile


def main():
    root = Path(__file__).resolve().parents[1]
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    output = root/"artifacts"/f"installation_{stamp}"
    site, tmp = output/"site", output/"tmp"
    tmp.mkdir(parents=True)
    env = dict(os.environ, TEMP=str(tmp), TMP=str(tmp), OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", PIP_DISABLE_PIP_VERSION_CHECK="1")
    records = []
    def run(name, command, *, cwd=root, extra_env=None):
        start = time.perf_counter()
        process = subprocess.run(command, cwd=cwd, env=dict(env, **(extra_env or {})),
                                 capture_output=True, text=True, timeout=60)
        log = output/f"{name}.log"
        log.write_text(process.stdout+process.stderr, encoding="utf-8")
        records.append({"name": name, "command": command, "exit_code": process.returncode,
                        "wall_seconds": time.perf_counter()-start, "log": log.name,
                        "log_sha256": sha256(log.read_bytes()).hexdigest()})
        print(f"{name}: exit {process.returncode}")
        if process.returncode:
            raise RuntimeError(log.read_text(encoding="utf-8"))
    run("build", [sys.executable, "-c", "from setuptools.build_meta import build_wheel, build_sdist; "
                  "print(build_wheel('dist')); print(build_sdist('dist'))"])
    wheel = root/"dist"/"kubo_identify-0.1.0-py3-none-any.whl"
    # Verify actual source payload, not merely a successful build command.
    with zipfile.ZipFile(wheel) as archive:
        if archive.testzip() is not None:
            raise RuntimeError("Wheel CRC failure")
        for path in (root/"src"/"kubo_identify").glob("*.py"):
            if archive.read(f"kubo_identify/{path.name}") != path.read_bytes():
                raise RuntimeError(f"Stale source in wheel: {path.name}")
    run("install", [sys.executable, "-m", "pip", "install", "--no-index", "--no-deps",
                    "--no-compile", "--no-cache-dir", "--target", str(site), str(wheel)])
    run("import", [sys.executable, "-c",
                   "from pathlib import Path; import kubo_identify; "
                   "print(kubo_identify.__version__); print(kubo_identify.__file__); "
                   "assert Path(kubo_identify.__file__).resolve().is_relative_to(Path('site').resolve())"],
        cwd=output, extra_env={"PYTHONPATH": str(site)})
    run("installed_demo", [sys.executable, "-m", "kubo_identify", "demo", "--output", str(output/"demo")],
        cwd=output, extra_env={"PYTHONPATH": str(site)})
    record = {"created_utc": stamp, "commands": records, "all_passed": True,
              "wheel": str(wheel.relative_to(root)), "wheel_sha256": sha256(wheel.read_bytes()).hexdigest(),
              "source_payload_verified": True, "installed_import_path_verified": True,
              "scope": "Workspace target install; no global environment modification or downloads"}
    (output/"installation.json").write_text(json.dumps(record, indent=2)+"\n", encoding="utf-8")
    print(f"Evidence: {output}")


if __name__ == "__main__":
    main()
