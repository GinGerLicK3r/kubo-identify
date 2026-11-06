"""v14 migration, Task M5: run one checker or evaluator of a frozen formula with its results redirected.

python rerun.py <seconds> <tag> <study directory> <script> [args...]

The script's `write` (from its directory's common module) is replaced, so nothing under its results/ directory changes: the
output goes to studies/phu/v14/results/<tag>__<file name>. A hard stop after <seconds> keeps a step below the 10-minute limit.
No fit: only checkers and evaluators are run this way.
"""
import json
import os
import runpy
import signal
import sys
import time
from pathlib import Path

seconds, tag, study, script, *args = sys.argv[1:]
HERE = Path(__file__).resolve().parent
root = HERE.parent/study
sys.path.insert(0, str(root))
os.chdir(root)
start = time.time()
import common  # noqa: E402


def redirected(path, obj, *a, **k):
    out = HERE/'results'/f'{tag}__{Path(path).name}'
    with open(out, 'w') as fh:
        json.dump(obj, fh, indent=1, ensure_ascii=False, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o))
    print(f'[{time.time()-start:.0f} s] written {out.name}', flush=True)


common.write = redirected


def stop(*_):
    print(f'STOPPED at the {seconds} s limit', flush=True)
    os._exit(3)


signal.signal(signal.SIGALRM, stop)
signal.alarm(int(seconds))
sys.argv = [str(root/script)]+args
runpy.run_path(str(root/script), run_name='__main__')
print(f'finished in {time.time()-start:.0f} s', flush=True)
