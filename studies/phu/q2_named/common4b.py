"""Shared Phase 4b code (study code, user's lane): paths to the Phase 4a machinery, the 4b model sets, timing/memory log.

Phase 4b reuses the Phase 4a study code in studies/phu/fourth_order/ unchanged (imported, never edited).
"""
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
FOURTH = HERE.parent/'fourth_order'
sys.path.insert(0, str(FOURTH))
sys.path.insert(1, str(HERE.parent/'interband'))
import common as c4  # noqa: E402  (Phase 4a common: model sets, build, grid, read/write)
from common import read, write, build, grid, sha256  # noqa: E402,F401

HELDOUT_4B = HERE/'heldout_4b.json'


def models(which=c4.DEVELOPMENT, dimension=None, bands=None):
    """Development sets of Phases 3a-4a (as Phase 4a); 'heldout_4b' is the fresh Phase 4b held-out set."""
    if which == 'heldout_4b':
        out = {p['case_id']: p for p in read(HELDOUT_4B)['models']}
        return {k: p for k, p in out.items()
                if (dimension is None or p['dimension'] == dimension) and (bands is None or p['bands'] == bands)}
    out = c4.models(which, dimension, bands)
    if which == c4.DEVELOPMENT and (HERE/'development_4b.json').exists():     # Phase 4b: PHU_K1 (3D n = 7)
        out.update({p['case_id']: p for p in read(HERE/'development_4b.json')['models']
                    if (dimension is None or p['dimension'] == dimension) and (bands is None or p['bands'] == bands)})
    return out


T0 = time.time()


def log(msg, fh=None):
    """Print with wall time since start and the peak resident memory so far (GB)."""
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**30     # bytes on macOS
    s = f'[{time.strftime("%H:%M:%S")} +{time.time()-T0:.0f} s, peak {rss:.1f} GB] {msg}'
    print(s, flush=True)
    if fh is not None:
        fh.write(s+'\n')
        fh.flush()
