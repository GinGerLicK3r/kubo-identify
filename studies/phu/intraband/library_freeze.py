"""Phase 2 Task D: freeze the canonical q || x libraries (from results/library_rank.json) before any fit.

python library_freeze.py   (from this folder; writes library_frozen.json)

Per target: the generated columns, the columns dropped by the rank test (exact relations), the
kept canonical columns, and the Delta^r control library (kept columns times Delta^r, r = -1, 0, +1).
"""
from common import HERE, read, write
from qgeom.geometry.intraband_library import generate_intraband_library

rank = read(HERE/'results'/'library_rank.json')
frozen = {}
for name, d in rank.items():
    columns = generate_intraband_library(tuple(d['target']))
    names = [c.name for c in columns]
    assert names == d['names']
    kept = [n for n in names if n not in d['dropped']]
    control = [c.name for c in generate_intraband_library(tuple(d['target']), delta_powers=(-1, 0, 1))
               if c.name.split(' | ')[0].split('*Delta^')[0] + ' | ' + c.name.split(' | ')[1] in kept
               or (c.delta_power == 0 and c.name in kept)]
    frozen[name] = dict(target=d['target'], generated=len(names), dropped=d['dropped'], columns=kept, control_columns=control)
    print(f"{name:6s} generated {len(names):4d} kept {len(kept):4d} control {len(control):5d}")
write(HERE/'library_frozen.json', dict(note='Frozen before any fit or label evaluation (Phase 2, q || x).', libraries=frozen))
