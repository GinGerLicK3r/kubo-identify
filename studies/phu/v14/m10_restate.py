"""v14 migration, Task M10: substitute the v14 decomposition into the stored forms that contain Λ̃. Not a fit, no elimination.

python m10_restate.py -> results/m10_reduced.json

The frozen general result (translate_3D_n6.json) has no rank-4 term, so it is not touched. The stored reduced forms g_reduced_*_n2
and g_reduced_*_n3 do. Every Λ̃ term sits in a block whose energy monomial carries no index, so the block is antisymmetric in i, j and
symmetric in h, k, and there (v14 Section 6, cyclic brackets written out)
  Λ̃^x_{i,hjk} = −2(2∂_(i T_hjk) − ∂_i T_hjk + ¼∂_(h ∂_j Ω_k)i − 3g_(hj Ω_k)i)
             ≡ 2∂_iT^x_hjk − ⅓∂_h∂_iΩ^x_jk + (1/6)∂_h∂_kΩ^x_ij + 4g^x_hi Ω^x_jk − 2g^x_hk Ω^x_ij.
Each Λ̃ term is replaced by these five columns and equal columns are added: the coefficients of every other term are unchanged.
The terms are found by name in the column list that named_result.load already uses to read a frozen form (symbolic, nothing
evaluated). Checks on stored development models: the block substitution pointwise, and the whole restated form against the labels.
"""
import json
import signal
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'q2_named'))
from common4b import models  # noqa: E402
import census_tools as ct  # noqa: E402
import named_result as nr  # noqa: E402
import translate as tr  # noqa: E402
import e_validate as ev  # noqa: E402

ev.SIZES.update({3: (1, 2), 2: (1,)})
start = time.time()
signal.signal(signal.SIGALRM, lambda *_: sys.exit('STOPPED at the 280 s limit'))
signal.alarm(280)
Q = HERE.parent/'q2_named'/'results'
LAB = dict(nu='ν', ga='γ', mu='μ', la='λ')


def pieces(x):
    return [(Fr(2), f'∂_iT^{x}_{{hjk}}'), (Fr(-1, 3), f'∂_h∂_iΩ^{x}_{{jk}}'), (Fr(1, 6), f'∂_h∂_kΩ^{x}_{{ij}}'),
            (Fr(4), f'g^{x}_{{hi}} Ω^{x}_{{jk}}'), (Fr(-2), f'g^{x}_{{hk}} Ω^{x}_{{ij}}')]


def restate(path, n):
    frozen = nr.load(path, n)
    out, report = [], {}
    for b, terms in frozen:
        if not any('Λ' in c.display() for _, c in terms):
            out.append((b, terms))
            continue
        cols, _ = tr.ordered_columns(b, n)
        by = {}
        for c in cols:
            by.setdefault(c.display(), c)
        new = {c.display(): [f, c] for f, c in terms if 'Λ' not in c.display()}
        for f, c in terms:
            if 'Λ' not in c.display():
                continue
            x = c.display().split('^')[1].split('_')[0]
            for m, name in pieces(x):
                if name not in by:
                    raise SystemExit(f'no column {name} in block {b["name"]}')
                new.setdefault(name, [Fr(0), by[name]])[0] += f*m
        kept = [(f, c) for f, c in new.values() if f]
        out.append((b, kept))
        report[b['name']] = dict(frozen=[(str(f), c.display()) for f, c in terms], restated=[(str(f), c.display()) for f, c in kept],
                                 cancelled=[k for k, (f, _) in new.items() if not f])
    return frozen, out, report


def block_difference(frozen, restated, p, rng):
    data = ct.Data([p], 4, order=4)
    worst = 0.
    for (b, old), (_, new) in zip(frozen, restated):
        if len(b['fixed']) > p['bands'] or old is new:
            continue
        blk = data.blocks(b['fixed'], b['letters'], rng, 40)
        A = ct.evaluate([c for _, c in old], blk)@np.array([float(f) for f, _ in old])
        B = ct.evaluate([c for _, c in new], blk)@np.array([float(f) for f, _ in new])
        worst = max(worst, float(np.abs(A-B).max()/np.abs(A).max()))
    return worst


sets = models()
out = {}
for tag, n, case in (('2D_n2', 2, 'PHU_T1'), ('3D_n2', 2, 'PHU_T1'), ('2D_n3', 3, 'PHU_M1'), ('3D_n3', 3, 'PHU_M9')):
    frozen, restated, rep = restate(Q/f'g_reduced_{tag}.json', n)
    rng = np.random.default_rng(20261105)
    p = sets[case] if case in sets else None
    if p is None:
        import common4b
        p = common4b.models('two_band')[case]
    d = block_difference(frozen, restated, p, rng)
    a = ev.compare_model(p, frozen, np.random.default_rng(1))
    b = ev.compare_model(p, restated, np.random.default_rng(1))
    out[tag] = dict(model=case, terms_frozen=sum(len(t) for _, t in frozen), terms_restated=sum(len(t) for _, t in restated), blocks=rep,
                    substitution_pointwise=d, frozen_against_labels=a['pair_resolved_relative_L2'],
                    restated_against_labels=b['pair_resolved_relative_L2'])
    print(f'[{time.time()-start:.0f} s]', tag, case, {k: v for k, v in out[tag].items() if k != 'blocks'}, flush=True)
    json.dump(out, open(HERE/'results'/'m10_reduced.json', 'w'), indent=1, ensure_ascii=False)
