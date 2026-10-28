"""Evaluate the frozen formulas (formula_frozen.json) for a pair or an occupation pattern (Phase 3b Tasks I, J)."""
from fractions import Fraction
import numpy as np
from common import HERE, read
from qgeom.geometry import band_library as bl
from named_library import full_columns, extras, extra_value

FORMULA = read(HERE/'formula_frozen.json')['formula']


def terms(key):
    order = int(key.split('q^')[1][0])
    cols = {c.name: c for c in full_columns(order)}
    ex = {e.name: e for e in extras(order, unrestricted=True)}
    out = []
    for t in FORMULA[key]['terms']:
        obj = cols.get(t['column']) or ex[t['column']]
        out.append((float(Fraction(t['fraction'])), obj, t['column'] in ex))
    return order, out


def predict_pair(ctx, key, nu, gamma, axes):
    order, ts = terms(key)
    assert not any(e for _, _, e in ts)
    return sum(c*bl.value(ctx, obj, nu, gamma, axes, order) for c, obj, _ in ts)


def predict_summed(ctx, key, occ, axes):
    order, ts = terms(key)
    n = ctx['bands']
    pairs = [(a, b) for a in occ for b in range(n) if b not in occ]
    total = 0
    for c, obj, is_extra in ts:
        if is_extra:
            total = total+c*extra_value(ctx, obj, occ, axes, order)
        else:
            total = total+c*sum(bl.value(ctx, obj, a, b, axes, order) for a, b in pairs)
    return total
