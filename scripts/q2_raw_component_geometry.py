"""C2 geometry for a three-band xy,xx component, independent of all spectral weights.

At three bands the external pair and its unique spectator exhaust the band labels.
An internal sum over a single other band is identical to using that spectator,
and an internal sum over two distinct other bands is empty. Enumerating all three
fixed band labels therefore contains each allowed specialized C2 object, and
also allows all three band energies to weight each object. Axis placements are
specialized before evaluation. The output is a spanning superset before rank
reduction; no fit, energy denominator, or frozen block support enters here.
"""
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
# The C2 generator and invariant algebra are identical at Phase 5 (3efde62).
FIXED = ("nu", "ga", "mu")
AXES = {"x": 0, "y": 1}
SLOTS = ("xxxy", "xxx", "xxy", "xx", "xy")


@lru_cache(maxsize=None)
def _catalog():
    from third_party.phu_phase5.runtime import named_columns
    return {slot: named_columns.columns(FIXED, tuple(slot), 3, 0)[0] for slot in SLOTS}


def geometry_groups(ctx, rows=None):
    """Return {geometry axis multiset: (column display names, real G x M array)}.

    Accept a projector-jet list P or context containing P. Axes in the keys
    are geometric slots. The complement in xxxy is carried by the energy.
    """
    P = ctx["P"] if isinstance(ctx, dict) else ctx
    if len(P) != 3:
        raise ValueError("The three-band specialization requires exactly three bands")
    rows = slice(None) if rows is None else rows
    matrices = {(label, tuple("xy"[i] for i in key)): value[rows]
                for label, band in zip(FIXED, P) for key, value in band.items()}
    size = len(matrices["nu", ()])
    cache = {}

    def trace(word):
        factors = tuple((symbol, tuple(sorted(letters))) for symbol, letters in word if symbol != "I")
        if not factors:
            return 3.0
        # Trace is cyclic. This is an exact key across all named objects.
        key = min(factors[i:] + factors[:i] for i in range(len(factors)))
        if key not in cache:
            arr = matrices[key[0]]
            for factor in key[1:]:
                arr = arr @ matrices[factor]
            cache[key] = np.trace(arr, axis1=-2, axis2=-1)
        return cache[key]

    def part(z, p):
        return np.real(z) if p == "re" else np.imag(z) if p == "im" else z

    results = {}
    for slot, columns in _catalog().items():
        values = np.empty((size, len(columns)))
        for j, col in enumerate(columns):
            if col.summed or col.weight:
                raise ValueError("Energy or an unresolved band sum entered the geometric channel")
            total = 0j
            for coefficient, factors in col.terms:
                value = coefficient
                for projection, expression in factors:
                    value = value * part(sum(a*trace(w) for a, w in expression), projection)
                total = total + value
            values[:, j] = part(total, col.part)
        results[slot] = ([col.display() for col in columns], values)
    return results
