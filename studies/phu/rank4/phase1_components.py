"""Are the eight Phase 1 Lambda_tilde relations the 2D components of identity I4? (exact bookkeeping)

python phase1_components.py   (from this folder; writes results/phase1_components.json)

Expands the right side of I4 for each 2D component (a, ijk sorted) using only
T symmetric, Omega antisymmetric (Omega_xx = Omega_yy = 0, Omega_yx = -Omega_xy) and g
symmetric, and compares the exact rational coefficients with the relations found
numerically in Phase 1 (studies/phu/q2_hall/results/identity_scan.json, two-band fit).
"""
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
AX = 'xy'


def omega(a, k):
    """Omega_ak as (sign, name) or None."""
    if a == k:
        return None
    return (1, 'Omega_xy') if (a, k) == (0, 1) else (-1, 'Omega_xy')


def add(terms, name, c):
    terms[name] = terms.get(name, Fraction(0))+c


def i4(a, i, j, k):
    t = {}
    dT = lambda h, x, y, z: f"d{AX[h]}_T_{''.join(AX[q] for q in sorted((x, y, z)))}"
    add(t, dT(a, i, j, k), Fraction(1))
    for h, x, y, z in ((i, j, k, a), (j, k, i, a), (k, i, j, a)):
        add(t, dT(h, x, y, z), Fraction(-1))
    for p, q, r, s in ((i, j, a, k), (j, k, a, i), (k, i, a, j)):          # d_p d_q Omega_rs / 6
        o = omega(r, s)
        if o:
            add(t, ''.join(f'd{AX[x]}' for x in sorted((p, q)))+'_'+o[1], Fraction(o[0], 6))
    for p, q, r, s in ((i, j, a, k), (j, k, a, i), (k, i, a, j)):          # -2 g_pq Omega_rs
        o = omega(r, s)
        if o:
            add(t, f"g_{''.join(AX[x] for x in sorted((p, q)))}*{o[1]}", Fraction(-2*o[0]))
    return {n: c for n, c in t.items() if c != 0}


def main():
    scan = json.loads((HERE.parent/'q2_hall'/'results'/'identity_scan.json').read_text())
    found = {}
    for content in scan.values():
        for rel in content['two_band']['relations']:
            if rel['dropped'].startswith('Lambda_tilde'):
                found[rel['dropped']] = {n: Fraction(r['p'], r['q']) for n, r in rel['rational'].items()}
    out = {}
    for a in range(2):
        for ijk in combinations_with_replacement(range(2), 3):
            name = f"Lambda_tilde_{AX[a]},{''.join(AX[x] for x in ijk)}"
            exact = i4(a, *ijk)
            row = dict(I4={n: str(c) for n, c in exact.items()})
            if name in found:
                row['phase1'] = {n: str(c) for n, c in found[name].items()}
                row['agree'] = exact == found[name]
            else:
                row['phase1'] = None
                row['note'] = 'kept as an independent library column in Phase 1 (not dropped), so no fitted relation'
            out[name] = row
            print(name, row.get('agree'), row['I4'])
    (HERE/'results').mkdir(exist_ok=True)
    (HERE/'results'/'phase1_components.json').write_text(json.dumps(out, indent=1, ensure_ascii=False)+'\n')


if __name__ == '__main__':
    main()
