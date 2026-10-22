"""Render the frozen fitted F^(n) formulas (pruned) into results/formulas.md, with nearest p/q (q <= 48 and q <= 4000).

python formulas.py   (from this folder; reads results/fit_n0..4.json)
Notation: dx_epsC = d_x eps^C, dxdy_Delta = d_x d_y Delta, Delta = eps^C - eps^V; a term 'E1*E2 × B' is the energy factors times the geometric block B.
"""
import json
from fractions import Fraction
from common import HERE

lines = ['# Fitted F^(n) along q || x (pruned frozen predictors)', '',
         'Source: `studies/phu/intraband/fit.py` → `results/fit_n<n>.json`. Each term: coefficient (full precision), '
         'nearest p/q with q ≤ 48 and its deviation. The stored coefficients are never rounded.', '']
summary = []
for n in range(5):
    r = json.loads((HERE/'results'/f'fit_n{n}.json').read_text())
    for target, entry in r['fits'].items():
        if entry.get('identically_zero'):
            lines += [f'## {target}', '', f"Identically zero (max |label| / max |F| = {entry['max_abs_over_component']:.1e}).", '']
            summary.append((target, 0, 0., 'zero', 0.))
            continue
        if not target.endswith('|main'):
            continue
        name = target.split('|')[0]
        sel = entry['pruned']['selected']
        devs = [abs(t['nearest']['deviation']) for t in sel['terms'].values()]
        big = []
        lines += [f'## {name}  ({len(sel["terms"])} terms; method {entry.get("method", "discover_formula")}; validation {sel["validation"]:.1e})', '',
                  '| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |', '|---|---|---|---|---|---|']
        for term, t in sel['terms'].items():
            p, q = t['nearest']['p'], t['nearest']['q']
            c = float(t['coefficient'])
            f = Fraction(c).limit_denominator(4000)
            big.append(abs(c-float(f)))
            lines.append(f"| {term.replace(' | ', ' × ')} | {t['coefficient']} | {p if q == 1 else f'{p}/{q}'} | {t['nearest']['deviation']:.1e} | "
                         f"{f.numerator if f.denominator == 1 else f'{f.numerator}/{f.denominator}'} | {c-float(f):.1e} |")
        lines.append('')
        summary.append((name, len(devs), max(devs), entry.get("method", "discover_formula"), max(big)))
(HERE/'results'/'formulas.md').write_text('\n'.join(lines)+'\n', encoding='utf-8')
for row in summary:
    print(f'{row[0]:9s} terms {row[1]:3d} max dev q<=48 {row[2]:.1e} q<=4000 {row[4]:.1e} {row[3]}')
