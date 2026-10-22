"""Render the frozen C1-C4 predictors in index form (results/formulas.md).

python formulas.py   (from this folder; reads results/selection_freeze_C<n>.json and results/fit_C<n>.json)

A column with coefficient c contributes c x 1/2 (pattern(i, j) +- pattern(j, i)) to C_n_{ij,h...}q^h...
(+ for even n, - for odd n; dummy indices h, k, l, m contracted with q^h q^k q^l q^m). When the
pattern is already (anti)symmetric in ij the half-sum is the pattern itself. Odd orders are imaginary:
C_n = i x (sum of terms). Coefficients are shown as their nearest fractions (denominator <= 4000); the
fit records hold the full-precision values and deviations.
"""
from fractions import Fraction
from common import HERE, read
from qgeom.geometry.index_library import generate_index_library, _canon, _flat, _swap, IndexColumn

LETTERS = 'hklm'


def swapped(column):
    factors, labels = _flat(column.pattern)
    pattern, sign = _canon(factors, _swap(labels))
    return IndexColumn(pattern, column.parity), sign


def plain(column):
    """Readable pattern without the parity tag."""
    return column.name.split('  (')[0]


def term(c, column):
    """List of (fraction, readable monomial) for one fitted column."""
    other, sign = swapped(column)
    s = 1 if column.parity == 'sym' else -1
    if other.pattern == column.pattern:
        factor = Fraction(1, 2)*(1+s*sign)          # 1 if (anti)symmetric already
        return [(c*factor, plain(column))]
    return [(c/2, plain(column)), (c*s*sign/2, plain(other))]


def render(n):
    freeze = read(HERE/'results'/f'selection_freeze_C{n}.json')
    fit = read(HERE/'results'/f'fit_C{n}.json')
    pool = {c.code: c for c in generate_index_library(n)}
    pieces = []
    for t in fit['pruned']['terms']:
        pieces += term(Fraction(t['fraction']), pool[t['code']])
    q = ''.join(f'q^{x}' for x in LETTERS[:n])
    lines = [f'## C{n}', '', f"Frozen predictor: {len(fit['pruned']['terms'])} columns; validation max "
             f"{max(fit['pruned']['validation'].values()):.1e}; condition number {fit['pruned']['condition_number']:.1e}; "
             f"max fraction deviation {max(abs(t['deviation']) for t in fit['pruned']['terms']):.1e}.", '',
             f"C{n}_{{ij,{LETTERS[:n]}}} {q} = {'i ' if n % 2 else ''}{q} × [", '']
    for f, mono in pieces:
        sign = '−' if f < 0 else '+'
        lines.append(f'  {sign} {abs(f)} {mono}')
    lines += ['  ]', '', '| Column (as fitted, with its i↔j partner) | Coefficient | Fraction | Deviation |', '|---|---|---|---|']
    for t in fit['pruned']['terms']:
        lines.append(f"| {t['name']} | {t['coefficient']} | {t['fraction']} | {t['deviation']:.1e} |")
    return lines


def main():
    out = ['# Phase 2b: fitted centred coefficients C1–C4 in index form', '',
           'Source: `fit.py` → `results/fit_C<n>.json`, `results/selection_freeze_C<n>.json`; rendered by `formulas.py`.',
           'Free indices i, j; dummy indices h, k, l, m are contracted with q^h q^k q^l q^m (so only their symmetric part matters).',
           'Centred correlator: F^{VV}_ij[c − q/2, q] = v^V_i v^V_j + C1_{ij,h}q^h + C2_{ij,hk}q^hq^k + … .', '']
    for n in (1, 2, 3, 4):
        if (HERE/'results'/f'fit_C{n}.json').exists():
            out += render(n)+['']
    (HERE/'results'/'formulas.md').write_text('\n'.join(out)+'\n', encoding='utf-8')
    print('\n'.join(out))


if __name__ == '__main__':
    main()
