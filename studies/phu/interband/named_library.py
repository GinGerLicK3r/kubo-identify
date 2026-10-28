"""Phase 3b Task H: the named-form library (band_library with split torsion), preference order, variants, extras.

Columns: band_library.generate(order, h_inserted=True, w2=True, split_torsion=True); Re[Torsion] enters as its totally
antisymmetric part (AReTorsion, a named column, user 2026-10-28) and the rest (ReTorsionRest). Deduplicated on
3D n = 5 (PHU_F3, every pair and letter assignment, grid N = 3): identically zero columns and columns equal up to sign
to an earlier one are dropped.

Preference order for the basis (addendum M4; within a category: orientation-safe first, then fewer energy factors,
then w1 before w2, then generation order):
  0 energy factors alone;  1 single-state forms of nu, gamma;  2 g, Omega and derivatives of (nu, gamma);
  3 Xi, Torsion (rest, antisymmetric part, Im), T of (nu, gamma);  4 triples (third-band sums with energy weights);
  5 other third-band sums (forms of (nu, mu), (gamma, mu), mu; energy factors of mu);  6 H-inserted words.
Variants: inv (main; no H-inserted words, no w2 triples), inv_w2, inv_H, all; each also without the AReTorsion
columns ('noA') to test whether a label needs them.
Band-summed extras (sum over occupied bands, or occupied pairs nu < nu'): single-state forms and two-state forms of
order 2 + (order of q), unit energy factor; for the unrestricted library also the same over unoccupied bands/pairs.
"""
from dataclasses import dataclass
import itertools
import numpy as np
from qgeom.geometry import band_library as bl
from qgeom.geometry import multistate_invariants as mi

CATEGORY_NAMES = ['energy factors alone', 'single-state forms', 'g, Omega and derivatives', 'Xi, Torsion, T',
                  'triples', 'other third-band sums', 'H-inserted words']
TWO_INV3 = {'ReXi', 'ImXi', 'ReTorsionRest', 'AReTorsion', 'ImTorsion', 'T'}


def full_columns(order):
    return bl.generate(order, h_inserted=True, w2=True, split_torsion=True)


def category(c):
    if c.form is None:
        return 5 if c.summed else 0
    kind, name, fb, _ = c.form
    if kind == 'hins':
        return 6
    if kind == 'triple':
        return 4
    if c.summed:
        return 5
    if kind == 'single':
        return 1
    return 2 if name in ('g', 'Omega', 'dg', 'dOmega') else 3


def orientation_unsafe(c):
    return bool(c.form and ((c.form[0] == 'two' and set(c.form[2]) == {'g', 'm'}) or
                            (c.form[0] == 'single' and c.form[2] == ('m',))))


def preference_key(i, c):
    return (category(c), orientation_unsafe(c), len(c.energy), c.weight == 'w2', i)


def has_A(c):
    return bool(c.form and c.form[1] == 'AReTorsion')


def in_variant(c, variant):
    base = variant.replace('_noA', '')
    hins = bool(c.form and c.form[0] == 'hins')
    ok = dict(inv=not hins and c.weight != 'w2', inv_w2=not hins, inv_H=c.weight != 'w2', all=True)[base]
    return ok and not (variant.endswith('_noA') and has_A(c))


@dataclass
class Extra:
    name: str
    scope: str        # 'occ' or 'unocc'
    kind: str         # 'single' or 'two'
    form: str
    perm: tuple

    @property
    def is_A(self):
        return self.form == 'AReTorsion'


def extras(order, unrestricted=False):
    r = 2+order
    if order == 0:
        singles, twos = ('g', 'Omega'), ('g', 'Omega')
    else:
        singles = ('dg', 'dOmega', 'ReQ3', 'ImQ3')
        twos = ('dg', 'dOmega', 'ReXi', 'ImXi', 'ReTorsionRest', 'AReTorsion', 'ImTorsion', 'T')
    letters = bl.LETTERS[order]
    out = []
    for scope in (('occ', 'unocc') if unrestricted else ('occ',)):
        sym = 'ν' if scope == 'occ' else 'γ'
        for perm in itertools.permutations(range(r)):
            s = ''.join(letters[p] for p in perm)
            for f in singles:
                out.append(Extra(f'Σ_{{{sym}∈{scope}}} {f}^{sym}_{s}', scope, 'single', f, perm))
            for f in twos:
                out.append(Extra(f'Σ_{{{sym}<{sym}′∈{scope}}} {f}^{sym}{sym}′_{s}', scope, 'two', f, perm))
    return out


def extra_value(ctx, e, occ, axes, order):
    n = ctx['bands']
    bands = list(occ) if e.scope == 'occ' else [b for b in range(n) if b not in occ]
    groups = [(b,) for b in bands] if e.kind == 'single' else list(itertools.combinations(bands, 2))
    sign = -1 if order == 0 else 1
    sw = (axes[1], axes[0])+tuple(axes[2:])
    total = np.zeros(ctx['energies'].shape[:-1])
    for g in groups:
        for ax, s in ((tuple(axes), 1), (sw, sign)):
            idx = tuple(ax[p] for p in e.perm)
            total = total+s*mi.evaluate(ctx, bl._form_expr(e.kind, e.form, g, idx)).real
    return .5*total
