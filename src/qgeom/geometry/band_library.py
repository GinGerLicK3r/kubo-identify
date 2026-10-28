"""Band-labelled named-form library for the pair-resolved interband labels (Phase 3b, addendum M5; Appendix R).

Symbolic band labels: 'n' (nu), 'g' (gamma) and 'm' (mu, a third band summed over mu not in {nu, gamma} with
one coefficient shared by every third band). A column is

    [sum over mu not in {nu, gamma}] (third-band weight) x (energy factor) x (geometric form),

with free index letters exactly the target's ({i, j} at order q^0, {i, j, h} at order q^1), each used once, no
other contraction and no Levi-Civita symbol. Rules (Appendix R, H):
- energy factors: products of velocities v^b_x = d_x eps^b, accelerations d_x d_y eps^b and third derivatives of
  eps^b (b in n, g, and m inside a third-band sum), times 1/(eps^g - eps^n) per factor, so that every column has
  energy degree zero; at most 3 powers of 1/(eps^g - eps^n); third-band weights 1 or
  w1 = (eps^m - eps^n)/(eps^g - eps^n) (family 'w2' = (eps^g - eps^m)/(eps^g - eps^n) only on request);
- total momentum-derivative count 2 + (order of q), counting derivatives on energies and on projectors;
- forms (conventions v10): two-state g, Omega and their derivatives, Re[Xi], Im[Xi], Re[Torsion], Im[Torsion], T of the
  pairs (n, g), (n, m), (g, m) (one band order per pair: band exchange gives the other); single-state g, Omega,
  Re[Q3], Im[Q3] and derivatives of n, g, m; three-state Re and Im of the triple Tr[e^{ng}_x e^{gm}_y e^{mn}_z],
  only with weight w1 (or w2 on request), never with unit weight (its unit-weight sum is the second word of C,
  not an invariant; unit-weight third-band content enters through the torsion);
- H-inserted words (option 'h_inserted'; not invariants): Re, Im of Tr[P^g d_xP^n P^n d_yH d_zP^g P^g],
  Tr[P^g d_xP^n d_yH d_zP^g] (and n <-> g) and the velocity-dressed torsion, divided by eps^g - eps^n.
Every column is (anti)symmetrized in ij like the target (antisymmetric at order q^0, symmetric at order q^1).
Columns are deduplicated numerically by the caller (identical or opposite columns on random data).
"""
from dataclasses import dataclass, field
import itertools
import numpy as np
from . import multistate_invariants as mi

LETTERS = {0: ('i', 'j'), 1: ('i', 'j', 'h')}
TWO_RANK = dict(g=2, Omega=2, dg=3, dOmega=3, ReXi=3, ImXi=3, ReTorsion=3, ImTorsion=3, T=3)
# split_torsion=True (user, 2026-10-28): Re[Torsion] = AReTorsion (totally antisymmetric part, a named column, zero in
# 2D) + ReTorsionRest (the rest); the span is unchanged.
TWO_RANK_SPLIT = dict(g=2, Omega=2, dg=3, dOmega=3, ReXi=3, ImXi=3, ReTorsionRest=3, AReTorsion=3, ImTorsion=3, T=3)
SINGLE_RANK = dict(g=2, Omega=2, dg=3, dOmega=3, ReQ3=3, ImQ3=3)
PAIRS = (('n', 'g'), ('n', 'm'), ('g', 'm'))
SYMBOL = dict(n='ν', g='γ', m='μ')


@dataclass
class Column:
    name: str
    energy: tuple              # ((band, axes-slots), ...) energy atoms: d^slots eps^band, len(slots) >= 1
    form: tuple                # (kind, name, bands, slots) or None
    weight: str = None         # None, 'w1', 'w2', 'unit' (third-band sum)
    meta: dict = field(default_factory=dict)

    @property
    def summed(self):
        return self.weight is not None


def _form_expr(kind, name, bands, idx):
    if kind == 'two':
        a, b = bands
        if name in ('g', 'Omega'):
            return mi.two_state(name+'_ab', a, b, idx)
        if name in ('dg', 'dOmega'):
            return mi.derivative(mi.two_state(name[1:]+'_ab', a, b, idx[1:]), (idx[0],))
        if name == 'AReTorsion':
            return mi.re(mi.two_state('Torsion_A_ab', a, b, idx))
        if name == 'ReTorsionRest':
            return mi.add(mi.re(mi.two_state('Torsion_ab', a, b, idx)), mi.scale(mi.re(mi.two_state('Torsion_A_ab', a, b, idx)), -1))
        base = dict(ReXi='Xi_ab', ImXi='Xi_ab', ReTorsion='Torsion_ab', ImTorsion='Torsion_ab', T='T_ab')[name]
        e = mi.two_state(base, a, b, idx)
        return mi.im(e) if name.startswith('Im') else mi.re(e)
    if kind == 'single':
        (a,) = bands
        if name in ('g', 'Omega'):
            return mi.single(name, a, idx)
        if name in ('dg', 'dOmega'):
            return mi.derivative(mi.single(name[1:], a, idx[1:]), (idx[0],))
        e = mi.single('Q3', a, idx)
        return mi.im(e) if name == 'ImQ3' else mi.re(e)
    if kind == 'triple':
        e = mi.three_state('triple', *bands, idx)
        return mi.im(e) if name == 'Imtriple' else mi.re(e)
    if kind == 'hins':
        a, b = bands
        base, part = name[2:], name[:2]
        e = mi.h_inserted(base, a, b, idx)
        return mi.im(e) if part == 'Im' else mi.re(e)
    raise KeyError(kind)


def form_rank(kind, name):
    return dict(two=TWO_RANK_SPLIT, single=SINGLE_RANK).get(kind, {}).get(name, 3)


def energy_atom_sets(m, bands):
    """Multisets of energy atoms (band, derivative order) with total derivative count m."""
    atoms = [(b, o) for b in bands for o in (1, 2, 3)]
    out = []
    for size in range(0, m+1):
        for combo in itertools.combinations_with_replacement(atoms, size):
            if sum(o for _, o in combo) == m:
                out.append(combo)
    return out


def generate(order, third_band=True, h_inserted=False, w2=False, energy_only=True, split_torsion=False):
    """All columns of the named library at order q^order (before placement deduplication)."""
    letters = LETTERS[order]
    total = 2+order
    cols = []
    forms = [(None, None, (), 0)]
    for name, r in (TWO_RANK_SPLIT if split_torsion else TWO_RANK).items():
        for pr in PAIRS:
            forms.append(('two', name, pr, r))
    for name, r in SINGLE_RANK.items():
        for b in ('n', 'g', 'm'):
            forms.append(('single', name, (b,), r))
    for name in ('Retriple', 'Imtriple'):
        forms.append(('triple', name, ('n', 'g', 'm'), 3))
        forms.append(('triple', name, ('n', 'm', 'g'), 3))
    if h_inserted:
        for name in ('vel_word_P', 'vel_word'):
            for pr in (('n', 'g'), ('g', 'n')):
                for part in ('Re', 'Im'):
                    forms.append(('hins', part+name, pr, 3))
        for part in ('Re', 'Im'):
            forms.append(('hins', part+'vel_torsion', ('n', 'g'), 3))
    for kind, name, fb, r in forms:
        m = total-r
        if m < 0 or (kind is None and not energy_only):
            continue
        if kind == 'hins':
            m = total-r      # the H insertion carries one derivative and one energy: divide by eps^g - eps^n
        uses_m = 'm' in fb
        if uses_m and not third_band:
            continue
        ebands = ('n', 'g', 'm') if third_band else ('n', 'g')
        for atoms in energy_atom_sets(m, ebands):
            col_m = uses_m or any(b == 'm' for b, _ in atoms)
            if len(atoms)+(1 if kind == 'hins' else 0) > 3:
                continue
            weights = [None]
            if col_m:
                weights = ['w1'] if kind == 'triple' else ['unit', 'w1']
                if w2 and kind == 'triple':
                    weights.append('w2')
            slots_needed = sum(o for _, o in atoms)+r
            assert slots_needed == total
            for perm in set(itertools.permutations(range(total))):
                pos, eslots = 0, []
                for b, o in atoms:
                    eslots.append((b, tuple(sorted(perm[pos:pos+o]))))
                    pos += o
                fslots = tuple(perm[pos:])
                for w in weights:
                    if len(atoms)+(kind == 'hins')+(w in ('w1', 'w2')) > 3:
                        continue
                    cols.append(Column('', tuple(eslots), (kind, name, fb, fslots) if kind else None, w,
                                       dict(content=content(kind, fb, atoms), invariant=kind != 'hins')))
    for c in cols:
        c.name = render(c, letters)
    return cols


def content(kind, fb, atoms):
    labels = set(fb) | {b for b, _ in atoms}
    return {1: 'single', 2: 'two', 3: 'three'}[max(len(labels), 1)] if kind != 'triple' else 'three'


def render(c, letters):
    """Readable name in the notation of Appendix N (energy factors first, explicit third-band sum)."""
    sym = lambda b: SYMBOL[b]
    idx = lambda slots: ''.join(letters[s] for s in slots)
    parts = []
    for b, slots in c.energy:
        o = len(slots)
        parts.append(f'v^{sym(b)}_{idx(slots)}' if o == 1 else f'∂_{idx(slots[:-1])}v^{sym(b)}_{idx(slots[-1:])}')
    n_den = len(c.energy)+(1 if c.form and c.form[0] == 'hins' else 0)
    if c.weight == 'w1':
        parts.insert(0, '(ε^μ − ε^ν)')
        n_den += 1
    if c.weight == 'w2':
        parts.insert(0, '(ε^γ − ε^μ)')
        n_den += 1
    if c.form:
        kind, name, fb, slots = c.form
        b = ''.join(sym(x) for x in fb)
        s = idx(slots)
        if kind == 'two' or kind == 'single':
            if name.startswith('d'):
                parts.append(f'∂_{s[0]}{name[1:]}^{b}_{s[1:]}')
            elif name == 'AReTorsion':
                parts.append(f'(1/6) Σ_(xyz) sgn Re[𝒯^{b}_x,yz] over ({s})')
            elif name == 'ReTorsionRest':
                parts.append(f'(Re[𝒯^{b}_{s[0]},{s[1:]}] − its totally antisymmetric part)')
            elif name in ('ReXi', 'ImXi', 'ReTorsion', 'ImTorsion', 'ReQ3', 'ImQ3'):
                base = dict(ReXi='Ξ', ImXi='Ξ', ReTorsion='𝒯', ImTorsion='𝒯', ReQ3='Q', ImQ3='Q')[name]
                parts.append(f'{name[:2]}[{base}^{b}_{s[0]},{s[1:]}]')
            elif name == 'T':
                parts.append(f'T^{b}_{s}')
            else:
                parts.append(f'{name}^{b}_{s}')
        elif kind == 'triple':
            x, y, z = s
            parts.append(f'{name[:2]}[Tr[e^{sym(fb[0])}{sym(fb[1])}_{x} e^{sym(fb[1])}{sym(fb[2])}_{y} e^{sym(fb[2])}{sym(fb[0])}_{z}]]')
        else:
            parts.append(f'{name[:2]}[{name[2:]}^{b}_{s}]')
    body = ' '.join(parts) if parts else '1'
    if n_den:
        body += f' / (ε^γ − ε^ν)' + (f'^{n_den}' if n_den > 1 else '')
    return ('Σ_{μ≠ν,γ} ' if c.summed else '')+body


def _energy_value(ctx, bmap, atoms, axes):
    v = 1.
    for b, slots in atoms:
        v = v*ctx['eps'][bmap[b]][tuple(sorted(axes[s] for s in slots))]
    return v


def _single_value(ctx, c, bmap, axes):
    eps = ctx['eps']
    delta = eps[bmap['g']][()]-eps[bmap['n']][()]
    n_den = len(c.energy)+(1 if c.form and c.form[0] == 'hins' else 0)
    v = _energy_value(ctx, bmap, c.energy, axes)
    if c.form:
        kind, name, fb, slots = c.form
        v = v*mi.evaluate(ctx, _form_expr(kind, name, tuple(bmap[b] for b in fb), tuple(axes[s] for s in slots))).real
    if c.weight == 'w1':
        v = v*(eps[bmap['m']][()]-eps[bmap['n']][()])
        n_den += 1
    elif c.weight == 'w2':
        v = v*(eps[bmap['g']][()]-eps[bmap['m']][()])
        n_den += 1
    return v/delta**n_den


def value(ctx, c, nu, gamma, axes, order):
    """Column value at every point for the pair (nu, gamma) and letter axes, (anti)symmetrized in ij."""
    sign = -1 if order % 2 == 0 else 1
    swapped = (axes[1], axes[0])+tuple(axes[2:])
    total = 0
    for ax, s in ((tuple(axes), 1), (swapped, sign)):
        if c.summed:
            for mu in range(ctx['bands']):
                if mu in (nu, gamma):
                    continue
                total = total+s*_single_value(ctx, c, dict(n=nu, g=gamma, m=mu), ax)
        else:
            total = total+s*_single_value(ctx, c, dict(n=nu, g=gamma), ax)
    return .5*total*np.ones(ctx['energies'].shape[:-1])
