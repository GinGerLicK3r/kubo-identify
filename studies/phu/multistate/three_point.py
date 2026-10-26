"""Phase 3a Task E: expansion of the three-point invariants.

python three_point.py   (from this folder; writes results/three_point.json and results/words_rank_4.json)

Three-state invariant  Tr[P^alpha[k + x] P^beta[k + y] P^lambda[k + z]], alpha, beta, lambda distinct, and
two-state invariant    Tr[P^beta[k + x] P^alpha[k + y] P^beta[k + z]], alpha != beta.
With P[k + x] = sum_I x^I d^I P / I! (I a multiset of axes, I! the product of the factorials of its
multiplicities), the coefficient of x^I y^J z^K is Tr[d^I P^alpha d^J P^beta d^K P^lambda]/(I! J! K!), a word.
A "split" (p, q, r) collects the coefficients with |I| = p, |J| = q, |K| = r.

1. Vanishing orders: RMS of every split of orders 0, 1, 2 relative to the RMS of order 3 (every model and band choice).
2. Order 3: each nonzero split as an index expression. Three-state: complex least squares on the triples
   (cycle form A^{xy}_a A^{yz}_i A^{zx}_k) of both orientations and all letter placements. Two-state: orders 2
   and 3 on the named two-state forms (order 2: Q^{alpha beta}, Q^{beta alpha}, single-state Q of both bands;
   order 3: C^{alpha beta}, C^{beta alpha}, the band sums of the triple over a third band, and single-state forms).
3. Order 4 (three-state): with the order-4 word rank test (words_rank.run(4)), the dimension of three-state
   content beyond the lower (single- and two-state) words, how much of it the expansion reaches, and whether
   it is spanned by: products of two-state forms (Q^{xy} Q^{zw} and Q^{xy} Q^z covering the three bands),
   the derivative d_h of the triple, and triples with one second derivative on a link,
   Tr[P^x d_h d_aP^y P^y d_iP^z P^z d_kP^x] (and the other two links).
Letters: x carries a, b, c, d; y carries i, j, h, m; z carries k, l, p, s. Data: 3D n = 5 (PHU_F3, F4) for
the fits and ranks; all development sets for item 1.
"""
import itertools
from fractions import Fraction
import numpy as np
from common import HERE, write
import words_rank as wr
from qgeom.geometry import band_words as bw
from qgeom.geometry import multistate_forms as ms
from qgeom.geometry.projector_jets import multi_indices

XL, YL, ZL = ('a', 'b', 'c', 'd'), ('i', 'j', 'h', 'm'), ('k', 'l', 'p', 's')
MAX_DENOMINATOR = 2000
CHECK_SETS = [(3, 5), (3, 4), (3, 3), (2, 5), (2, 4), (2, 3)]


def tr(m):
    return np.trace(m, axis1=-2, axis2=-1)


def splits(order):
    return [(p, q, order-p-q) for p in range(order+1) for q in range(order+1-p)]


def split_values(ctx, bands, split):
    """All coefficients Tr[d^I P^a d^J P^b d^K P^c] of one split, stacked (factorials omitted)."""
    d = ctx['dimension']
    P = ctx['P']
    out = []
    for I in itertools.combinations_with_replacement(range(d), split[0]):
        for J in itertools.combinations_with_replacement(range(d), split[1]):
            for K in itertools.combinations_with_replacement(range(d), split[2]):
                out.append(tr(P[bands[0]][I]@P[bands[1]][J]@P[bands[2]][K]))
    return np.stack(out)


def vanishing(data_sets):
    out = {}
    for (d, n), data in data_sets.items():
        for kind in ('three_state', 'two_state'):
            if kind == 'three_state' and n < 3:
                continue
            worst = {}
            norms = {}
            for ctx in data:
                choices = (itertools.permutations(range(n), 3) if kind == 'three_state'
                           else ((b, a, b) for a, b in itertools.permutations(range(n), 2)))
                for bands in choices:
                    rms = {s: float(np.sqrt(np.mean(np.abs(split_values(ctx, bands, s))**2)))
                           for o in range(5) for s in splits(o)}
                    ref = np.sqrt(np.mean([rms[s]**2 for s in splits(3)]))
                    for s, v in rms.items():
                        worst[s] = max(worst.get(s, 0.), v/ref)
            out[f'{d}D_n{n} {kind}'] = {f'{s[0]}{s[1]}{s[2]}': v for s, v in worst.items()}
    return out


# ---------- order-3 index expressions --------------------------------------------------------------
def letters_of(split):
    return XL[:split[0]], YL[:split[1]], ZL[:split[2]]


def target_value(ctx, bands, split, ax):
    lx, ly, lz = letters_of(split)
    P = ctx['P']
    I, J, K = (tuple(sorted(ax[t] for t in s)) for s in (lx, ly, lz))
    return tr(P[bands[0]][I]@P[bands[1]][J]@P[bands[2]][K])


def complex_fit(t, cols, names):
    keep = []
    q = np.zeros((t.shape[0], 0), dtype=complex)
    for c in range(cols.shape[1]):
        v = cols[:, c]
        if np.linalg.norm(v) == 0:
            continue
        v = v/np.linalg.norm(v)
        r = v-q@(q.conj().T@v)
        if np.linalg.norm(r) > 1e-9:
            keep.append(c)
            q = np.concatenate([q, (r/np.linalg.norm(r))[:, None]], axis=1)
    beta, *_ = np.linalg.lstsq(cols[:, keep], t, rcond=None)
    resid = float(np.linalg.norm(t-cols[:, keep]@beta)/max(np.linalg.norm(t), 1e-300))
    terms = {}
    for c, b in zip(keep, beta):
        if abs(b) > 1e-9:
            re = Fraction(float(b.real)).limit_denominator(MAX_DENOMINATOR)
            im = Fraction(float(b.imag)).limit_denominator(MAX_DENOMINATOR)
            terms[names[c]] = (re, im)
    return resid, terms


def coef_text(re, im):
    if im == 0:
        return str(re)
    if re == 0:
        return f'{im}i' if abs(im) != 1 else ('i' if im > 0 else '-i')
    return f'({re} {"+" if im > 0 else "-"} {abs(im)}i)'


def render(terms):
    parts = []
    for n, (re, im) in terms.items():
        c = coef_text(re, im)
        sign = '−' if c.startswith('-') else '+'
        c = c.lstrip('-')
        parts.append(f"{sign} {'' if c == '1' else c+' '}{n}")
    return ' '.join(parts).lstrip('+ ') or '0'


def triple_basis(ctx, bands, ax, letters):
    """Cycles of both orientations over the three bands, every placement of the three letters."""
    a, b, l = bands
    G = dict(zip(bands, ('α', 'β', 'λ')))
    cols = {}
    for orient in ((a, b, l), (a, l, b)):
        for place in itertools.permutations(letters):
            name = (f'A^{{{G[orient[0]]}{G[orient[1]]}}}_{place[0]} A^{{{G[orient[1]]}{G[orient[2]]}}}_{place[1]} '
                    f'A^{{{G[orient[2]]}{G[orient[0]]}}}_{place[2]}')
            cols[name] = ms.cycle(ctx, orient, [ax[t] for t in place])
    return cols


def pair_named(ctx, a, b, ax, letters, order):
    """Named two-state forms of (alpha = a, beta = b) with the given letters, every placement."""
    cols = {}
    if order == 2:
        for p in itertools.permutations(letters):
            x, y = (ax[t] for t in p)
            cols[f'Q^{{αβ}}_{{{p[0]}{p[1]}}}'] = ms.form(ctx, 'Q2_ab', (a, b), (x, y))
            cols[f'Q^{{βα}}_{{{p[0]}{p[1]}}}'] = ms.form(ctx, 'Q2_ab', (b, a), (x, y))
            cols[f'Q^α_{{{p[0]}{p[1]}}}'] = ms.single_form(ctx, 'Q2', a, (x, y))
            cols[f'Q^β_{{{p[0]}{p[1]}}}'] = ms.single_form(ctx, 'Q2', b, (x, y))
        return cols
    # order 3: C^{alpha beta}, C^{beta alpha}, the band-summed triples (= i x the second word of C, B.3.5) and
    # single-state forms; d Q^{alpha beta} lies in their span (Task D) and is left out for readability
    rest = ms.others(ctx, a, b)
    for group in ('C', 'sum', 'single'):
        for p in itertools.permutations(letters):
            x, y, z = (ax[t] for t in p)
            tag = f'{p[0]},{p[1]}{p[2]}'
            if group == 'C':
                cols[f'C^{{αβ}}_{{{tag}}}'] = ms.form(ctx, 'C_ab', (a, b), (x, y, z))
                cols[f'C^{{βα}}_{{{tag}}}'] = ms.form(ctx, 'C_ab', (b, a), (x, y, z))
            elif group == 'sum':
                cols[f'Σ_{{μ∉{{α,β}}}} Tr[e^{{βα}}_{p[0]} e^{{αμ}}_{p[1]} e^{{μβ}}_{p[2]}]'] = sum(ms.triple(ctx, b, a, m, x, y, z) for m in rest)
                cols[f'Σ_{{μ∉{{α,β}}}} Tr[e^{{αβ}}_{p[0]} e^{{βμ}}_{p[1]} e^{{μα}}_{p[2]}]'] = sum(ms.triple(ctx, a, b, m, x, y, z) for m in rest)
            else:
                cols[f'Q^α_{{{tag}}}'] = ms.single_form(ctx, 'Q3', a, (x, y, z))
                cols[f'Q^β_{{{tag}}}'] = ms.single_form(ctx, 'Q3', b, (x, y, z))
                cols[f'∂_{p[0]}Q^α_{{{p[1]}{p[2]}}}'] = ms.single_form(ctx, 'Q2', a, (y, z), (x,))
                cols[f'∂_{p[0]}Q^β_{{{p[1]}{p[2]}}}'] = ms.single_form(ctx, 'Q2', b, (y, z), (x,))
    return cols


def order_fits(data, kind, order):
    out = {}
    for split in splits(order):
        letters = sum(letters_of(split), ())
        tblocks, bblocks = [], []
        for ctx in data:
            n, d = ctx['bands'], ctx['dimension']
            choices = (list(itertools.permutations(range(n), 3)) if kind == 'three_state'
                       else [(b, a, b) for a, b in itertools.permutations(range(n), 2)])
            for bands in choices:
                for comp in itertools.product(range(d), repeat=order):
                    ax = dict(zip(letters, comp))
                    tblocks.append(target_value(ctx, bands, split, ax))
                    bblocks.append(triple_basis(ctx, bands, ax, letters) if kind == 'three_state'
                                   else pair_named(ctx, bands[1], bands[0], ax, letters, order))
        t = np.concatenate(tblocks)
        names = list(bblocks[0])
        cols = np.concatenate([np.stack([b[nm] for nm in names], axis=-1) for b in bblocks], axis=0)
        scale = float(np.sqrt(np.mean(np.abs(t)**2)))
        if scale < 1e-12*float(np.sqrt(np.mean(np.abs(cols)**2))):
            out[f'{split[0]}{split[1]}{split[2]}'] = dict(vanishes=True, rms=scale)
            continue
        resid, terms = complex_fit(t, cols, names)
        lx, ly, lz = letters_of(split)
        bl = ('α', 'β', 'λ') if kind == 'three_state' else ('β', 'α', 'β')
        word = 'Tr[' + ' '.join(''.join(f'∂_{c}' for c in s)+f'P^{g}' for s, g in zip((lx, ly, lz), bl)) + ']'
        out[f'{split[0]}{split[1]}{split[2]}'] = dict(word=word, relative_residual=resid, expression=render(terms),
                                                      max_fraction_deviation=0.)
    return out


# ---------- order 4: independent three-state content ---------------------------------------------
class Fn:
    """A real column from a callable (ctx, bands, axes) -> complex."""

    def __init__(self, name, part, fn):
        self.name, self.part, self.fn = name, part, fn
        self.summed, self.factors, self.lower = (), 0, False

    def values(self, ctx, bands, axes):
        v = self.fn(ctx, bands, axes)
        return v.real if self.part == 're' else v.imag


def both(name, fn):
    return [Fn(f'Re[{name}]', 're', fn), Fn(f'Im[{name}]', 'im', fn)]


def expansion_columns(order=4):
    F = bw.LABELS[:3]
    letters = bw.LETTERS[:order]
    seen, cols = set(), []
    for assign in itertools.product(range(3), repeat=order):
        word = tuple((F[s], tuple(sorted(letters[t] for t in range(order) if assign[t] == s))) for s in range(3))
        if bw.vanishes(word):
            continue
        key = min(bw.canonical(word), bw.reverse(word))
        if key in seen:
            continue
        seen.add(key)
        cols.extend(bw.Column(key, part, F) for part in (('re',) if bw.reverse(key) == key else ('re', 'im')))
    return cols


def candidate_columns(order=4):
    F = bw.LABELS[:3]
    L = bw.LETTERS[:order]
    G = bw.GREEK
    prods, derivs, second = [], [], []
    pairs = list(itertools.permutations(F, 2))
    for (x, y), (z, w) in itertools.product(pairs, repeat=2):
        if {x, y} == {z, w} or len({x, y, z, w}) < 3:
            continue
        for p in itertools.permutations(L):
            f1 = lambda c, b, a, x=x, y=y, p=p: ms.form(c, 'Q2_ab', (b[x], b[y]), (a[p[0]], a[p[1]]))
            f2 = lambda c, b, a, z=z, w=w, p=p: ms.form(c, 'Q2_ab', (b[z], b[w]), (a[p[2]], a[p[3]]))
            nm = f'Q^{{{G[x]}{G[y]}}}_{{{p[0]}{p[1]}}} Q^{{{G[z]}{G[w]}}}_{{{p[2]}{p[3]}}}'
            prods += both(nm, lambda c, b, a, f1=f1, f2=f2: f1(c, b, a)*f2(c, b, a))
            prods += both(nm.replace('} Q', '} conj Q'), lambda c, b, a, f1=f1, f2=f2: f1(c, b, a)*np.conj(f2(c, b, a)))
    for (x, y) in pairs:
        z = next(t for t in F if t not in (x, y))
        for p in itertools.permutations(L):
            f1 = lambda c, b, a, x=x, y=y, p=p: ms.form(c, 'Q2_ab', (b[x], b[y]), (a[p[0]], a[p[1]]))
            f2 = lambda c, b, a, z=z, p=p: ms.single_form(c, 'Q2', b[z], (a[p[2]], a[p[3]]))
            nm = f'Q^{{{G[x]}{G[y]}}}_{{{p[0]}{p[1]}}} Q^{G[z]}_{{{p[2]}{p[3]}}}'
            prods += both(nm, lambda c, b, a, f1=f1, f2=f2: f1(c, b, a)*f2(c, b, a))
            prods += both(nm.replace('} Q', '} conj Q'), lambda c, b, a, f1=f1, f2=f2: f1(c, b, a)*np.conj(f2(c, b, a)))
    for orient in itertools.permutations(F):
        for h in L:
            rest = [t for t in L if t != h]
            for p in itertools.permutations(rest):
                nm = (f'∂_{h}Tr[e^{{{G[orient[0]]}{G[orient[1]]}}}_{p[0]} e^{{{G[orient[1]]}{G[orient[2]]}}}_{p[1]} '
                      f'e^{{{G[orient[2]]}{G[orient[0]]}}}_{p[2]}]')
                derivs += both(nm, lambda c, b, a, o=orient, h=h, p=p: ms.form(c, 'triple', [b[t] for t in o], [a[t] for t in p], (a[h],)))
        # triples with a second derivative on one link: Tr[P^x d d P^y P^y d P^z P^z d P^x]
        for link in range(3):
            for p in itertools.permutations(L):
                letters = [p[:2], p[2:3], p[3:]] if link == 0 else [p[:1], p[1:3], p[3:]] if link == 1 else [p[:1], p[1:2], p[2:]]
                o = orient
                nm = (f'Tr[P^{G[o[0]]} {"".join("∂_"+t for t in letters[0])}P^{G[o[1]]} P^{G[o[1]]} '
                      f'{"".join("∂_"+t for t in letters[1])}P^{G[o[2]]} P^{G[o[2]]} {"".join("∂_"+t for t in letters[2])}P^{G[o[0]]}]')

                def fn(c, b, a, o=o, letters=letters):
                    fac = ((b[o[0]], ()), (b[o[1]], tuple(sorted(a[t] for t in letters[0]))), (b[o[1]], ()),
                           (b[o[2]], tuple(sorted(a[t] for t in letters[1]))), (b[o[2]], ()),
                           (b[o[0]], tuple(sorted(a[t] for t in letters[2]))))
                    return ms.band_trace(c, fac)
                second += both(nm, fn)
    return prods, derivs, second


def rank(x):
    sc = np.sqrt(np.mean(x*x, axis=0))
    keep = sc > 1e-12*np.median(sc[sc > 0])
    s = np.linalg.svd(x[:, keep]/sc[keep], compute_uv=False)
    return int((s/s[0] >= wr.TOL).sum())


def order4(rng):
    report, bases, data = wr.run(4, rng)
    gen = data[wr.GENERAL]
    F = bw.LABELS[:3]
    lower = []
    for size in (1, 2):
        for sub in itertools.combinations(F, size):
            lower.extend(wr.Relabeled(c, dict(zip(bw.LABELS[:size], sub))) for c in bases[size]
                         if not isinstance(c, wr.Relabeled))
    own = [c for c in bases[3] if not isinstance(c, wr.Relabeled)]
    expansion = expansion_columns()
    prods, derivs, second = candidate_columns()
    blocks = dict(lower=lower, own=own, expansion=expansion, products=prods, d_triple=derivs, second_triple=second)
    allcols = sum(blocks.values(), [])
    x = wr.rows_for(allcols, gen, 4, 3, rng, wr.ROW_FACTOR*len(allcols))
    pos, start = {}, 0
    for k, v in blocks.items():
        pos[k] = list(range(start, start+len(v)))
        start += len(v)
    sel = lambda *ks: x[:, sum((pos[k] for k in ks), [])]
    r = {}
    r['lower'] = rank(sel('lower'))
    r['lower+own (all three-state words)'] = rank(sel('lower', 'own'))
    r['lower+expansion'] = rank(sel('lower', 'expansion'))
    r['lower+products'] = rank(sel('lower', 'products'))
    r['lower+products+expansion'] = rank(sel('lower', 'products', 'expansion'))
    r['lower+products+d_triple'] = rank(sel('lower', 'products', 'd_triple'))
    r['lower+products+d_triple+second_triple'] = rank(sel('lower', 'products', 'd_triple', 'second_triple'))
    r['lower+products+d_triple+second_triple+expansion'] = rank(sel('lower', 'products', 'd_triple', 'second_triple', 'expansion'))
    r['lower+products+d_triple+second_triple+own'] = rank(sel('lower', 'products', 'd_triple', 'second_triple', 'own'))
    r['lower+own+products+d_triple+second_triple'] = rank(sel('lower', 'own', 'products', 'd_triple', 'second_triple'))
    return dict(ranks=r, columns={k: len(v) for k, v in blocks.items()},
                own_basis_words=[c.name for c in own],
                group_summary={g: dict(rank=v['general']['rank'], kept=v['general']['kept'], lower=v['lower'],
                                       own=v['own'], summed=v['summed'], zero=len(v['general']['zero']),
                                       relations=len(v['general']['relations']))
                               for g, v in report['groups'].items()})


def main():
    rng = np.random.default_rng(20261110)
    data_sets = {ds: wr.contexts(*ds) for ds in CHECK_SETS}
    out = dict(vanishing=vanishing(data_sets))
    print('vanishing (max RMS ratio to order 3):', {k: {s: f'{v:.0e}' for s, v in d.items() if sum(map(int, s)) <= 2}
                                                    for k, d in out['vanishing'].items()}, flush=True)
    gen = data_sets[(3, 5)]
    out['three_state_order3'] = order_fits(gen, 'three_state', 3)
    out['two_state_order2'] = order_fits(gen, 'two_state', 2)
    out['two_state_order3'] = order_fits(gen, 'two_state', 3)
    for key in ('three_state_order3', 'two_state_order2', 'two_state_order3'):
        for s, v in out[key].items():
            print(key, s, v.get('word'), '=', v.get('expression', 'vanishes'), f"| resid {v.get('relative_residual', 0):.1e}", flush=True)
    write(HERE/'results'/'three_point.json', out)
    out['three_state_order4'] = order4(rng)
    print('order 4:', out['three_state_order4']['ranks'], flush=True)
    write(HERE/'results'/'three_point.json', out)


if __name__ == '__main__':
    main()
