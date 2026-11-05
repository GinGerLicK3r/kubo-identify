"""Phase 4b Task C1: the frozen order-q² trace formula split exactly into energy-monomial blocks.

Energies as differences from ε^ν (user's decision, 2026-11-04): every energy without a derivative is written
ε^α = ε^ν + w^α, with w^ν = 0, w^γ = ε^γ − ε^ν and w^μ = ε^μ − ε^ν for the summed bands. Velocities v^α_x = ∂_xε^α and
accelerations ∂_x∂_yε^α stay as they are. At fixed projectors the variables ε^ν, w^γ, w^μ, w^λ, v^α, ∂∂ε^α are free, so
  Y^{νγ}_{ij,hk} = Σ_M  M / (ε^γ − ε^ν)²  ×  G_M,
with M running over energy monomials (letters on the energy factors included) and G_M a purely geometric tensor in the
remaining letters, uniquely determined by the frozen formula. Monomials containing ε^ν must have G_M = 0 (the label does not
change under a common energy shift); this is checked numerically (blocks with `shift=True`).

Letters: the frozen formula's slots (0, 1, 2, 3) = (i, j, h, l) are renamed (i, j, h, k) (Appendix N: dummy indices h, k).
Each frozen column is antisymmetrized in ij and symmetrized in hk, so each frozen term is spread over the four images
g ∈ {e, (ij), (hk), (ij)(hk)} with sign (−1 for each ij exchange) and weight 1/4; a block collects every image with
that concrete monomial. Monomials related by g have related coefficients (G_{gM} = sign(g) g·G_M), so one representative per
orbit is translated. For the four-state monomial w^μ w^λ the coefficient is also symmetrized in μ ↔ λ (the monomial is).

Band labels as in census_tools: nu, ga, mu, la; a summed band of a frozen term that does not appear in its monomial
becomes a summed label (s1, s2) over the bands outside the fixed ones.
"""
from collections import defaultdict
from fractions import Fraction
import census_tools as ct
import g_fit as gf

LET = ('i', 'j', 'h', 'k')
BAND = dict(n='nu', g='ga', m='mu', l='la')
SYM = dict(nu='ν', ga='γ', mu='μ', la='λ')
# group elements acting on slots 0..3: (permutation, sign)
GROUP = [((0, 1, 2, 3), 1), ((1, 0, 2, 3), -1), ((0, 1, 3, 2), 1), ((1, 0, 3, 2), -1)]


def _expand(band, slots):
    """Energy factor at a vertex -> list of factors (each a tuple), the alternatives of a sum."""
    b = BAND[band]
    if slots:
        return [('d', b, tuple(sorted(LET[s] for s in slots)))]
    if b == 'nu':
        return [('e',)]
    return [('e',), ('w', b)]


def monomial_letters(M):
    return tuple(sorted(x for f in M if f[0] == 'd' for x in f[2]))


def monomial_bands(M):
    return {f[1] for f in M if f[0] in ('d', 'w')}


def render_monomial(M):
    if not M:
        return '1'
    out = []
    for f in M:
        if f[0] == 'e':
            out.append('ε^ν')
        elif f[0] == 'w':
            out.append('(ε^γ − ε^ν)' if f[1] == 'ga' else f'(ε^{SYM[f[1]]} − ε^ν)')
        else:
            out.append(('v' if len(f[2]) == 1 else '∂_'+''.join(f[2][:1])+'∂_'+''.join(f[2][1:])+'ε')
                       + (f'^{SYM[f[1]]}_{f[2][0]}' if len(f[2]) == 1 else f'^{SYM[f[1]]}'))
    return ' '.join(out)


def _apply(perm, slots):
    return tuple(perm[s] for s in slots)


def raw_blocks():
    """{monomial: list of (Fraction coefficient, word, part, summed labels)}; monomials as sorted tuples of factors.
    The w^γ factors are kept in the monomial (w^γ = ε^γ − ε^ν)."""
    out = defaultdict(list)
    for col, c in gf.frozen():
        assert col.power == 2 and not col.den, col.name
        for perm, sign in GROUP:
            vi = (col.vi[0], _apply(perm, col.vi[1]))
            vj = (col.vj[0], _apply(perm, col.vj[1]))
            word = tuple((BAND[b], tuple(sorted(LET[s] for s in _apply(perm, T)))) for b, T in col.word)
            for fi in _expand(*vi):
                for fj in _expand(*vj):
                    M = tuple(sorted((fi, fj)))
                    w, bands = word, tuple(BAND[b] for b in col.bands)
                    if 'la' in monomial_bands(M) and 'mu' not in monomial_bands(M):
                        # λ and μ are dummy summed bands of the same double sum: rename so that the monomial's summed band
                        # is μ (ε^ν w^λ and ε^ν w^μ are the same monomial after renaming; their coefficients add)
                        sw = dict(mu='la', la='mu')
                        M = tuple(sorted((x[0], sw.get(x[1], x[1]), *x[2:]) if x[0] in ('d', 'w') else x for x in M))
                        w = tuple((sw.get(b, b), l) for b, l in word)
                        bands = tuple(sw.get(b, b) for b in bands)
                    out[M].append((Fraction(sign, 4)*c, w, col.part.lower(), bands))
    return out


def _finalize(M, contribs):
    """Fixed labels, summed relabeling: the word's bands outside the monomial (and outside nu, ga) become summed labels."""
    fixed_bands = {'nu', 'ga'} | monomial_bands(M)
    terms = []
    for coef, word, part, bands in contribs:
        extra = sorted({b for b, _ in word if b not in fixed_bands}, key=['mu', 'la'].index)
        mapping = dict(zip(extra, ct.SUMMED))
        w = tuple((mapping.get(b, b), l) for b, l in word)
        terms.append((coef, w, part, tuple(mapping[b] for b in extra)))
    return tuple(sorted(fixed_bands, key=['nu', 'ga', 'mu', 'la'].index)), terms


def orbit_key(M):
    """Canonical representative of the orbit of M under the four slot permutations (and μ ↔ λ)."""
    inv = {l: t for t, l in enumerate(LET)}
    reps = []
    for perm, _ in GROUP:
        for swap in (False, True):
            def f(x):
                if x[0] == 'd':
                    b = x[1]
                    if swap:
                        b = dict(mu='la', la='mu').get(b, b)
                    return ('d', b, tuple(sorted(LET[perm[inv[l]]] for l in x[2])))
                if x[0] == 'w' and swap:
                    return ('w', dict(mu='la', la='mu').get(x[1], x[1]))
                return x
            reps.append(tuple(sorted(f(x) for x in M)))
    return min(reps)


def blocks(shift=False):
    """Representative blocks: list of dict(monomial, fixed, letters (free letters of G), terms, sym (stabilizer), swap).
    shift=True returns instead the monomials that contain ε^ν (their G must vanish)."""
    raw = raw_blocks()
    seen = set()
    out = []
    for M in sorted(raw, key=lambda m: (len(monomial_letters(m)), str(m))):
        has_e = any(f[0] == 'e' for f in M)
        if has_e != shift:
            continue
        key = orbit_key(M)
        if key in seen:
            continue
        seen.add(key)
        fixed, terms = _finalize(M, raw[M])
        letters = tuple(l for l in LET if l not in monomial_letters(M))
        # stabilizer: slot permutations that map the monomial to itself (they act on G's letters with their sign)
        stab = []
        inv = {l: t for t, l in enumerate(LET)}
        for perm, sign in GROUP:
            img = tuple(sorted(('d', x[1], tuple(sorted(LET[perm[inv[l]]] for l in x[2]))) if x[0] == 'd' else x for x in M))
            if img == M:
                stab.append((dict((LET[t], LET[perm[t]]) for t in range(4)), sign))
        swap = 'mu' in fixed and 'la' in fixed and ('w', 'mu') in M and ('w', 'la') in M
        out.append(dict(monomial=M, name=render_monomial(M), fixed=fixed, letters=letters, terms=terms, stab=stab, swap=swap))
    return out


def target_col(block):
    """The block's geometric coefficient G_M as one census_tools column (sum of the frozen traces with their rational
    coefficients; real part already taken per trace)."""
    cols = []
    for coef, word, part, summed in block['terms']:
        c = ct.trace_col(word, part, block['fixed'], summed)
        cols.append((float(coef), c))
    return cols


def symmetrize(col, block):
    """Project a column like the block's coefficient: average over the stabilizer (with signs) and, for w^μ w^λ, μ ↔ λ.
    Returns a list of (coefficient, column)."""
    out = [(sign/len(block['stab']), col.rename_letters(m) if any(k != v for k, v in m.items()) else col)
           for m, sign in block['stab']]
    if block['swap']:
        out = [(c/2, x) for c, x in out]+[(c/2, x.relabel(dict(mu='la', la='mu'))) for c, x in out]
    return out
