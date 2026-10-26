"""Symbolic generator of the elementary relations among band words (Phase 3a, Task D classification).

Group semantics: a group has fixed labels F (the first f of nu, gamma, mu, lambda); the other labels are
summed over all bands outside F, distinct from each other. A word with summed labels stands for that sum.

Elementary relations generated here (n is the number of bands, d the dimension):
  E1 product rule:  sum_{S in I} Tr[C d^S P^a d^{I-S} P^b] - delta^{ab} Tr[C d^I P^a] = 0, for every context C
                    (a sequence of up to two factors), labels a, b and letter set I (from d^I (P^a P^b) = delta^{ab} d^I P^a);
  E2 rank one:      Tr[P^a X P^a Y] = Tr[P^a X] Tr[P^a Y], used when X or Y carries at most one derivative, so that
                    the right side is linear (a trace with no derivative is 0 or 1, one with one derivative is 0);
  E3 completeness:  a summed label that appears once is summed linearly, sum_{s outside} d^I P^s =
                    delta_{I,()} 1 - sum_{b in F} d^I P^b - sum_{other summed t} d^I P^t; a summed label that no
                    longer appears gives a factor (number of bands it can take);
  E4 one band left: if exactly one band lies outside F (n = f + 1), every occurrence of the summed label is
                    replaced by E3 (only for the n-specific test);
  E5 dimension:     in 2D, antisymmetrization over three free letters vanishes (only for the 2D test);
  E6 completeness:  sum_b d^I P^b = delta_{I,()} 1 inserted in a context (new only when no band is outside F);
  E7 (optional) two-state structure identity, found numerically in Task D (not derivable within four factors):
                    Alt Tr[d_aP^y d_iP^x d_jP^y] = Alt Tr[P^x d_aP^y d_iP^y d_jP^x] - Alt Tr[P^y d_aP^x d_iP^x d_jP^y],
                    with Alt the signed sum over the six orderings of the three letters (order 3 only).
Words are reduced with P^a P^b = delta^{ab} P^a for undifferentiated neighbours and the band-selection rule
P^a d_iP^l P^b = 0 (l not in {a, b}), exactly as in band_words. All coefficients are exact fractions.
"""
import itertools
from fractions import Fraction
from qgeom.geometry import band_words as bw

ONE = 'ONE'
EXTRA = ('si', 'ta')        # auxiliary summed labels (sigma, tau), used only inside the generator


def universe(F, extra=0):
    """All labels of a group: F, then the other library labels, then `extra` auxiliary summed labels."""
    return tuple(F)+tuple(b for b in bw.LABELS if b not in F)+EXTRA[:extra]


def reduce_word(word):
    """None if the word vanishes, ONE if it equals 1, else the reduced word (a tuple of factors)."""
    w = list(word)
    while True:
        m = len(w)
        if m == 0:
            return 'N'                                  # Tr[1] = n, handled by the caller
        if m == 1:
            return None if w[0][1] else ONE
        merged = False
        for r in range(m):
            (b0, l0), (b1, l1) = w[r], w[(r+1) % m]
            if not l0 and not l1:
                if b0 != b1:
                    return None
                del w[(r+1) % m]
                merged = True
                break
        if merged:
            continue
        for r in range(m):
            (b0, l0), (b1, l1), (b2, l2) = w[r], w[(r+1) % m], w[(r+2) % m]
            if not l0 and len(l1) == 1 and not l2 and b1 not in (b0, b2):
                return None
        return tuple(w)


def canon(word, summed_names):
    """(key, conj): canonical representative under rotation, reversal (complex conjugation) and
    renaming of the summed labels; summed labels are renamed to a prefix of summed_names."""
    used = [s for s in summed_names if any(b == s for b, _ in word)]
    word = bw.rename(word, dict(zip(used, summed_names[:len(used)])))
    used = summed_names[:len(used)]
    best = None
    for perm in itertools.permutations(used):
        w = bw.rename(word, dict(zip(used, perm)))
        for cand, conj in ((bw.canonical(w), False), (bw.reverse(w), True)):
            if best is None or cand < best[0]:
                best = (cand, conj)
    key, conj = best
    return key, (conj and bw.reverse(key) != key)


def expand(coef, word, summed, F, n, one_band_rule=False, names=None):
    """Terms {(key, conj): coef} of coef x sum_{summed labels} Tr[word], with every summed label of a
    returned word appearing at least twice (rules E3, E4). n may be None only if no count is needed."""
    out = {}
    stack = [(Fraction(coef), tuple(word), tuple(summed))]
    while stack:
        c, w, s = stack.pop()
        r = reduce_word(w)
        if r is None or c == 0:
            continue
        if r in (ONE, 'N'):
            continue                                    # constants: only at derivative order zero
        w = r
        counts = {t: sum(1 for b, _ in w if b == t) for t in s}
        free = n-len(F)-(len(s)-1) if n is not None else None   # bands available to one summed label
        if n is not None and n-len(F) < len(s):
            continue                                    # not enough bands for distinct summed labels
        zero = [t for t in s if counts[t] == 0]
        if zero:
            if n is None:
                raise ValueError('a count needs n')
            stack.append((c*free, w, tuple(t for t in s if t != zero[0])))
            continue
        once = [t for t in s if counts[t] == 1]
        many = [t for t in s if counts[t] >= 2]
        if not once and not (one_band_rule and many and n is not None and n-len(F) == 1):
            key = canon(w, names or tuple(t for t in bw.LABELS if t not in F))
            out[key] = out.get(key, 0)+c
            continue
        if once:                    # E3: t summed linearly over the bands outside F and the other summed labels
            t = once[0]
            rest = tuple(x for x in s if x != t)
        else:                       # E4: one band left outside F; replace one occurrence, t stays summed
            t = many[0]
            rest = s
        pos = next(p for p, (b, _) in enumerate(w) if b == t)
        letters = w[pos][1]
        for b in F:
            stack.append((-c, w[:pos]+((b, letters),)+w[pos+1:], rest))
        for u in s:
            if u != t:
                stack.append((-c, w[:pos]+((u, letters),)+w[pos+1:], rest))
        if not letters:
            stack.append((c, w[:pos]+w[pos+1:], rest))
    return {k: v for k, v in out.items() if v != 0}


def labels_for(F, extra=0):
    return universe(F, extra)


def library(order, F, max_factors=4, extra=0):
    """Every canonical reduced word of the group (any subset of F, summed labels each appearing >= 2 times);
    extra > 0 adds words with auxiliary summed labels."""
    summed = universe(F, extra)[len(F):]
    keys = set()
    for w in bw.enumerate_words(order, max_factors, labels_for(F, extra)):
        if any(sum(1 for b, _ in w if b == s) == 1 for s in summed):
            continue
        keys.add(canon(w, summed)[0])
    return sorted(keys, key=lambda k: (len(k), k))


def _letter_splits(letters, slots):
    """Assign each letter to one of `slots` positions; returns tuples of sorted letter tuples."""
    for assign in itertools.product(range(slots), repeat=len(letters)):
        yield tuple(tuple(sorted(l for l, a in zip(letters, assign) if a == s)) for s in range(slots))


def generate(order, F, n, one_band_rule=False, dimension=3, max_factors=4, sources=None, extra=0, structure=False):
    """List of relations {(key, conj): Fraction} from E1-E5."""
    letters = bw.LETTERS[:order]
    labels = labels_for(F, extra)
    summed = labels[len(F):]
    rels = []

    def add(terms_list, used):
        """terms_list: (coef, word) summed over `used`, or (coef, word, own_used) with its own summed labels."""
        tot = {}
        for term in terms_list:
            c, w = term[:2]
            for k, v in expand(c, w, term[2] if len(term) > 2 else used, F, n, one_band_rule, summed).items():
                tot[k] = tot.get(k, 0)+v
        tot = {k: v for k, v in tot.items() if v != 0}
        if tot:
            rels.append(tot)
            if sources is not None:
                sources.append((terms_list, used))

    def used_summed(*words):
        return tuple(s for s in summed if any(b == s for w in words for b, _ in w))

    # E1 product rule
    for clen in range(0, max_factors-1):
        for clabels in itertools.product(labels, repeat=clen):
            for split in _letter_splits(letters, clen+1):
                ctx_letters, I = split[:clen], split[clen]
                C = tuple(zip(clabels, ctx_letters))
                for a, b in itertools.product(labels, repeat=2):
                    terms = []
                    for mask in range(2**len(I)):
                        S = tuple(I[q] for q in range(len(I)) if mask >> q & 1)
                        T = tuple(I[q] for q in range(len(I)) if not mask >> q & 1)
                        terms.append((1, C+((a, S), (b, T))))
                    if a == b:
                        terms.append((-1, C+((a, I),)))
                    add(terms, used_summed(*[t[1] for t in terms]))
    # E2 rank one
    for w in bw.enumerate_words(order, max_factors, labels):
        for rot in bw.rotations(w):
            for p in range(2, len(rot)-1):
                a = rot[0][0]
                if rot[0][1] or rot[p][1] or rot[p][0] != a:
                    continue
                X, Y = rot[1:p], rot[p+1:]
                for seg, other in ((X, Y), (Y, X)):
                    nl = sum(len(l) for _, l in seg)
                    if nl == 0:
                        r = reduce_word(((a, ()),)+seg)
                        c = 1 if r == ONE else 0 if r is None else None
                        if c is None:
                            continue
                        add([(1, rot), (-c, ((a, ()),)+other)], used_summed(rot))
                    elif nl == 1:
                        add([(1, rot)], used_summed(rot))
    # E6 completeness insertion: sum over all bands of d^I P^b in a context equals delta_{I,()} Tr[C]; the bands
    # outside F enter through a fresh summed label (E3 makes this trivial unless no band lies outside F)
    for clen in range(1, max_factors):
        for clabels in itertools.product(labels, repeat=clen):
            for split in _letter_splits(letters, clen+1):
                C = tuple(zip(clabels, split[:clen]))
                I = split[clen]
                fresh = next((t for t in summed if all(b != t for b, _ in C)), None)
                inside = used_summed(C)                       # summed labels already in C
                if fresh is None and n-len(F)-len(inside) > 0:
                    continue                                  # the remaining outside bands have no label left
                terms = [(1, C+((b, I),), inside) for b in tuple(F)+tuple(inside)]
                if fresh is not None:                         # only this term is summed over the fresh label
                    terms.append((1, C+((fresh, I),), inside+(fresh,)))
                if not I:
                    terms.append((-1, C, inside))
                add(terms, inside)
    # E4 applied to the summed words themselves (one band left outside F)
    if one_band_rule and n-len(F) == 1:
        for key in library(order, F, max_factors, extra):
            used = used_summed(key)
            if len(used) != 1:
                continue
            rel = {canon(key, summed): Fraction(1)}
            for k, v in expand(1, key, used, F, n, True, summed).items():
                rel[k] = rel.get(k, 0)-v
            rel = {k: v for k, v in rel.items() if v != 0}
            if rel:
                rels.append(rel)
    # E7 two-state structure identity (optional)
    if structure and order == 3:
        trio = letters[:3]
        for x, y in itertools.permutations(labels, 2):
            terms = []
            for perm in itertools.permutations(trio):
                sg = 1 if _parity(trio, perm) == 0 else -1
                a, i, j = ((p,) for p in perm)
                terms += [(sg, ((y, a), (x, i), (y, j))), (-sg, ((x, ()), (y, a), (y, i), (x, j))),
                          (sg, ((y, ()), (x, a), (x, i), (y, j)))]
            add(terms, used_summed(*[t[1] for t in terms]))
    # E5 two dimensions: antisymmetrization over three letters vanishes
    if dimension == 2 and order >= 3:
        for w in bw.enumerate_words(order, max_factors, labels):
            if any(sum(1 for b, _ in w if b == s) == 1 for s in summed):
                continue
            for trio in itertools.combinations(letters, 3):
                terms = []
                for perm in itertools.permutations(trio):
                    sign = 1 if _parity(trio, perm) == 0 else -1
                    mp = dict(zip(trio, perm))
                    terms.append((sign, tuple((b, tuple(sorted(mp.get(x, x) for x in l))) for b, l in w)))
                add(terms, used_summed(w))
    return rels


def _parity(a, b):
    p = [a.index(x) for x in b]
    inv = sum(1 for i in range(len(p)) for j in range(i+1, len(p)) if p[i] > p[j])
    return inv % 2


def real_rows(rels, columns, skip_missing=False):
    """Real relation vectors over columns [(key, part)]: Re and Im parts of each complex relation.
    A relation containing a word outside `columns` raises, or is skipped with skip_missing."""
    index = {c: i for i, c in enumerate(columns)}
    rows = []
    for rel in rels:
        re, im = {}, {}
        for (key, conj), c in rel.items():
            re[(key, 're')] = re.get((key, 're'), 0)+c
            if (key, 'im') in index:
                s = -1 if conj else 1
                im[(key, 'im')] = im.get((key, 'im'), 0)+s*c
        for part in (re, im):
            part = {k: v for k, v in part.items() if v != 0}
            if part:
                missing = [k for k in part if k not in index]
                if missing:
                    if skip_missing:
                        continue
                    raise KeyError(f'generated word outside the library: {missing[0]}')
                rows.append({index[k]: v for k, v in part.items()})
    return rows
