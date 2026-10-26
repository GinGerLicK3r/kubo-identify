"""Band-labelled trace words Tr[d^{I1}P^{b1} d^{I2}P^{b2} ... d^{Im}P^{bm}] (Phase 3, Task D).

A word is a tuple of factors (label, letters): `label` is a symbolic band label and `letters` the sorted
tuple of momentum-index letters differentiating that factor, e.g. (('nu', ()), ('ga', ('a',)),
('nu', ('i', 'j'))) is Tr[P^nu d_aP^ga d_i d_jP^nu]. Labels are 'nu', 'ga', 'mu', 'la' (rendered
nu, gamma, mu, lambda). Index letters are distinct free indices; a column is evaluated at every
component by assigning axes to the letters.

Canonical form: words are equal under cyclic rotation; a word and its reverse are complex conjugates
(all factors are Hermitian), so each pair is stored once with a real part and, unless the word is
its own reverse, an imaginary part.

Exact zeros dropped by rule (each is a consequence of P^alpha P^beta = delta^{alpha beta} P^alpha):
  - one factor with derivatives: Tr[d^I P^alpha] = d^I Tr[P^alpha] = 0;
  - two cyclically adjacent undifferentiated factors: P^alpha P^beta = 0 (alpha != beta), or
    P^alpha P^alpha = P^alpha (then the word equals a shorter one, which is enumerated separately);
  - band selection (B.3.1): P^alpha d_iP^lambda P^beta = 0 for lambda not in {alpha, beta}.
"""
import itertools
import numpy as np

LABELS = ('nu', 'ga', 'mu', 'la')
GREEK = dict(nu='ν', ga='γ', mu='μ', la='λ')
LETTERS = ('a', 'i', 'j', 'k')


def rotations(word):
    return [word[r:]+word[:r] for r in range(len(word))]


def canonical(word):
    return min(rotations(word))


def reverse(word):
    return canonical(tuple(reversed(word)))


def rename(word, mapping):
    return tuple((mapping.get(b, b), l) for b, l in word)


def vanishes(word):
    """True if the word is zero or reducible to a shorter word by the rules in the module docstring."""
    m = len(word)
    if m == 1:
        return bool(word[0][1])
    for r in range(m):
        (b0, l0), (b1, l1) = word[r], word[(r+1) % m]
        if m > 1 and not l0 and not l1:
            return True
        if m >= 3:
            b2, l2 = word[(r+2) % m]
            if not l0 and len(l1) == 1 and not l2 and b1 not in (b0, b2):
                return True
    return False


def labels_of(word):
    return {b for b, _ in word}


def enumerate_words(order, max_factors=4, labels=LABELS):
    """Canonical word pairs with exactly `order` distinct index letters (each used once), up to
    max_factors factors, over the given labels; zero/reducible words removed. Returns a sorted list
    of representatives (the lesser of canonical(word) and reverse(word))."""
    letters = LETTERS[:order]
    found = set()
    for m in range(1, max_factors+1):
        for bands in itertools.product(labels, repeat=m):
            for slots in itertools.product(range(m), repeat=order):
                word = tuple((bands[s], tuple(sorted(letters[t] for t in range(order) if slots[t] == s)))
                             for s in range(m))
                if vanishes(word):
                    continue
                c = canonical(word)
                found.add(min(c, reverse(c)))
    return sorted(found, key=lambda w: (len(w), w))


def label_canonical(word, fixed, summed):
    """Representative of a word under permutations of its summed labels (renamed in place)."""
    best = None
    for perm in itertools.permutations(summed):
        w = rename(word, dict(zip(summed, perm)))
        c = canonical(w)
        c = min(c, reverse(c))
        best = c if best is None or c < best else best
    return best


def render_factor(b, letters):
    d = ''.join(f'∂_{x}' for x in letters)
    return f'{d}P^{GREEK[b]}'


def render(word):
    return 'Tr[' + ' '.join(render_factor(b, l) for b, l in word) + ']'


def evaluate(ctx, word, bands, axes):
    """Complex value of a word at every point: bands maps labels to band indices, axes letters to axes."""
    p = ctx['P']
    out = None
    for b, letters in word:
        m = p[bands[b]][tuple(sorted(axes[x] for x in letters))]
        out = m if out is None else out@m
    return np.trace(out, axis1=-2, axis2=-1)


class Column:
    """A real column: part ('re' or 'im') of a word, optionally summed over labels outside `fixed`."""

    def __init__(self, word, part, fixed, summed=()):
        self.word, self.part, self.fixed, self.summed = word, part, tuple(fixed), tuple(summed)
        self.factors = len(word)

    @property
    def name(self):
        body = f"{'Re' if self.part == 're' else 'Im'}[{render(self.word)}]"
        if self.summed:
            excl = ','.join(GREEK[b] for b in self.fixed)
            body = f"Σ_{{{','.join(GREEK[b] for b in self.summed)}∉{{{excl}}}}} {body}"
        return body

    def values(self, ctx, bands, axes):
        if not self.summed:
            v = evaluate(ctx, self.word, bands, axes)
        else:
            free = [m for m in range(ctx['bands']) if m not in [bands[b] for b in self.fixed]]
            v = 0
            for choice in itertools.permutations(free, len(self.summed)):
                v = v+evaluate(ctx, self.word, {**bands, **dict(zip(self.summed, choice))}, axes)
            if isinstance(v, int):
                v = np.zeros(ctx['P'][0][()].shape[:-2])
        return v.real if self.part == 're' else v.imag


def word_columns(order, fixed, max_factors=4):
    """Columns of the group with fixed labels `fixed` (the first len(fixed) of LABELS):
    - words whose label set is exactly `fixed`;
    - summed words whose label set is fixed + s extra labels (the next s of LABELS, s >= 1), each extra
      label appearing at least twice (a label that appears once sums linearly and reduces by
      sum_alpha P^alpha = 1, so such columns are left out), canonical under permutations of the extra labels.
    """
    fixed = tuple(fixed)
    out = []
    seen = set()
    for word in enumerate_words(order, max_factors):
        labs = labels_of(word)
        if not set(fixed) <= labs:
            continue
        extra = tuple(b for b in LABELS if b in labs and b not in fixed)
        if extra != LABELS[len(fixed):len(fixed)+len(extra)]:
            continue
        if extra and any(sum(1 for b, _ in word if b == e) < 2 for e in extra):
            continue
        key = label_canonical(word, fixed, extra) if extra else word
        if key in seen:
            continue
        seen.add(key)
        parts = ('re',) if reverse(key) == key else ('re', 'im')
        out.extend(Column(key, part, fixed, extra) for part in parts)
    return out
