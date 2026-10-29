"""Phase 4a shared machinery (study code): band-labelled columns, vectorized evaluation and an incremental rank test.

Columns. A column is a real function of (model, band assignment, letter assignment, grid point). It is
  part[ sum over summed-band choices of sum_t coef_t prod_r part_r[expr_r] ],
with expr_r a trace expression of multistate_invariants (a list of (coefficient, word)); a word is a tuple of factors
(symbol, letters): symbol is a band label ('nu', 'ga', 'mu', 'la', the group labels), a summed label ('s1', 's2', ...)
or 'I'; letters are index letters ('a', 'i', 'j', 'k' free; others dummy, fixed by the caller). part_r is 're', 'im' or
'c' (complex), and the outer part is 're' or 'im'. Summed labels run over the bands outside `fixed` (the labels the sum
excludes), distinct summed labels over distinct bands. So traces, named forms, products of real parts and band sums are
all columns of one kind, and a column relabels by renaming its labels.

Rows. A data set holds the exact band jets (to fourth order) of a few models of one (dimension, n). Rows come in blocks
(model, ordered assignment of distinct bands to the group labels, assignment of axes to the letters); a block holds every
grid point. Words are evaluated for all blocks at once by gathering d^I P^band and batched matrix products.

Rank. Span keeps an orthonormal basis of the columns added so far. A block of columns is RMS-normalized, projected off the
basis twice (classical Gram-Schmidt with reorthogonalization), then processed in the given order: a column is accepted
when its residual norm exceeds TOL (relative to its own norm), so earlier (preferred) columns are kept first. The smallest
accepted and the largest rejected residual are recorded (the gap). Columns with RMS <= ZERO_TOL x the largest column RMS
seen by the span are identically zero (roundoff is about 1e-15 of the factor sizes).
"""
import itertools
import numpy as np
from common import build, grid
from qgeom.geometry.multiband_jets import model_band_jets
from qgeom.geometry.projector_jets import multi_indices

GROUP_LABELS = ('nu', 'ga', 'mu', 'la')
SUMMED = ('s1', 's2', 's3')
FREE_LETTERS = ('a', 'i', 'j', 'k')
GREEK = dict(nu='ν', ga='γ', mu='μ', la='λ', s1='σ', s2='τ', s3='ρ')
TOL = 1e-9
ZERO_TOL = 1e-10


# --- data -------------------------------------------------------------------------------------------


class Data:
    def __init__(self, params, grid_n, order=4, cases=None):
        self.d, self.n = params[0]['dimension'], params[0]['bands']
        self.cases = cases
        self.mi = [()]+multi_indices(self.d, order)
        mi_id = {m: t for t, m in enumerate(self.mi)}
        k = grid(grid_n, self.d).reshape(-1, self.d)
        ctxs = [model_band_jets(build(p), k, order) for p in params]
        self.ctxs = ctxs
        self.pts = k.shape[0]
        self.P = np.stack([np.stack([np.stack([c['P'][b][m] for m in self.mi]) for b in range(self.n)]) for c in ctxs])
        self.eps = np.stack([np.stack([np.stack([c['eps'][b][m] for m in self.mi]) for b in range(self.n)]) for c in ctxs])
        self.H = np.stack([np.stack([c['H'][m] for m in self.mi]) for c in ctxs])          # (models, mi, pts, n, n)
        self.table = {}
        for r in range(order+1):
            t = np.zeros((self.d,)*r, dtype=int)
            for ax in itertools.product(range(self.d), repeat=r):
                t[ax] = mi_id[tuple(sorted(ax))]
            self.table[r] = t

    def blocks(self, labels, letters, rng, max_blocks=None):
        """Blocks over (model, ordered distinct bands for `labels`, axes for `letters`); a random subset if max_blocks."""
        f = len(labels)
        assigns = list(itertools.permutations(range(self.n), f))
        comps = list(itertools.product(range(self.d), repeat=len(letters)))
        total = len(self.ctxs)*len(assigns)*len(comps)
        sel = np.arange(total) if not max_blocks or max_blocks >= total else np.sort(rng.choice(total, max_blocks, replace=False))
        m, rest = np.divmod(sel, len(assigns)*len(comps))
        a, c = np.divmod(rest, len(comps))
        return Blocks(self, labels, letters, m, np.array(assigns)[a].reshape(len(sel), f),
                      np.array(comps)[c].reshape(len(sel), len(letters)))


_UID = itertools.count()


class Blocks:
    def __init__(self, data, labels, letters, model, assign, axes):
        self.uid = next(_UID)                      # unique token (an id() can be reused after garbage collection)
        self.data, self.labels, self.letters = data, tuple(labels), tuple(letters)
        self.model, self.assign, self.axes = model, assign, axes
        self.B = len(model)
        self.rows = self.B*data.pts

    def band(self, label):
        return self.assign[:, self.labels.index(label)]

    def free(self, fixed):
        """(B, n - |fixed|) bands outside the fixed labels' bands, increasing."""
        mask = np.ones((self.B, self.data.n), dtype=bool)
        for l in fixed:
            mask[np.arange(self.B), self.band(l)] = False
        return np.argsort(~mask, axis=1, kind='stable')[:, :self.data.n-len(fixed)]

    def axis(self, letter, extra):
        if letter in extra:
            return np.full(self.B, extra[letter])
        return self.axes[:, self.letters.index(letter)]


# --- columns ----------------------------------------------------------------------------------------


def _gather(blocks, s, letters, bands, extra):
    d = blocks.data
    ids = d.table[len(letters)][tuple(blocks.axis(x, extra) for x in letters)] if letters else np.zeros(blocks.B, dtype=int)
    if s == 'H':
        return d.H[blocks.model, ids]
    return d.P[blocks.model, bands[s], ids]


def _trace(blocks, word, bands, extra, prefix=None):
    """Tr of the word for every block and point; `prefix` caches products of leading factors (one column at a time)."""
    d = blocks.data
    mats = tuple((s, l) for s, l in word if s != 'I')
    if not mats:
        return np.full((blocks.B, d.pts), float(d.n), dtype=complex)
    if len(mats) == 1:
        return np.einsum('bpii->bp', _gather(blocks, *mats[0], bands, extra))
    prefix = {} if prefix is None else prefix
    head = mats[:-1]
    if head not in prefix:
        out = None
        for t in range(len(head), 0, -1):
            if head[:t] in prefix:
                out = prefix[head[:t]]
                start = t
                break
        else:
            out, start = _gather(blocks, *head[0], bands, extra), 1
        for t in range(start, len(head)):
            out = np.matmul(out, _gather(blocks, *head[t], bands, extra))
            prefix[head[:t+1]] = out
        prefix[head] = out
    last = _gather(blocks, *mats[-1], bands, extra)
    return np.einsum('bpij,bpji->bp', prefix[head], last)


def _part(z, part):
    return z if part == 'c' else z.real if part == 're' else z.imag


class Col:
    def __init__(self, terms, part, fixed, summed=(), name='', kind='trace', factors=0, meta=None, weight=None):
        """weight (optional): list of (coefficient, band label): the summand of each band choice is multiplied by
        sum coefficient x eps^label (energies at the point; labels may be summed labels)."""
        self.terms, self.part, self.fixed, self.summed = terms, part, tuple(fixed), tuple(summed)
        self.name, self.kind, self.factors, self.meta = name, kind, factors, meta or {}
        self.weight = weight

    def display(self):
        out = self.name
        for k, v in GREEK.items():
            out = out.replace('⟨'+k+'⟩', v)
        return out

    def labels(self):
        out = {s for _, fs in self.terms for _, e in fs for _, w in e for s, _ in w if s not in ('I', 'H')+SUMMED}
        return out | {l for _, l in (self.weight or ()) if l not in SUMMED}

    def relabel(self, mapping):
        ren = lambda s: mapping.get(s, s)
        terms = [(c, tuple((p, [(a, tuple((ren(s), l) for s, l in w)) for a, w in e]) for p, e in fs)) for c, fs in self.terms]
        name = self.name
        for old in mapping:
            name = name.replace('⟨'+old+'⟩', '⟨#'+old+'⟩')
        for old, new in mapping.items():
            name = name.replace('⟨#'+old+'⟩', '⟨'+new+'⟩')
        return Col(terms, self.part, tuple(ren(s) for s in self.fixed), self.summed, name, self.kind, self.factors,
                   dict(self.meta, relabeled=True), [(cw, ren(l)) for cw, l in self.weight] if self.weight else None)

    def key(self):
        if not hasattr(self, '_key'):
            def ckey(c):
                c = complex(c)
                return (round(c.real, 12), round(c.imag, 12))
            terms = tuple(sorted((ckey(c), tuple((p, tuple(sorted((ckey(a), w) for a, w in e))) for p, e in fs))
                                 for c, fs in self.terms))
            self._key = (terms, self.fixed, self.summed, tuple(self.weight or ()))
        return self._key

    def complex_values(self, blocks, extra=None):
        """Complex (blocks.B, pts) array before the outer part is taken."""
        extra = extra or {}
        base = {l: blocks.band(l) for l in self.labels()}
        if self.summed:
            free = blocks.free(self.fixed)
            choices = list(itertools.permutations(range(free.shape[1]), len(self.summed)))
        else:
            choices = [()]
        total = 0
        for ch in choices:
            bands = dict(base)
            for s, pos in zip(self.summed, ch):
                bands[s] = free[:, pos]
            cache, prefix = {}, {}
            sub = 0
            for c, fs in self.terms:
                v = c
                for p, e in fs:
                    z = 0
                    for a, w in e:
                        if w not in cache:
                            cache[w] = _trace(blocks, w, bands, extra, prefix)
                        z = z+a*cache[w]
                    v = v*_part(z, p)
                sub = sub+v
            if self.weight:
                sub = sub*sum(cw*blocks.data.eps[blocks.model, bands[l], 0] for cw, l in self.weight)
            total = total+sub
        if isinstance(total, (int, float, complex)):
            total = np.zeros((blocks.B, blocks.data.pts))
        return np.asarray(total)

    def rename_letters(self, mapping):
        rl = lambda l: tuple(sorted(mapping.get(x, x) for x in l))
        terms = [(c, tuple((p, [(a, tuple((s, rl(l)) for s, l in w)) for a, w in e]) for p, e in fs)) for c, fs in self.terms]
        name = self.name
        for old in mapping:
            name = name.replace('_'+old, '_#'+old).replace('{'+old, '{#'+old)
        for old, new in mapping.items():
            name = name.replace('_#'+old, '_'+new).replace('{#'+old, '{'+new)
        return Col(terms, self.part, self.fixed, self.summed, name, self.kind, self.factors, self.meta, self.weight)

    def values(self, blocks, extra=None):
        """Real array (blocks.rows,)."""
        return _part(self.complex_values(blocks, extra), self.part).reshape(-1)


def unique(cols):
    """Drop columns equal to an earlier one (same terms, sums and part)."""
    seen, out = set(), []
    for c in cols:
        k = (c.key(), c.part)
        if k not in seen:
            seen.add(k)
            out.append(c)
    return out


def lab(s):
    return '⟨'+s+'⟩'


def render_word(word):
    body = ' '.join(''.join(f'∂_{x}' for x in l)+f'P^{lab(s)}' for s, l in word if s != 'I')
    return f'Tr[{body}]'


def sum_prefix(summed, fixed):
    return f"Σ_{{{','.join(lab(s) for s in summed)}∉{{{','.join(lab(s) for s in fixed)}}}}} " if summed else ''


def trace_col(word, part, fixed, summed=()):
    name = f"{'Re' if part == 're' else 'Im'}[{render_word(word)}]"
    if summed:
        name = sum_prefix(summed, fixed)+name
    return Col([(1, (('c', [(1, word)]),))], part, fixed, summed, name, 'trace', len(word))


def expr_col(expr, part, fixed, summed=(), name='', kind='named'):
    return Col([(1, (('c', expr),))], part, fixed, summed, name, kind)


def product_col(e1, p1, e2, p2, fixed, summed=(), name='', kind='product'):
    """part p1 of expr e1 times part p2 of expr e2 ('re' or 'im' each)."""
    return Col([(1, ((p1, e1), (p2, e2)))], 're', fixed, summed, name, kind)


def poly_col(poly, part, fixed, summed=(), name='', kind='named'):
    """poly: list of (coefficient, (expr, expr, ...)): sum of products of complex traces."""
    return Col([(c, tuple(('c', e) for e in es)) for c, es in poly], part, fixed, summed, name, kind)


def evaluate(cols, blocks, extra=None):
    """(rows, len(cols)); real and imaginary columns of the same complex quantity share one evaluation."""
    if not cols:
        return np.zeros((blocks.rows, 0))
    memo, out = {}, []
    for c in cols:
        k = c.key()
        if k not in memo:
            memo[k] = c.complex_values(blocks, extra)
        out.append(_part(memo[k], c.part).reshape(-1))
    return np.stack(out, axis=1)


# --- rank ---------------------------------------------------------------------------------------------


class Span:
    def __init__(self, rows):
        self.Q = np.zeros((rows, 0))
        self.accepted_min, self.rejected_max = np.inf, 0.
        self.sv_gaps, self.mismatch = [], 0

    @property
    def rank(self):
        return self.Q.shape[1]

    def project(self, X):
        for _ in range(2):
            X = X-self.Q@(self.Q.T@X)
        return X

    def add(self, X, record=True):
        """Add the columns of X (rows, m) in order; returns (accepted indices, zero indices)."""
        norms = np.sqrt(np.mean(X*X, axis=0))
        # identically zero: below ZERO_TOL x the reference scale (the largest column norm seen so far by this span, and
        # in this block). A median would fail in blocks where most columns vanish by band selection.
        self.ref = max(getattr(self, 'ref', 0.), float(norms.max()) if norms.size else 0.)
        zero = [j for j in range(X.shape[1]) if norms[j] <= ZERO_TOL*self.ref]
        Xn = X/np.where(norms > 0, norms*np.sqrt(X.shape[0]), 1.)
        R = self.project(Xn)
        live = [j for j in range(X.shape[1]) if j not in set(zero)]
        accepted = []
        if live:
            U, sv, Vt = np.linalg.svd(R[:, live], full_matrices=False)
            r = int((sv > TOL).sum())
            if record:
                self.sv_gaps.append([float(sv[r-1]) if r else None, float(sv[r]) if r < len(sv) else None])
            C = sv[:r, None]*Vt[:r]                      # coordinates of the residuals in the new directions
            Qc = np.zeros((r, 0))
            for t, j in enumerate(live):
                c = C[:, t]
                for _ in range(2):
                    c = c-Qc@(Qc.T@c)
                nr = np.linalg.norm(c)
                if nr > TOL and Qc.shape[1] < r:
                    Qc = np.concatenate([Qc, (c/nr)[:, None]], axis=1)
                    accepted.append(j)
                    if record:
                        self.accepted_min = min(self.accepted_min, nr)
                elif record:
                    self.rejected_max = max(self.rejected_max, nr)
            if len(accepted) != r:
                self.mismatch += 1
            if r:
                self.Q = np.concatenate([self.Q, U[:, :r]], axis=1)
        return accepted, zero

    def add_cols(self, cols, blocks, chunk=400, extra=None, mask=None):
        acc, zero = [], []
        for s in range(0, len(cols), chunk):
            X = evaluate(cols[s:s+chunk], blocks, extra)
            a, z = self.add(X if mask is None else X[mask])
            acc += [s+j for j in a]
            zero += [s+j for j in z]
        return acc, zero

    def gap(self):
        """[smallest accepted residual, largest rejected residual, smallest kept / largest dropped block singular value,
        number of blocks where the in-order selection and the singular-value rank disagreed (should be 0)]."""
        kept = [g[0] for g in self.sv_gaps if g[0] is not None]
        dropped = [g[1] for g in self.sv_gaps if g[1] is not None]
        return [float(self.accepted_min) if np.isfinite(self.accepted_min) else None, float(self.rejected_max),
                min(kept) if kept else None, max(dropped) if dropped else None, self.mismatch]


def drop_zero(X, ref=None):
    """Columns of X whose norm exceeds ZERO_TOL x ref (default: the largest column norm), normalized to unit norm."""
    n = np.linalg.norm(X, axis=0)
    ref = n.max() if ref is None else ref
    keep = n > ZERO_TOL*ref
    return X[:, keep]/n[keep], keep


def rank_beyond(W, U, tol=1e-8):
    """Number of directions of the orthonormal W (rows, w) outside span(U) (orthonormal), with the singular values."""
    if W.shape[1] == 0:
        return 0, []
    R = W-U@(U.T@W) if U.shape[1] else W
    s = np.linalg.svd(R, compute_uv=False)
    return int((s > tol).sum()), [float(x) for x in s]


# --- inverse-metric contractions (flagged columns) -----------------------------------------------------


COND_MAX = 1e4


def metric(blocks, label, extra=None):
    """g^label_{ef} at every block and point: (B, pts, d, d)."""
    from qgeom.geometry import multistate_invariants as mi
    d = blocks.data.d
    out = np.zeros((blocks.B, blocks.data.pts, d, d))
    col = Col([(1, (('c', mi.single('g', label, ('_e', '_f'))),))], 're', (label,))
    for e in range(d):
        for f in range(d):
            out[..., e, f] = col.complex_values(blocks, dict(extra or {}, _e=e, _f=f)).real
    return out


def metric_mask(blocks, labels):
    """Rows (flattened) where every g^label (label in labels) has condition number < COND_MAX."""
    ok = np.ones((blocks.B, blocks.data.pts), dtype=bool)
    for l in labels:
        ok &= np.linalg.cond(metric(blocks, l)) < COND_MAX
    return ok.reshape(-1)


_CCACHE = {}


def clear_contraction_cache():
    _CCACHE.clear()


def _cached_vector(col, blocks, extra, letter, d):
    key = (blocks.uid, col.key(), col.part, tuple(sorted(extra.items())), letter)
    if key not in _CCACHE:
        _CCACHE[key] = np.stack([_part(col.complex_values(blocks, dict(extra, **{letter: e})), col.part) for e in range(d)],
                                axis=-1)
    return _CCACHE[key]


def _cached_ginv(blocks, kappa, extra, d):
    key = (blocks.uid, 'ginv', kappa, tuple(sorted(extra.items())))
    if key not in _CCACHE:
        g = metric(blocks, kappa, extra)
        bad = np.linalg.cond(g) >= COND_MAX
        g[bad] = np.eye(d)
        gi = np.linalg.inv(g)
        gi[bad] = np.nan
        _CCACHE[key] = gi
    return _CCACHE[key]


class Contraction:
    """sum_t coef_t sum_{e,f} U_t[b = e] (g^kappa_t)^{-1}_{ef} V_t[c = f], U_t and V_t real columns with dummy letters b, c.
    Optionally plus a polynomial column `poly` (a Col). Points where g^kappa is not invertible give NaN."""

    def __init__(self, terms, fixed, poly=None, name='', kind='contraction', summed=()):
        self.terms, self.fixed, self.poly, self.name, self.kind = terms, tuple(fixed), poly, name, kind
        self.part, self.summed, self.factors, self.meta = 're', tuple(summed), 0, {}

    def display(self):
        out = self.name
        for k, v in GREEK.items():
            out = out.replace('⟨'+k+'⟩', v)
        return out

    def key(self):
        return ('contraction', id(self))

    def relabel(self, mapping):
        terms = [(c, U.relabel(mapping), V.relabel(mapping), mapping.get(k, k)) for c, U, V, k in self.terms]
        name = self.name
        for old in mapping:
            name = name.replace('⟨'+old+'⟩', '⟨#'+old+'⟩')
        for old, new in mapping.items():
            name = name.replace('⟨#'+old+'⟩', '⟨'+new+'⟩')
        return Contraction(terms, tuple(mapping.get(s, s) for s in self.fixed),
                           self.poly.relabel(mapping) if self.poly is not None else None, name, self.kind)

    def complex_values(self, blocks, extra=None):
        extra = extra or {}
        d = blocks.data.d
        total = np.zeros((blocks.B, blocks.data.pts))
        for c, U, V, kappa in self.terms:
            u = _cached_vector(U, blocks, extra, 'b', d)
            v = _cached_vector(V, blocks, extra, 'c', d)
            total = total+c*np.einsum('bpe,bpef,bpf->bp', u, _cached_ginv(blocks, kappa, extra, d), v)
        if self.poly is not None:
            total = total+_part(self.poly.complex_values(blocks, extra), self.poly.part)
        return total

    def values(self, blocks, extra=None):
        return self.complex_values(blocks, extra).reshape(-1)
