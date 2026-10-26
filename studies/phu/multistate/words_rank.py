"""Phase 3a Task D: band-labelled trace words and the label-free rank test.

python words_rank.py [orders]   (from this folder; default orders 1 2 3; writes results/words_rank_<order>.json)
                                 order 4 (for Task E) runs the groups with up to three fixed bands, without named forms

Columns (src/qgeom/geometry/band_words.py): words Tr[d^{I1}P^{b1} ... d^{Im}P^{bm}], m <= 4, with exactly
`order` distinct free index letters (a, i, j, ...), each used once. Groups by band content: the group with
fixed labels F = (nu), (nu, gamma), (nu, gamma, mu), (nu, gamma, mu, lambda) holds
  - lower: the basis columns already kept for every proper subset of F (relabeled);
  - own:   words whose label set is exactly F;
  - summed: words with extra labels, summed over all bands outside F (each extra label appears >= 2 times).
Rows: every ordered assignment of distinct bands to F, every tensor component, every grid point, every
model of the data set. Columns are RMS-scaled; null vectors are right singular vectors with scaled
singular value < TOL. Rows are subsampled at random to ROW_FACTOR x the column count, and every relation
is then re-checked on all rows.

Data sets (development models only): general = 3D n = 5 (PHU_F3, F4); then, in turn and each among the
columns kept after the previous steps: 3D n = 4 (n4_only), 3D n = 3 (n3_only), 2D n = 5 (2D_only),
2D n = 4 (2D_and_n4_only), 2D n = 3 (2D_and_n3_only). A group with f fixed labels needs n >= f.
n = 5 is used so that every group with up to three fixed labels has at least two further bands.
Pivot (dropped column) preference: summed columns with more summed labels, then own words with more
factors, then fewer factors; lower-group basis columns last. Within a class, later columns first.

Named-form span: for each group, the named forms of conventions v4 Section 3 (and single-state forms of
each band, and band sums of them) are added as columns; the report lists which kept words are not in
their span.
"""
import sys
import itertools
from fractions import Fraction
import numpy as np
from common import HERE, models, build, grid, write
from qgeom.geometry.multiband_jets import model_band_jets
from qgeom.geometry import band_words as bw
from qgeom.geometry import multistate_forms as ms

TOL = 1e-10
ZERO_TOL = 1e-12
MAX_DENOMINATOR = 2000
GRID = {2: 8, 3: 5}
ROW_FACTOR = 4
MIN_BLOCKS = 400
JET_ORDER = 4                 # projector jets to fourth order (order-4 words for Task E)
GENERAL = (3, 5)
SPECIAL = [((3, 4), 'n4_only'), ((3, 3), 'n3_only'), ((2, 5), '2D_only'), ((2, 4), '2D_and_n4_only'),
           ((2, 3), '2D_and_n3_only')]
DATASETS = [GENERAL]+[ds for ds, _ in SPECIAL]


class Relabeled:
    """A column of a smaller group evaluated with its fixed labels mapped to labels of this group."""

    DUMMY = ('σ', 'τ', 'ρ')

    def __init__(self, column, mapping):
        if isinstance(column, Relabeled):       # compose, so that the base is always a band_words.Column
            mapping = {old: mapping[mid] for old, mid in column.mapping.items()}
            column = column.column
        self.column, self.mapping = column, mapping
        self.summed = column.summed
        self.factors = column.factors
        self.lower = True

    @property
    def name(self):
        greek = {**{old: bw.GREEK[new] for old, new in self.mapping.items()},
                 **dict(zip(self.column.summed, self.DUMMY))}
        body = 'Tr[' + ' '.join(''.join(f'∂_{x}' for x in l)+f'P^{greek[b]}' for b, l in self.column.word) + ']'
        body = f"{'Re' if self.column.part == 're' else 'Im'}[{body}]"
        if self.summed:
            excl = ','.join(greek[b] for b in self.column.fixed)
            body = f"Σ_{{{','.join(greek[b] for b in self.summed)}∉{{{excl}}}}} {body}"
        return body

    def values(self, ctx, bands, axes):
        return self.column.values(ctx, {old: bands[new] for old, new in self.mapping.items()}, axes)


class Named:
    """A named multi-state or single-state form (real or imaginary part) as a column."""

    def __init__(self, name, part, fn):
        self._name, self.part, self.fn = name, part, fn
        self.summed, self.factors, self.lower = (), 0, False

    @property
    def name(self):
        return f"{'Re' if self.part == 're' else 'Im'}[{self._name}]"

    def values(self, ctx, bands, axes):
        v = self.fn(ctx, bands, axes)
        return v.real if self.part == 're' else v.imag


def letters(order):
    return bw.LETTERS[:order]


def rows_for(columns, data, order, f, rng, max_rows=None):
    """Design matrix: rows over (model, band assignment, component, point). With max_rows, whole
    (model, assignment, component) blocks are drawn at random until max_rows rows are reached."""
    blocks = [(ctx, assign, comp) for ctx in data
              for assign in itertools.permutations(range(ctx['bands']), f)
              for comp in itertools.product(range(ctx['dimension']), repeat=order)]
    if max_rows:
        blocks = [blocks[b] for b in rng.permutation(len(blocks))]
        points = data[0]['P'][0][()].shape[0]
        # at least MIN_BLOCKS blocks, so that every model, band assignment and component pattern is sampled
        blocks = sorted(blocks[:max(MIN_BLOCKS, 2*-(-max_rows//points))], key=lambda t: (t[0]['case_id'], t[1], t[2]))
    out = []
    for ctx, assign, comp in blocks:
        bands = dict(zip(bw.LABELS[:f], assign))
        axes = dict(zip(letters(order), comp))
        shape = ctx['P'][0][()].shape[:-2]
        out.append(np.stack([np.broadcast_to(c.values(ctx, bands, axes), shape) for c in columns], axis=-1))
    return np.concatenate(out, axis=0)


def null_space(x):
    scales = np.sqrt(np.mean(x*x, axis=0))
    _, s, vt = np.linalg.svd(x/scales, full_matrices=False)
    rel = s/s[0]
    rank = int((rel >= TOL).sum())
    gap = [float(rel[rank-1]), float(rel[rank]) if rank < len(rel) else None]
    return vt[rank:]/scales[None, :], rank, gap


def preference(column):
    """Higher = dropped first."""
    if getattr(column, 'lower', False):
        return (0, 0)
    return (3+len(column.summed), column.factors) if column.summed else (2, column.factors)


def reduce_rows(basis, order_cols):
    basis = basis.copy()
    pivots = []
    for r in range(basis.shape[0]):
        row = basis[r]
        j = next(c for c in order_cols if c not in pivots and abs(row[c]) > 1e-8*np.abs(row).max())
        pivots.append(j)
        basis[r] /= basis[r, j]
        for s in range(basis.shape[0]):
            if s != r:
                basis[s] -= basis[s, j]*basis[r]
    return basis, pivots


def describe(basis, pivots, columns, x):
    out = []
    for r, j in enumerate(pivots):
        terms = {c: -float(basis[r, c]) for c in range(len(columns)) if c != j and abs(basis[r, c]) > 1e-9}
        resid = x[:, j]-sum((v*x[:, c] for c, v in terms.items()), np.zeros(x.shape[0]))
        fr = {c: Fraction(v).limit_denominator(MAX_DENOMINATOR) for c, v in terms.items()}
        out.append(dict(dropped=columns[j].name,
                        equals={columns[c].name: str(fr[c]) for c in terms},
                        max_fraction_deviation=max((abs(v-float(fr[c])) for c, v in terms.items()), default=0.),
                        relative_residual=float(np.linalg.norm(resid)/max(np.linalg.norm(x[:, j]), 1e-300)),
                        involves_sum=bool(columns[j].summed or any(columns[c].summed for c in terms))))
    return out


def readable(rel):
    rhs = ' '.join(f"{'+' if not v.startswith('-') else '−'} {v.lstrip('-')} {n}" if v.lstrip('-') != '1'
                   else f"{'+' if not v.startswith('-') else '−'} {n}" for n, v in rel['equals'].items())
    return f"{rel['dropped']} = {rhs.lstrip('+ ') if rhs else '0'}"


def contexts(d, n):
    out = []
    for cid, p in models('development_n5' if n == 5 else 'development', d, n).items():
        out.append(dict(model_band_jets(build(p), grid(GRID[d], d).reshape(-1, d), JET_ORDER), case_id=cid))
    return out


def analyse(columns, data, order, f, rng, keep=None):
    """Drop identically zero columns, then find relations (among `keep` columns if given)."""
    idx = list(range(len(columns))) if keep is None else list(keep)
    if not idx:
        return [], [], [], [], 0, None
    x = rows_for([columns[c] for c in idx], data, order, f, rng, ROW_FACTOR*max(len(idx), 1))
    norms = np.sqrt(np.mean(x*x, axis=0))
    typical = np.median(norms[norms > 0]) if (norms > 0).any() else 1.
    zero = [idx[c] for c in range(len(idx)) if norms[c] <= ZERO_TOL*max(typical, 1.)]
    live = [c for c in range(len(idx)) if idx[c] not in zero]
    x = x[:, live]
    live_idx = [idx[c] for c in live]
    if not live_idx:
        return zero, [], live_idx, [], 0, None
    null, rank, gap = null_space(x)
    order_cols = sorted(range(len(live_idx)), key=lambda c: (preference(columns[live_idx[c]]), c), reverse=True)
    rels, pivots = [], []
    if null.shape[0]:
        basis, pivots = reduce_rows(null, order_cols)
        rels = describe(basis, pivots, [columns[c] for c in live_idx], x)
    kept = [c for k_, c in enumerate(live_idx) if k_ not in pivots]
    return zero, rels, live_idx, [live_idx[p] for p in pivots], rank, gap


def recheck(rels_cols, columns, data, order, f, rng):
    """Re-verify relations (dropped column index, {column index: Fraction}) on every row (no subsampling)."""
    if not rels_cols:
        return 0.
    used = sorted({c for d_, t in rels_cols for c in [d_, *t]})
    x = rows_for([columns[c] for c in used], data, order, f, rng)
    pos = {c: i for i, c in enumerate(used)}
    worst = 0.
    for d_, t in rels_cols:
        r = x[:, pos[d_]]-sum((float(v)*x[:, pos[c]] for c, v in t.items()), np.zeros(x.shape[0]))
        worst = max(worst, float(np.linalg.norm(r)/max(np.linalg.norm(x[:, pos[d_]]), 1e-300)))
    return worst


def named_columns(order, f):
    """Named forms of conventions v4 Section 3 (with single-state forms) for the group with fixed labels F."""
    F = bw.LABELS[:f]
    L = letters(order)
    out = []

    def add(label, fn, real=False):
        out.append(Named(label, 're', fn))
        if not real:
            out.append(Named(label, 'im', fn))
    G = bw.GREEK
    # two-state forms of each ordered pair of fixed labels; single-state forms of each fixed label
    for x, y in itertools.permutations(F, 2):
        if order == 2:
            for p in itertools.permutations(L):
                add(f'Q^{{{G[x]}{G[y]}}}_{{{"".join(p)}}}', lambda c, b, a, x=x, y=y, p=p: ms.form(c, 'Q2_ab', (b[x], b[y]), [a[t] for t in p]))
        if order == 3:
            for p in itertools.permutations(L):
                add(f'C^{{{G[x]}{G[y]}}}_{{{p[0]},{p[1]}{p[2]}}}', lambda c, b, a, x=x, y=y, p=p: ms.form(c, 'C_ab', (b[x], b[y]), [a[t] for t in p]))
                add(f'∂_{p[0]}Q^{{{G[x]}{G[y]}}}_{{{p[1]}{p[2]}}}', lambda c, b, a, x=x, y=y, p=p: ms.form(c, 'Q2_ab', (b[x], b[y]), [a[t] for t in p[1:]], (a[p[0]],)))
    for x in F:
        if order == 2:
            for p in itertools.permutations(L):
                add(f'Q^{G[x]}_{{{"".join(p)}}}', lambda c, b, a, x=x, p=p: ms.single_form(c, 'Q2', b[x], [a[t] for t in p]))
        if order == 3:
            for p in itertools.permutations(L):
                add(f'Q^{G[x]}_{{{p[0]},{p[1]}{p[2]}}}', lambda c, b, a, x=x, p=p: ms.single_form(c, 'Q3', b[x], [a[t] for t in p]))
                add(f'∂_{p[0]}Q^{G[x]}_{{{p[1]}{p[2]}}}', lambda c, b, a, x=x, p=p: ms.single_form(c, 'Q2', b[x], [a[t] for t in p[1:]], (a[p[0]],)))
    # three-state triple for each ordered triple of fixed labels
    if order == 3:
        for x, y, z in itertools.permutations(F, 3):
            for p in itertools.permutations(L):
                add(f'Tr[e^{{{G[x]}{G[y]}}}_{p[0]} e^{{{G[y]}{G[z]}}}_{p[1]} e^{{{G[z]}{G[x]}}}_{p[2]}]',
                    lambda c, b, a, x=x, y=y, z=z, p=p: ms.triple(c, b[x], b[y], b[z], *[a[t] for t in p]))
    # band sums over one label outside F, of forms in which it appears at least twice
    rest = lambda c, b: ms.others(c, *[b[t] for t in F])
    excl = ','.join(G[t] for t in F)
    s = bw.LABELS[f] if f < 4 else None
    if s and order == 2:
        for x in F:
            for p in itertools.permutations(L):
                add(f'Σ_{{{G[s]}∉{{{excl}}}}} Q^{{{G[x]}{G[s]}}}_{{{"".join(p)}}}',
                    lambda c, b, a, x=x, p=p: sum(ms.form(c, 'Q2_ab', (b[x], m), [a[t] for t in p]) for m in rest(c, b)))
    if s and order == 3:
        for x in F:
            for p in itertools.permutations(L):
                add(f'Σ_{{{G[s]}∉{{{excl}}}}} C^{{{G[x]}{G[s]}}}_{{{p[0]},{p[1]}{p[2]}}}',
                    lambda c, b, a, x=x, p=p: sum(ms.form(c, 'C_ab', (b[x], m), [a[t] for t in p]) for m in rest(c, b)))
                add(f'Σ_{{{G[s]}∉{{{excl}}}}} C^{{{G[s]}{G[x]}}}_{{{p[0]},{p[1]}{p[2]}}}',
                    lambda c, b, a, x=x, p=p: sum(ms.form(c, 'C_ab', (m, b[x]), [a[t] for t in p]) for m in rest(c, b)))
                add(f'Σ_{{{G[s]}∉{{{excl}}}}} ∂_{p[0]}Q^{{{G[x]}{G[s]}}}_{{{p[1]}{p[2]}}}',
                    lambda c, b, a, x=x, p=p: sum(ms.form(c, 'Q2_ab', (b[x], m), [a[t] for t in p[1:]], (a[p[0]],)) for m in rest(c, b)))
        for x, y in itertools.permutations(F, 2):
            for p in itertools.permutations(L):
                add(f'Σ_{{{G[s]}∉{{{excl}}}}} Tr[e^{{{G[x]}{G[y]}}}_{p[0]} e^{{{G[y]}{G[s]}}}_{p[1]} e^{{{G[s]}{G[x]}}}_{p[2]}]',
                    lambda c, b, a, x=x, y=y, p=p: sum(ms.triple(c, b[x], b[y], m, *[a[t] for t in p]) for m in rest(c, b)))
    return out


def span_map(columns, kept, named, data, order, f, rng):
    """Which kept words lie outside the span of the named columns; and which named columns lie outside
    the span of the kept words."""
    cols = [named[i] for i in range(len(named))]+[columns[c] for c in kept]
    x = rows_for(cols, data, order, f, rng, ROW_FACTOR*len(cols))
    norms = np.sqrt(np.mean(x*x, axis=0))
    live = [c for c in range(len(cols)) if norms[c] > ZERO_TOL*max(np.median(norms[norms > 0]), 1.)]
    x, cols = x[:, live], [cols[c] for c in live]
    n_named = sum(1 for c in cols if isinstance(c, Named))
    _, s, _ = np.linalg.svd(x/np.sqrt(np.mean(x*x, axis=0)), full_matrices=False)
    rank_all = int((s/s[0] >= TOL).sum())
    xn = x[:, :n_named]
    sn = np.linalg.svd(xn/np.sqrt(np.mean(xn*xn, axis=0)), compute_uv=False) if n_named else np.array([1.])
    rank_named = int((sn/sn[0] >= TOL).sum()) if n_named else 0
    xw = x[:, n_named:]
    sw = np.linalg.svd(xw/np.sqrt(np.mean(xw*xw, axis=0)), compute_uv=False) if xw.shape[1] else np.array([1.])
    rank_words = int((sw/sw[0] >= TOL).sum()) if xw.shape[1] else 0
    # greedy: words added one by one (shorter first) that raise the rank above the named span
    q, _ = np.linalg.qr(xn/np.sqrt(np.mean(xn*xn, axis=0))) if n_named else (np.zeros((x.shape[0], 0)), None)
    if n_named:
        u, sv, _ = np.linalg.svd(xn/np.sqrt(np.mean(xn*xn, axis=0)), full_matrices=False)
        q = u[:, sv/sv[0] >= TOL]
    outside = []
    order_w = sorted(range(n_named, len(cols)), key=lambda c: (cols[c].factors, c))
    for c in order_w:
        v = x[:, c]/np.linalg.norm(x[:, c])
        r = v-q@(q.T@v)
        if np.linalg.norm(r) > 1e-7:
            outside.append(cols[c].name)
            q = np.concatenate([q, (r/np.linalg.norm(r))[:, None]], axis=1)
    return dict(named_columns=n_named, rank_named=rank_named, rank_words=rank_words, rank_union=rank_all,
                words_outside_named_span=outside, named_outside_word_span=rank_all-rank_words)


def run(order, rng, data=None):
    """Rank test at one order; returns (report, kept columns per number of fixed labels, data)."""
    report = dict(order=order, grid=GRID, tol=TOL, groups={})
    data = data or {ds: contexts(*ds) for ds in DATASETS}
    bases = {}                   # f -> kept columns (objects) of the general data set
    for f in range(1, 5 if order <= 3 else 4):        # order 4 (Task E): up to three fixed bands
        F = bw.LABELS[:f]
        own = bw.word_columns(order, F)
        lower = []
        for size in range(1, f):
            for sub in itertools.combinations(F, size):
                lower.extend(Relabeled(c, dict(zip(bw.LABELS[:size], sub))) for c in bases.get(size, [])
                             if not isinstance(c, Relabeled))
        columns = lower+own
        g = dict(fixed=[bw.GREEK[b] for b in F], lower=len(lower), own=sum(1 for c in own if not c.summed),
                 summed=sum(1 for c in own if c.summed))
        # 1. general: 3D n = 5
        zero, rels, live, pivots, rank, gap = analyse(columns, data[GENERAL], order, f, rng)
        kept = [c for c in live if c not in pivots]
        g['general'] = dict(zero=[columns[c].name for c in zero], rank=rank, singular_gap=gap,
                            relations=rels, kept=len(kept))
        g['general']['recheck_all_rows'] = recheck(
            [(p, {next(c for c in live if columns[c].name == n): Fraction(v) for n, v in r['equals'].items()})
             for p, r in zip(pivots, rels)], columns, data[GENERAL], order, f, rng)
        bases[f] = [columns[c] for c in kept]
        # 2. special data sets, each among the columns kept after the previous ones
        keep_after = list(kept)
        for ds, tag in SPECIAL:
            if f > ds[1]:
                continue
            z, r_, lv, pv, rk, gp = analyse(columns, data[ds], order, f, rng, keep=keep_after)
            g[tag] = dict(zero=[columns[c].name for c in z], relations=r_, rank=rk, singular_gap=gp)
            keep_after = [c for c in keep_after if c not in pv and c not in z]
        special = {tag: g[tag] for _, tag in SPECIAL if tag in g}
        # named-form span map on the general data set
        named = named_columns(order, f) if order <= 3 else []   # B.2 names no fourth-order multi-state form
        if named:
            g['named_span'] = span_map(columns, kept, named, data[GENERAL], order, f, rng)
        report['groups'][''.join(bw.GREEK[b] for b in F)] = g
        print(f'order {order} group {g["fixed"]}: lower {g["lower"]} own {g["own"]} summed {g["summed"]}; '
              f'zero {len(g["general"]["zero"])}, rank {rank}, relations {len(rels)}, gap {gap}, kept {len(kept)}, '
              f'recheck {g["general"]["recheck_all_rows"]:.1e}; special ' +
              str({t: len(v['relations']) for t, v in special.items()}) +
              (f"; named {g['named_span']['rank_named']}, words outside named {len(g['named_span']['words_outside_named_span'])}, "
               f"named outside words {g['named_span']['named_outside_word_span']}" if 'named_span' in g else ''), flush=True)
    for g in report['groups'].values():
        for key in ['general']+[t for _, t in SPECIAL]:
            if key in g:
                for r in g[key]['relations']:
                    r['readable'] = readable(r)
    write(HERE/'results'/f'words_rank_{order}.json', report)
    return report, bases, data


def main():
    orders = [int(a) for a in sys.argv[1:]] or [1, 2, 3]
    rng = np.random.default_rng(20261106)
    for order in orders:
        run(order, rng)


if __name__ == '__main__':
    main()
