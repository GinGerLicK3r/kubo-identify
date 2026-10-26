"""Phase 3a Task D: which named forms span each word group (ranks of named subsets).

python named_basis.py   (from this folder; writes results/named_basis.json)

For the groups (nu), (nu, gamma), (nu, gamma, mu) at orders 2 and 3, on the general data set (3D n = 5),
the rank of growing sets of named columns (words_rank.named_columns, selected by name) is compared with the
rank of the full word group (all words of the group and of its subgroups, words_rank_<order>.json 'kept').
"""
import re
import numpy as np
from common import HERE, read, write
import words_rank as wr
import word_algebra as wa
from qgeom.geometry import band_words as bw

single = re.compile(r'^(Re|Im)\[(∂_.)?Q\^[νγμ]_')
SUBSETS = {
    2: [('single-state Q^α', lambda n: bool(single.match(n))),
        ('+ two-state Q^{αβ}', lambda n: 'Q^{' in n and 'Σ' not in n),
        ('+ band sums Σ Q^{αμ}', lambda n: 'Σ' in n)],
    3: [('single-state Q^α_{a,ij}, ∂Q^α', lambda n: bool(single.match(n))),
        ('+ C^{αβ}', lambda n: n.startswith(('Re[C^', 'Im[C^'))),
        ('+ ∂Q^{αβ}', lambda n: re.match(r'^(Re|Im)\[∂_.Q\^\{', n) is not None),
        ('+ triple', lambda n: n.startswith(('Re[Tr[e', 'Im[Tr[e'))),
        ('+ band sums of C^{αμ}, C^{μα}, ∂Q^{αμ}', lambda n: 'Σ' in n and 'Tr[e' not in n),
        ('+ band sums of the triple', lambda n: 'Σ' in n and 'Tr[e' in n)],
}


def run_group(order, f, data, rng, kept_rank):
    named = wr.named_columns(order, f)
    x = wr.rows_for(named, data, order, f, rng, wr.ROW_FACTOR*len(named))
    sc = np.sqrt(np.mean(x*x, axis=0))
    out, chosen = [], []
    for label, pick in SUBSETS[order]:
        chosen += [c for c, col in enumerate(named) if pick(col.name) and c not in chosen]
        sub = x[:, chosen]/np.maximum(sc[chosen], 1e-300)
        s = np.linalg.svd(sub, compute_uv=False) if chosen else np.array([0.])
        r = int((s/s[0] >= wr.TOL).sum()) if s[0] > 0 else 0
        out.append(dict(subset=label, columns=len(chosen), rank=r))
    return dict(named_ranks=out, word_group_rank=kept_rank)


def unsummed(order, f, data, rng):
    """Words with no band sum (labels within F) against the named forms with no band sum."""
    F = bw.LABELS[:f]
    keys = [k for k in wa.library(order, F) if all(b in F for b, _ in k)]
    words = [bw.Column(k, p, F) for k in keys for p in (('re',) if bw.reverse(k) == k else ('re', 'im'))]
    named = [c for c in wr.named_columns(order, f) if 'Σ' not in c.name]
    cols = named+words
    x = wr.rows_for(cols, data, order, f, rng, wr.ROW_FACTOR*len(cols))
    sc = np.sqrt(np.mean(x*x, axis=0))
    live = sc > 1e-12*np.median(sc[sc > 0])
    xs = np.where(live, x/np.where(live, sc, 1.), 0.)
    rk = lambda m: int((np.linalg.svd(m, compute_uv=False)/max(np.linalg.svd(m, compute_uv=False)[0], 1e-300) >= wr.TOL).sum()) if m.shape[1] else 0
    nn = len(named)
    r_named, r_words, r_all = rk(xs[:, :nn]), rk(xs[:, nn:]), rk(xs)
    u, sv, _ = np.linalg.svd(xs[:, :nn], full_matrices=False)
    q = u[:, sv/sv[0] >= wr.TOL]
    outside = []
    for c in sorted(range(nn, len(cols)), key=lambda c: (cols[c].factors, c)):
        if not live[c]:
            continue
        v = xs[:, c]/np.linalg.norm(xs[:, c])
        r = v-q@(q.T@v)
        if np.linalg.norm(r) > 1e-7:
            outside.append(cols[c].name)
            q = np.concatenate([q, (r/np.linalg.norm(r))[:, None]], axis=1)
    return dict(rank_unsummed_named=r_named, rank_unsummed_words=r_words, rank_union=r_all,
                words_outside_unsummed_named=outside)


def main():
    rng = np.random.default_rng(20261111)
    data = wr.contexts(*wr.GENERAL)
    report = {}
    for order in (2, 3):
        groups = read(HERE/'results'/f'words_rank_{order}.json')['groups']
        for f in (1, 2, 3):
            key = ''.join(bw.GREEK[b] for b in bw.LABELS[:f])
            r = run_group(order, f, data, rng, groups[key]['general']['rank'])
            if order == 3 and f >= 2:
                r['unsummed'] = unsummed(order, f, data, rng)
                print('   unsummed:', {k: v for k, v in r['unsummed'].items() if k != 'words_outside_unsummed_named'},
                      r['unsummed']['words_outside_unsummed_named'][:6], flush=True)
            report[f'order {order} {key}'] = r
            print(order, key, 'word rank', r['word_group_rank'], [(o['subset'], o['rank']) for o in r['named_ranks']], flush=True)
    write(HERE/'results'/'named_basis.json', report)


if __name__ == '__main__':
    main()
