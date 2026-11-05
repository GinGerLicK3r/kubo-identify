"""Phase 4b Task F5 (reduced): intrinsic or extrinsic, for every named term of the canonical result.

python f5_intrinsic.py -> results/f5_intrinsic.json, log results/log_f5_intrinsic.txt

Definition (conventions v13 Section 3, the user's): intrinsic = obtainable by an explicit covariant construction from the
intrinsic data g^{αβ}, Ω^{αβ} of all pairs (hence g^α, Ω^α) and their derivatives.
Library per energy block (fixed bands of the block, its free letters, projected like the block's columns), in the spirit of
the Phase 4a Task F libraries L1 and L2:
  count 2: g, Ω of the bands and pairs; count 3: ∂g, ∂Ω of the bands and pairs; count 4: ∂∂g, ∂∂Ω and products of two
  second-order intrinsic forms; with unit-weight internal sums over the other bands of the pair forms (∂g^{xσ}, products
  sharing σ), within the option C budget of the block.
**Reduction against the specification (budget):** the inverse-metric contractions of Phase 4a L2 (Γ (g^κ)^{-1} Γ, flagged)
are left out at count 4. In 4a they make the L2 libraries about 4 000-20 000 columns per group and the run about 25 min per data
set, above the 30-minute Task F budget. At count 3 and count 2 nothing is left out (no product or contraction exists there).
So at count 4 "not in the library" means "not in L2 without the inverse-metric contractions"; Phase 4a Task F found the loop
traces outside the full L3 for n >= 3.
For each named term: relative residual r against the library (r <= 1e-10: intrinsic; r = 1 to roundoff: orthogonal to it;
otherwise: mixed). For each block: whether the split of its coefficient into the span of its intrinsic terms and the span of
its other terms is canonical (the two spans meet only in 0), and the size of the intrinsic projection of the non-intrinsic
terms. Rows: 3D n = 5 development models (PHU_F3, F4, D6), 3.5 rows per column, grid N = 4.
"""
import itertools
import math
import numpy as np
from common4b import HERE, models, write, log
import census_tools as ct
import blocks as bk
import named_columns as nc
import named_result as nr
import translate as tr

S1, S2 = nc.S1, nc.S2
INTRINSIC_KINDS = {'g', 'Ω', '∂g', '∂Ω', '∂∂g', '∂∂Ω', 'g2', 'Ω2', '∂g2', '∂Ω2', '∂∂g2', '∂∂Ω2'}


def library(b, n):
    F, L = b['fixed'], b['letters']
    c = len(L)
    cap = tr.cap_of(b)
    bld = nc.Builder(F, L)
    pairs = list(itertools.combinations(F, 2))
    for x in F:
        for kind, g, real, ex, nm in nc.SINGLE[c]:
            if kind in INTRINSIC_KINDS:
                for s in nc.placements(L, g):
                    bld.add(1, ex(x, s), real, nm(x, s))
    for x, y in pairs:
        for kind, g, real, ex, nm in nc.PAIR2[c]:
            for s in nc.placements(L, g):
                bld.add(2, ex(x, y, s), real, nm(x, y, s))
    if cap >= 1 and n-len(F) >= 1:
        for x in F:
            for kind, g, real, ex, nm in nc.PAIR2[c]:
                for s in nc.placements(L, g):
                    bld.add(6, ex(x, S1, s), real, nm(x, S1, s), (S1,))
    if c == 4:
        nc.products(bld, nc.second_order_objects(F, pairs), 2, lambda ku, kv: True)
        if cap >= 1 and n-len(F) >= 1:
            objs = nc.second_order_objects((S1,), [(x, S1) for x in F])
            nc.products(bld, objs, 6, lambda ku, kv: S1 in ku[1:] and S1 in kv[1:] and nc.has_F(ku[1:]+kv[1:], F), (S1,))
        if cap >= 2 and n-len(F) >= 2:
            objs = nc.second_order_objects((), [(x, S1) for x in F]+[(x, S2) for x in F]+[(S1, S2)])
            nc.products(bld, objs, 6, lambda ku, kv: {S1, S2} <= set(ku[1:]) | set(kv[1:]) and set(ku[1:]) & {S1, S2}
                        and set(kv[1:]) & {S1, S2} and nc.has_F(set(ku[1:]) | set(kv[1:]), F), (S1, S2))
    out, seen = [], set()
    for col in bld.cols:
        s = tr.combine(bk.symmetrize(col, b))
        k = (s.key(), s.part)
        if k not in seen:
            seen.add(k)
            out.append(s)
    return out


def orth(X, tol=1e-9):
    if X.shape[1] == 0:
        return X
    Xn = X/np.maximum(np.linalg.norm(X, axis=0), 1e-300)
    U, s, _ = np.linalg.svd(Xn, full_matrices=False)
    return U[:, s > tol*max(s.max(), 1e-300)]


def main():
    fh = open(HERE/'results'/'log_f5_intrinsic.txt', 'w')
    say = lambda s: log(s, fh)
    rng = np.random.default_rng(20261310)
    result = nr.load(HERE/'results'/'translate_3D_n6.json', 6)
    ps = [p for p in models(dimension=3, bands=5).values() if p['category'] != 'small_gap'][:3]
    data = ct.Data(ps, 4, order=4)
    out = dict(models=[p['case_id'] for p in ps], reduction='count 4 without the inverse-metric contractions', blocks={})
    for b, terms in result:
        lib = library(b, data.n)
        nb = max(tr.MIN_BLOCKS, math.ceil(tr.ROWFAC*(len(lib)+len(terms))/data.pts))
        blk = data.blocks(b['fixed'], b['letters'], rng, nb)
        sp = ct.Span(blk.rows)
        sp.add_cols(lib, blk)
        Q = sp.Q
        res = []
        T = ct.evaluate([col for _, col in terms], blk)
        for (c, col), x in zip(terms, T.T):
            nx = np.linalg.norm(x)
            r = float(np.linalg.norm(x-Q@(Q.T@x))/nx) if nx else 0.
            cls = 'intrinsic' if r <= 1e-10 else ('extrinsic (orthogonal to the library)' if r >= 1-1e-10 else 'mixed')
            res.append(dict(term=col.display(), coefficient=str(c), residual=r, classification=cls))
        intr = [t for t, rr in enumerate(res) if rr['classification'] == 'intrinsic']
        other = [t for t in range(len(res)) if t not in intr]
        Uo = orth(T[:, other])
        inter = 0
        if Uo.shape[1]:
            s = np.linalg.svd(Q.T@Uo, compute_uv=False)
            inter = int((s > 1-1e-8).sum())
        G = T@np.array([float(c) for c, _ in terms])
        G_other = T[:, other]@np.array([float(terms[t][0]) for t in other]) if other else np.zeros(blk.rows)
        proj = float(np.linalg.norm(Q@(Q.T@G_other))/max(np.linalg.norm(G_other), 1e-300)) if other else 0.
        out['blocks'][b['name']] = dict(library_columns=len(lib), library_rank=int(Q.shape[1]), rows=blk.rows, terms=res,
                                        intrinsic_terms=len(intr), other_terms=len(other),
                                        intersection_of_spans=inter, canonical_split=inter == 0,
                                        intrinsic_fraction_of_the_other_part=proj,
                                        block_norm=float(np.linalg.norm(G)))
        say(f"{b['name']}: library {len(lib)} -> rank {Q.shape[1]}; intrinsic {len(intr)}, other {len(other)} "
            f"({', '.join(sorted({r['classification'] for r in res}))}); spans meet in {inter}; intrinsic part of the other "
            f"terms {proj:.2e}")
        write(HERE/'results'/'f5_intrinsic.json', out)


if __name__ == '__main__':
    main()
