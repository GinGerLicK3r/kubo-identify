"""Phase 5 Task H1: the pair-resolved correction written out in full, checked literally against the labels.

python h1_present.py -> results/h1_written.md, results/h1_present.json

Source: the canonical correction, results/translate_3D_n6.json (frozen 75624c0). Conventions of the written form:
- free letters i, j (current vertices); dummy letters h, k contracted with q^h q^k; energy factors first; band sums explicit.
- For a block with energy monomial M (over (ε^γ − ε^ν)²) and stabilizer S, the canonical term c × (P_S X) contributes,
  contracted with q^h q^k, (2c/|S|) M X − (2c/|S|) M′ X′, where M′, X′ are M, X with the letters i and j exchanged
  (q2_named/c4_assemble.py). **Both are written** (no "(i ↔ j)" shorthand). Where X′ = −X identically (checked numerically
  on random points of two models), the two are merged into one term with coefficient 4c/|S|; where X′ = +X they would
  cancel (reported if it happens). Nothing else is merged or dropped (total-derivative terms are kept).
- Two presentations: (a) per Phase 4b monomial (v^ν, v^γ, v^μ and ∂∂ε^ν, ∂∂ε^γ separately; term by term addable to the
  Phase 4b result); (b) grouped: velocities and accelerations as differences, (v^γ_x − v^ν_x), (v^μ_x − v^ν_x),
  (∂∂ε^γ − ∂∂ε^ν), using the coefficients of the v^γ, v^μ, ∂∂ε^γ blocks. (b) holds if G_{v^ν} = −(G_{v^γ} + Σ_μ G_{v^μ}) and
  G_{∂∂ε^ν} = −G_{∂∂ε^γ} for the named coefficients: checked numerically here (Task C showed it for the labels).
Checks: (a) and (b), evaluated literally term by term (raw traces, every (h, k), the partner terms as written), against
the correction labels contracted with random u^h u^k, on PHU_F3 (3D n = 5), PHU_S6 (3D n = 6), PHU_S3 (2D n = 6, Chern):
3 random ordered pairs per model, every i < j, 8 random points.
"""
import itertools
from collections import Counter
from fractions import Fraction
import numpy as np
from common5 import HERE, RESULTS, models, build, read, write, log
import frozen5
frozen5.use('correction')
import census_tools as ct  # noqa: E402
import blocks as bk  # noqa: E402
import named_result as nr  # noqa: E402
import c4_assemble as ca  # noqa: E402
import correction as cr  # noqa: E402
from labels import jet_context, multisets  # noqa: E402

ca.HERE = HERE
LET = bk.LET
SWAP = dict(i='j', j='i')


def swap_text(s):
    return s.translate(str.maketrans('ij', 'ji'))


def energy_text(b, swap=False):
    """Energy factor of a block over (ε^γ − ε^ν)², written over (ε^γ − ε^ν)."""
    M = [f for f in b['monomial']]
    rest = list(M)
    rest.remove(('w', 'ga'))
    f = rest[0]
    if f == ('w', 'ga'):
        return '', 'factor 1'
    if f[0] == 'w':
        return '((ε^μ − ε^ν)/(ε^γ − ε^ν)) ', '(ε^μ − ε^ν)/(ε^γ − ε^ν)'
    s = bk.render_monomial((f,))
    if swap:
        s = swap_text(s)
    return f'({s}/(ε^γ − ε^ν)) ', s


def entries():
    """Written terms per block: dict(block, coef, raw, swap (bool: letters i, j exchanged), name)."""
    terms = ca.written_terms()
    return terms


def single_value(data, model, nu, ga, ax, t, swap):
    a = (ax[1], ax[0], ax[2], ax[3]) if swap else ax
    return ca.written_value(data, model, nu, ga, a, [t])


def partner_sign(t, rng):
    """+1 if X′ = X, −1 if X′ = −X (M′ X′ against M X at the swapped letters), 0 otherwise."""
    vals = []
    for case in ('PHU_F3', 'PHU_S1'):
        p = models()[case]
        d, n = p['dimension'], p['bands']
        k = rng.uniform(-np.pi, np.pi, (4, d))
        data = nr.DataK([p], k)
        for _ in range(6):
            ax = tuple(int(x) for x in rng.integers(0, d, 4))
            nu, ga = [int(x) for x in rng.choice(n, 2, replace=False)]
            a = single_value(data, 0, nu, ga, ax, dict(t, coef=1), False)
            b = single_value(data, 0, nu, ga, ax, dict(t, coef=1), True)
            vals.append((a, b))
    A = np.concatenate([a for a, _ in vals])
    B = np.concatenate([b for _, b in vals])
    s = max(np.abs(A).max(), 1e-300)
    if np.abs(A+B).max() <= 1e-12*s:
        return -1
    if np.abs(A-B).max() <= 1e-12*s:
        return 1
    return 0


def literal_check(written, rng, cases=('PHU_F3', 'PHU_S6', 'PHU_S3')):
    """written: list of (coef, t, swap); against the correction labels contracted with u^h u^k."""
    out = {}
    sets = models()
    for case in cases:
        p = sets[case]
        d, n = p['dimension'], p['bands']
        k = rng.uniform(-np.pi, np.pi, (8, d))
        data = nr.DataK([p], k)
        ctx = jet_context(build(p), k, 3)
        prs = list(itertools.permutations(range(n), 2))
        worst = 0.
        for nu, ga in [prs[t] for t in rng.choice(len(prs), 3, replace=False)]:
            C = cr.pair_coefficients(ctx, nu, ga, 'difference', 2)[2].real
            u = rng.normal(size=d)
            ms = multisets(d, 2)
            lab = sum((1 if h == kk else 2)*u[h]*u[kk]*C[..., c] for c, (h, kk) in enumerate(ms))
            for i in range(d):
                for j in range(i+1, d):
                    w = 0.
                    for h in range(d):
                        for kk in range(d):
                            w = w+u[h]*u[kk]*sum(float(c)*single_value(data, 0, nu, ga, (i, j, h, kk), dict(t, coef=1), sw)
                                                 for c, t, sw in written)
                    worst = max(worst, float(np.abs(w-lab[:, i, j]).max()/max(np.abs(lab).max(), 1e-300)))
        out[case] = worst
        log(f'  {case}: literal written form vs label: {worst:.1e}')
    return out


def content(t):
    b = t['block']
    labs = t['raw'].labels() | set(t['raw'].summed) | {l for l in b['fixed']}
    return len(labs | {'nu', 'ga'})


def main():
    rng = np.random.default_rng(20261170)
    terms = entries()
    written = []                    # (coef, t, swap)
    merged = cancelled = 0
    for t in terms:
        s = partner_sign(t, rng)
        if s == -1:
            written.append((2*t['coef'], t, False))
            merged += 1
        elif s == 1:
            cancelled += 1
        else:
            written.append((t['coef'], t, False))
            written.append((-t['coef'], t, True))
    log(f'written terms (form a): {len(written)} from {len(terms)} canonical terms; merged partners {merged}; cancelled {cancelled}')
    checks_a = literal_check(written, np.random.default_rng(20261171))
    # form (b): velocity and acceleration differences
    by_block = {}
    for c, t, sw in written:
        by_block.setdefault(t['block']['name'], []).append((c, t, sw))
    grouped = []
    for c, t, sw in written:
        f = [x for x in t['block']['monomial'] if x != ('w', 'ga')]
        f = f[0] if f else ('w', 'ga')
        if f[0] == 'd' and f[1] == 'nu':
            continue                            # absorbed by the differences
        kind = 'plain'
        if f[0] == 'd' and f[1] in ('ga', 'mu'):
            kind = 'difference'                 # (∂ε^γ − ∂ε^ν) or (∂ε^μ − ∂ε^ν)
        grouped.append((c, t, sw, kind))

    def grouped_written():
        out = []
        for c, t, sw, kind in grouped:
            out.append((c, t, sw))
            if kind == 'difference':
                b = t['block']
                f = [x for x in b['monomial'] if x != ('w', 'ga')][0]
                nb = dict(b, monomial=tuple(sorted((('w', 'ga'), ('d', 'nu', f[2])))))
                out.append((-c, dict(t, block=nb), sw))
        return out
    checks_b = literal_check(grouped_written(), np.random.default_rng(20261172))
    # the markdown
    lines = ['# The conserved-current correction to the order-q² interband summand, pair-resolved (Phase 5, H1)', '',
             'Correction (conserved minus midpoint current) to the order-q² term of the (ν, γ) summand S_{νγ}, contracted '
             'with q^h q^k: the sum of every term below, times q^h q^k (Einstein sum over h, k). ν occupied, γ unoccupied; '
             'μ runs over the bands other than ν, γ; σ, τ are internal sums with their exclusions written out. '
             '"Tr[e e e]" is the triple, "Tr[e e e e]" the four-point loop J7, "Tr[e e ∂e]" the three-point loop J6, '
             '"Tr[∂e ∂e]" the two-point loop J4 (no names yet; conventions Section 3b). Every term is real.', '',
             'Checks (literal evaluation of exactly these terms against the correction labels): form (a) '
             + ', '.join(f'{k} {v:.1e}' for k, v in checks_a.items()) + '; form (b) '
             + ', '.join(f'{k} {v:.1e}' for k, v in checks_b.items()) + '.', '']

    def fmt(c):
        c = Fraction(c)
        return ('+ ' if c > 0 else '− ')+str(abs(c))

    def line(c, t, sw, diff=None):
        b = t['block']
        pre = 'Σ_{μ∉{ν,γ}} ' if 'mu' in b['fixed'] else ''
        e, _ = energy_text(b, sw)
        if diff:
            e = '((' + diff + ')/(ε^γ − ε^ν)) '
        _, _, name = ca.render(t)
        if sw:
            name = swap_text(name)
        return f'  {fmt(c)} {pre}{e}{name}'
    lines += ['## (a) Per energy monomial (the Phase 4b blocks; addable term by term to the Phase 4b result)', '']
    cur = None
    for c, t, sw in written:
        nm = t['block']['name']
        if nm != cur:
            cur = nm
            lines += ['', f'**{energy_text(t["block"])[1]}** (Phase 4b block "{nm}" over (ε^γ − ε^ν)²)', '']
        lines.append(line(c, t, sw))
    lines += ['', '## (b) Grouped: velocities and accelerations as differences', '']
    cur = None
    for c, t, sw, kind in grouped:
        nm = t['block']['name']
        diff = None
        if kind == 'difference':
            f = [x for x in t['block']['monomial'] if x != ('w', 'ga')][0]
            a = bk.render_monomial((f,))
            bnu = bk.render_monomial((('d', 'nu', f[2]),))
            if sw:
                a, bnu = swap_text(a), swap_text(bnu)
            diff = f'{a} − {bnu}'
        if nm != cur:
            cur = nm
            if kind == 'difference':
                f0 = [x for x in t['block']['monomial'] if x != ('w', 'ga')][0]
                head = f"({bk.render_monomial((f0,))} − {bk.render_monomial((('d', 'nu', f0[2]),))})/(ε^γ − ε^ν)"
            else:
                head = energy_text(t['block'])[1]
            lines += ['', f'**{head}**', '']
        lines.append(line(c, t, sw, diff))
    (RESULTS/'h1_written.md').write_text('\n'.join(lines)+'\n')
    cnt = Counter(t['block']['name'] for t in terms)
    out = dict(source='results/translate_3D_n6.json', canonical_terms=len(terms), written_terms_a=len(written),
               written_terms_b=len(grouped_written()), merged_partners=merged, cancelled_partners=cancelled,
               literal_check_a=checks_a, literal_check_b=checks_b, terms_per_block=dict(cnt),
               state_content=dict(Counter({2: 'two-state', 3: 'three-state', 4: 'four-state'}[content(t)] for t in terms)))
    canon = read(RESULTS/'translate_3D_n6.json')
    out['terms_by_item'] = dict(Counter(str(x['item']) for r in canon['blocks'] for x in r.get('terms', [])))
    write(RESULTS/'h1_present.json', out)
    log(f'H1: {out}')


if __name__ == '__main__':
    main()
