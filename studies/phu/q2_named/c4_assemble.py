"""Phase 4b Task C4: the assembled pair-resolved order-q² integrand as an index expression, verified against the labels.

python c4_assemble.py -> results/c4_result.md, results/c4_assemble.json

Written form. For a block with energy monomial M and stabilizer S (the slot exchanges among (ij), (hk), (ij)(hk) that map M to
itself), the canonical column is the projection P_S X of a raw trace X. Contracted with q^h q^k (symmetric in hk),
  (1/|S|) Σ_{g} sign(g) g·[M P_S X] q^h q^k = (2/|S|) [M X − (i ↔ j)] q^h q^k,
so each canonical term c × (P_S X) is written as (2c/|S|) M X / (ε^γ − ε^ν)², and the whole integrand as
  Y^{νγ}_{ij,hk} q^h q^k = { Σ_terms (2c/|S|) M X / (ε^γ − ε^ν)² } q^h q^k − (i ↔ j),
with the band sums of the monomial (μ, and λ ≠ μ) and the internal sums of X written out. The stored label is the symmetric
tensor Y_{ij,hk} (manuscript Eq. (23), labels.py), Y(q) ∋ Y_{ij,hk} q^h q^k (Einstein sum).
Check: the written form, evaluated literally (raw traces, every (h, k), the explicit − (i ↔ j)), against the label
contracted with random u^h u^k, on PHU_F3 (3D n = 5), PHU_S6 (3D n = 6), PHU_S3 (2D n = 6): 3 random ordered pairs
per model, every i < j, 8 points (a literal, unvectorized evaluation, so the sample is small).
"""
import itertools
from collections import Counter
import numpy as np
from common4b import HERE, models, build, read, write, log
import census_tools as ct
import blocks as bk
import named_columns as nc
import translate as tr
import named_result as nr
from labels import jet_context, pair_coefficients, multisets  # noqa: E402

LET = bk.LET


def raw_columns(b, n):
    """(projected, raw) column lists in the canonical order (as translate.ordered_columns)."""
    rawc, items = nc.columns(b['fixed'], b['letters'], n, tr.cap_of(b))
    proj, raw, seen = [], [], set()
    for c in rawc:
        s = tr.combine(bk.symmetrize(c, b))
        k = (s.key(), s.part)
        if k in seen:
            continue
        seen.add(k)
        proj.append(s)
        raw.append(c)
    return proj, raw


def written_terms():
    canon = read(HERE/'results'/'translate_3D_n6.json')
    by_name = {b['name']: b for b in bk.blocks()}
    out = []
    for r in canon['blocks']:
        b = by_name[r['block']]
        if not r.get('terms'):
            continue
        proj, raw = raw_columns(b, 6)
        for t in r['terms']:
            from fractions import Fraction
            c = Fraction(t['fraction'])*2/len(b['stab'])
            out.append(dict(block=b, coef=c, raw=raw[t['index']], name=raw[t['index']].display()))
    return out


def written_value(data, model, nu, ga, ax_ijhk, terms):
    """Σ_terms coef × M X / Δ² at letters (i, j, h, k) = axes, without any symmetrization (one image)."""
    n = data.n
    others = [m for m in range(n) if m not in (nu, ga)]
    ax_of = dict(zip(LET, ax_ijhk))
    eps = data.eps[model]
    inv_d2 = 1/(eps[ga, 0]-eps[nu, 0])**2
    tot = np.zeros(data.pts)
    for t in terms:
        b = t['block']
        extra = [l for l in b['fixed'] if l in ('mu', 'la')]
        chs = [()] if not extra else [(m,) for m in others] if len(extra) == 1 else \
            [(m, l) for m in others for l in others if l != m]
        for ch in chs:
            bands = dict(nu=nu, ga=ga, **dict(zip(extra, ch)))
            blk = ct.Blocks(data, b['fixed'], b['letters'], np.array([model]), np.array([[bands[l] for l in b['fixed']]]),
                            np.array([[ax_of[x] for x in b['letters']]]))
            E = np.ones(data.pts)
            for f in b['monomial']:
                E = E*nr._energy(data, model, f, bands, ax_of)
            tot = tot+float(t['coef'])*E*t['raw'].values(blk)*inv_d2
    return tot


def render(t):
    b = t['block']
    M = bk.render_monomial(b['monomial'])
    pre = ''
    if 'la' in b['fixed']:
        pre = 'Σ_{μ∉{ν,γ}} Σ_{λ∉{ν,γ,μ}} '
    elif 'mu' in b['fixed']:
        pre = 'Σ_{μ∉{ν,γ}} '
    name = t['name']
    for k, v in ct.GREEK.items():
        name = name.replace('⟨'+k+'⟩', v)
    name = name.replace('Σ_{σ,τ∉{ν,γ}}', 'Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}}')
    energy = '' if M == '(ε^γ − ε^ν) (ε^γ − ε^ν)' else M.replace('(ε^γ − ε^ν) (ε^γ − ε^ν)', '')
    return pre, energy, name


def main():
    terms = written_terms()
    rng = np.random.default_rng(20261290)
    sets = models()
    checks = {}
    for case in ('PHU_F3', 'PHU_S6', 'PHU_S3'):
        p = sets[case]
        d, n = p['dimension'], p['bands']
        k = rng.uniform(-np.pi, np.pi, (8, d))
        data = nr.DataK([p], k)
        ctx = jet_context(build(p), k, 3)
        worst = 0.
        prs = list(itertools.permutations(range(n), 2))
        for nu, ga in [prs[t] for t in rng.choice(len(prs), 3, replace=False)]:
            Y2 = pair_coefficients(ctx, nu, ga, 2)[2]           # (pts, d, d, multisets): symmetric tensor components
            u = rng.normal(size=d)
            ms = multisets(d, 2)
            lab = sum((1 if h == kk else 2)*u[h]*u[kk]*Y2[..., t].real for t, (h, kk) in enumerate(ms))   # (pts, d, d)
            for i in range(d):
                for j in range(i+1, d):
                    w = sum(u[h]*u[kk]*(written_value(data, 0, nu, ga, (i, j, h, kk), terms) -
                                        written_value(data, 0, nu, ga, (j, i, h, kk), terms))
                            for h in range(d) for kk in range(d))
                    worst = max(worst, float(np.abs(w-lab[:, i, j]).max()/max(np.abs(lab).max(), 1e-300)))
        checks[case] = worst
        log(f'{case}: written form (literal) vs label contracted with u^h u^k: {worst:.1e}')
    lines = ['# The order-q² pair-resolved interband integrand in named invariants (Phase 4b, C4)', '',
             'Y^{νγ}_{ij,hk} q^h q^k = { Σ of the terms below } q^h q^k − (i ↔ j)', '',
             'Each line: coefficient, energy factor (over (ε^γ − ε^ν)², written as a power of (ε^γ − ε^ν)), band sums, '
             'geometric form. Dummy letters h, k are contracted with q^h q^k. Source: translate_3D_n6.json (canonical, '
             'frozen 425fcd4); check: ' + ', '.join(f'{c} {v:.1e}' for c, v in checks.items()) + '.', '']
    cur = None
    for t in terms:
        pre, energy, name = render(t)
        bname = t['block']['name']
        if bname != cur:
            cur = bname
            lines += ['', f'### energy factor {bname} / (ε^γ − ε^ν)²', '']
        lines.append(f"- {str(t['coef']):>6}  {pre}{name}")
    (HERE/'results'/'c4_result.md').write_text('\n'.join(lines)+'\n')
    write(HERE/'results'/'c4_assemble.json', dict(checks=checks, terms=len(terms),
                                                  by_block=dict(Counter(t['block']['name'] for t in terms))))


if __name__ == '__main__':
    main()
