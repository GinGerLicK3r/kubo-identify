"""Phase 4b Task F2: collapsed computational forms of the internal band sums of the canonical result (option C,
conventions v13 Section 5), each checked numerically. These forms are NOT invariants (they contain the complement projector
𝕀 − P^ν − P^γ − …, and H for an energy weight); they stand next to the invariant forms.

python f2_forms.py -> results/f2_forms.json

Rule (band selection, conventions Section 3): for distinct a, b and a summed band τ ∉ X (X the excluded bands, a, b ∈ X),
  Σ_{τ∉X} e^{aτ}_x e^{τb}_y = P^a ∂_xP^a (𝕀 − Σ_{c∈X} P^c) ∂_yP^b P^b,
since e^{aτ}_x e^{τb}_y = −P^a ∂_xP^τ P^τ ∂_yP^b P^b and P^a ∂_xP^τ P^τ = −P^a ∂_xP^a P^τ. With an energy weight ε^τ − ε^ν,
  Σ_{τ∉X} (ε^τ − ε^ν) e^{aτ}_x e^{τb}_y = P^a ∂_xP^a (𝕀 − Σ_{c∈X} P^c)(H − ε^ν) ∂_yP^b P^b
(the complement commutes with H). Applied to:
  (i) every double internal sum Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} of a four-point loop (one sum removed, the other kept);
  (ii) every single internal sum of a four-point loop next to the explicit μ of a weighted block (Σ_{σ∉{ν,γ,μ}});
  (iii) every unit-weight single sum Σ_{σ∉{ν,γ}} of a triple;
  (iv) every energy-weighted triple Σ_{μ∉{ν,γ}} (ε^μ − ε^ν) Tr[e e e] (weight of the monomial, written as an internal sum);
  (v) the four-state block Σ_μ Σ_{λ∉{ν,γ,μ}} (ε^μ − ε^ν)(ε^λ − ε^ν) J7: the λ sum collapsed with its weight, μ kept.
Weighted sums of ∂(triple) and of J6 traces have no such single-trace form: the derivative acts on the summed projector
(P^μ ∂P^μ), or the velocity weight v^μ needs Σ_μ P^μ ∂H P^μ, which is not a product of complements. They are reported as such.
Rows: 3D n = 6 development model PHU_S6 (and PHU_S1, 2D n = 6), 40 random (band, letter) blocks, grid N = 4 (3D), 6 (2D).
"""
import re
import numpy as np
from common4b import HERE, models, write, log
import census_tools as ct
import named_result as nr
from qgeom.geometry import multistate_invariants as mi, dipole_loops as dl

G2L = {'ν': 'nu', 'γ': 'ga', 'μ': 'mu', 'λ': 'la', 'σ': 's1', 'τ': 's2'}


def parse(name):
    """Bands and letters of a loop or triple named Tr[e^{ab}_x e^{bc}_y …] (no derivatives inside)."""
    links = re.findall(r'e\^\{(.)(.)\}_(.)', name)
    return [G2L[a] for a, _, _ in links], [x for _, _, x in links]


def e(a, b, x):
    return dl.e_op(a, b, x)


def collapsed(bands, lets, tau, excluded, weighted=False):
    """The loop with the pair of links around the summed band tau replaced by the complement (and H − ε^ν)."""
    m = len(bands)
    p = bands.index(tau)
    a, b = bands[p-1], bands[(p+1) % m]
    x, y = lets[p-1], lets[p]
    mid = [(a, ()), (a, (x,)), mi.rest(*excluded)]
    tail = [(b, (y,)), (b, ())]
    ops = []
    for r in range(m):
        if r in (p-1, p):
            continue
        ops.append((r, e(bands[r], bands[(r+1) % m], lets[r])))
    # rotate so that the collapsed pair comes first: start at link p-1
    order = [(p-1+t) % m for t in range(m)]
    rest_ops = [op for r in order[2:] for (rr, op) in ops if rr == r]
    with_h = mi.expand(1, mid+[('H', ())]+tail)
    without = mi.expand(1, mid+tail)
    A = dl.op_product(with_h, *rest_ops)
    B = dl.op_product(without, *rest_ops)
    return A, B


def check(data, part, bands, lets, summed, fixed, tau, excluded, weighted, rng):
    lhs_expr = dl.loop(tuple(bands), tuple(lets))
    blk = data.blocks(fixed, tuple(sorted(set(lets))), rng, 40)
    lw = [(1, tau), (-1, 'nu')] if weighted else None
    lhs = ct.Col([(1, (('c', lhs_expr),))], part, fixed, summed, weight=lw).values(blk)
    A, B = collapsed(bands, lets, tau, excluded, weighted)
    rest_sum = tuple(s for s in summed if s != tau)
    if weighted:
        rhs = ct.Col([(1, (('c', A),))], part, fixed, rest_sum).values(blk) + \
            ct.Col([(1, (('c', B),))], part, fixed, rest_sum, weight=[(-1, 'nu')]).values(blk)
    else:
        rhs = ct.Col([(1, (('c', B),))], part, fixed, rest_sum).values(blk)
    return float(np.linalg.norm(lhs-rhs)/max(np.linalg.norm(lhs), 1e-300))


def rhs_text(bands, lets, tau, excluded, weighted):
    sym = {v: k for k, v in G2L.items()}
    m = len(bands)
    p = bands.index(tau)
    a, b = bands[p-1], bands[(p+1) % m]
    order = [(p-1+t) % m for t in range(m)]
    others = ' '.join(f'e^{{{sym[bands[r]]}{sym[bands[(r+1) % m]]}}}_{lets[r]}' for r in order[2:])
    comp = '(𝕀 − ' + ' − '.join(f'P^{sym[c]}' for c in excluded) + ')'
    hh = ' (H − ε^ν)' if weighted else ''
    return f'Tr[P^{sym[a]} ∂_{lets[p-1]}P^{sym[a]} {comp}{hh} ∂_{lets[p]}P^{sym[b]} P^{sym[b]} {others}]'


def main():
    rng = np.random.default_rng(20261250)
    result = nr.load(HERE/'results'/'translate_3D_n6.json', 6)
    sets = models()
    datas = {3: ct.Data([sets['PHU_S6']], 4, order=4), 2: ct.Data([sets['PHU_S1']], 6, order=4)}
    out = dict(forms=[], not_collapsible=[])
    for b, terms in result:
        weighted_mu = ('w', 'mu') in b['monomial'] and 'la' not in b['fixed']
        for c, col in terms:
            nm = col.display()
            part = col.part
            is_loop = 'Tr[e^' in nm and '∂' not in nm
            summed = col.summed
            four = 'la' in b['fixed']
            if 'mu' in b['fixed'] and not weighted_mu and not four:
                out['not_collapsible'].append(dict(block=b['name'], term=nm, reason='velocity weight v^μ: needs Σ_μ P^μ ∂H P^μ'))
                continue
            if not is_loop:
                if summed or weighted_mu:
                    if 'Tr[' in nm:
                        why = ('energy weight ε^μ − ε^ν with a derivative on the summed link (J6) or of the triple: '
                               'no single-trace form' if weighted_mu else
                               'single unit-weight internal sum (no computational form required by option C); '
                               'for ∂(triple) it is ∂ of form (iii)')
                        out['not_collapsible'].append(dict(block=b['name'], term=nm, reason=why))
                continue
            bands, lets = parse(nm)
            cases = []
            if four:                      # (v) four-state block: Σ_μ Σ_{λ≠μ} w^μ w^λ J7; collapse λ (weight ε^λ − ε^ν), keep μ
                bands = ['s2' if x == 'la' else x for x in bands]
                cases.append(('s2', ('s2',), ('nu', 'ga', 'mu'), True))
            elif len(summed) == 2:          # (i) double sum: collapse τ, keep σ
                cases.append(('s2', summed, ('nu', 'ga', 's1'), False))
            elif len(summed) == 1:       # (ii)/(iii) single unit-weight sum
                excl = tuple(x for x in ('nu', 'ga', 'mu') if x in b['fixed'])+('s1',)
                cases.append(('s1', summed, tuple(x for x in excl if x != 's1'), False))
            elif weighted_mu and 'mu' in bands and len(bands) == 3:     # (iv) weighted triple, μ as an internal sum
                bands = ['s1' if x == 'mu' else x for x in bands]
                cases.append(('s1', ('s1',), ('nu', 'ga'), True))
            for tau, summ, excl_wo, weighted in cases:
                excluded = tuple(x for x in excl_wo if x != tau)
                fixed = tuple(x for x in ('nu', 'ga', 'mu', 'la') if x in bands)
                errs = {d: check(datas[d], part, bands, lets, summ, fixed, tau, excluded+((tau,) if False else ()), weighted, rng)
                        for d in (3, 2)}
                text = rhs_text(bands, lets, tau, excluded, weighted)
                sym = {v: k for k, v in G2L.items()}
                pre = ''.join(f'Σ_{{{sym[s]}}}' for s in summ if s != tau)
                out['forms'].append(dict(block=b['name'], coefficient=str(c), term=nm, weighted=weighted,
                                         collapsed=f'{"Re" if part == "re" else "Im"}[{pre} {text}]'.replace('[ ', '['),
                                         relative_error_3D=errs[3], relative_error_2D=errs[2]))
                log(f"{b['name']} | {nm}  ->  {out['forms'][-1]['collapsed']}   3D {errs[3]:.1e}, 2D {errs[2]:.1e}")
    write(HERE/'results'/'f2_forms.json', out)


if __name__ == '__main__':
    main()
