"""Phase 4b Task C3/C4: universality of the canonical form in n, and the assembled result in readable form.

python c_compare.py -> results/c_compare.json, results/canonical_form.md

Acceptance (specification C3): the terms (column and rational coefficient) of 3D n = 5 and 3D n = 6 are compared block by
block; 3D n = 4 and 2D n = 6 as checks. Where they differ, the smaller n has an extra relation (an n-specific relation) and
keeps earlier columns. The candidate is the largest-n form (3D n = 6); it is accepted if it reproduces every block on every
data set (c_universal.py: 3D n = 4-7, 2D n = 4-6), and the smaller-n forms that differ fail on n = 6 (so their relations are
n-specific and are not used).
The readable form lists, per energy block, the energy factor over (ε^γ − ε^ν)², the stabilizer (the images that are added),
and each term with its coefficient; the terms are counted per block, per item of the C2 order and per state content
(number of distinct bands of the term, summed bands included).
"""
from collections import Counter
from common4b import HERE, read, write
import blocks as bk
import translate as tr

RUNS = [('3D n = 5', 'translate_3D_n5.json', 5), ('3D n = 6', 'translate_3D_n6.json', 6),
        ('3D n = 4', 'translate_3D_n4.json', 4), ('2D n = 6', 'translate_2D_n6.json', 6)]
ITEM = {1: 'single-state forms', 2: 'g, Ω of pairs, derivatives, products', 3: 'parts of C (T^{xy}, 𝒯)', 4: 'triple',
        5: 'loop traces', 6: 'internal band sums'}


def terms_of(res):
    return {b['block']: {t['column']: t['fraction'] for t in b.get('terms', [])} for b in res['blocks']}


def content(b, col):
    labs = {l for l in col.labels()} | set(col.summed)
    extra = [l for l in b['fixed'] if l in ('mu', 'la')]
    return len(labs | set(extra) | {'nu', 'ga'})


def main():
    res = {name: read(HERE/'results'/f) for name, f, _ in RUNS if (HERE/'results'/f).exists()}
    T = {name: terms_of(r) for name, r in res.items()}
    out = dict(runs=list(res), comparison={})
    ref = '3D n = 6'
    for name in T:
        if name == ref:
            continue
        diff = {}
        for blk in T[ref]:
            a, b = T[ref][blk], T[name].get(blk, {})
            only_ref = sorted(set(a)-set(b))
            only_other = sorted(set(b)-set(a))
            changed = sorted(c for c in set(a) & set(b) if a[c] != b[c])
            if only_ref or only_other or changed:
                diff[blk] = dict(only_in_n6=[(c, a[c]) for c in only_ref], only_here=[(c, b[c]) for c in only_other],
                                 changed=[(c, a[c], b[c]) for c in changed])
        out['comparison'][f'{ref} vs {name}'] = dict(identical=not diff, differing_blocks=diff)
        print(f'{ref} vs {name}: {"identical" if not diff else f"{len(diff)} blocks differ"}', flush=True)
    uni = read(HERE/'results'/'c_universal.json')
    worst = max(v['worst_relative_residual'] for v in uni['datasets'].values())
    out['universality'] = {k: v['worst_relative_residual'] for k, v in uni['datasets'].items()}
    out['n_specific_forms_on_n6'] = {k: v.get('relative_residual') for k, v in uni['n_specific'].items()}
    out['accepted'] = all(b.get('accepted', False) for b in res[ref]['blocks']) and worst <= 1e-11
    # readable form from the reference run (columns rebuilt in its order)
    by_name = {b['name']: b for b in bk.blocks()}
    lines = ['# The order-q² pair-resolved integrand in named invariants: canonical form (Phase 4b, Task C)', '',
             f'Source: `translate.py` 3D n = 6 (`results/translate_3D_n6.json`); valid on 3D n = 4-7 and 2D n = 4-6 (c_universal.py; accepted: {out["accepted"]}). '
             'Each block contributes (1/|S|) Σ_g sign(g) g·[ M × (Σ terms) ] / (ε^γ − ε^ν)², g ∈ {e, (ij), (hk), (ij)(hk)}, '
             'sign −1 for each ij exchange; S is the stabilizer of M (the images listed). Every column is projected on S '
             '(and on μ ↔ λ for the four-state block): the column named is the first of its images. Band sums: μ (and λ ≠ μ) '
             'of the monomial run over the bands other than ν, γ; σ, τ over the bands outside the block\'s fixed bands. '
             'Dummy letters h, k are contracted with q^h q^k (multiset coefficient, as the stored label).', '']
    counts = dict(per_block={}, per_item=Counter(), per_content=Counter())
    rref = res[ref]
    for r in rref['blocks']:
        b = by_name[r['block']]
        cols, _ = tr.ordered_columns(b, 6)
        S = ['e' if all(k == v for k, v in m.items()) else '(' + ')('.join(f'{k}{v}' for k, v in m.items() if k < v) + ')'
             for m, _ in b['stab']]
        lines.append(f"## M = {r['block']}   (fixed bands {', '.join(bk.SYM[x] for x in b['fixed'])}; letters "
                     f"{r['letters']}; S = {{{', '.join(S)}}}{'; μ ↔ λ symmetrized' if b['swap'] else ''}; "
                     f"{r.get('n_terms', 0)} terms)")
        lines.append('')
        cc = Counter()
        for t in r.get('terms', []):
            col = cols[t['index']]
            c = content(b, col)
            cc[c] += 1
            counts['per_item'][ITEM[t['item']]] += 1
            counts['per_content'][f'{c}-state'] += 1
            lines.append(f"- {t['fraction']:>7}  {t['column']}   [item {t['item']}, {c}-state]")
        counts['per_block'][r['block']] = dict(terms=r.get('n_terms', 0), by_content={f'{k}-state': v for k, v in sorted(cc.items())})
        lines.append('')
    counts['total_terms'] = sum(v['terms'] for v in counts['per_block'].values())
    out['counts'] = dict(per_block=counts['per_block'], per_item=dict(counts['per_item']),
                         per_content=dict(counts['per_content']), total_terms=counts['total_terms'])
    lines.insert(4, f"Total: {counts['total_terms']} terms in {len(rref['blocks'])} blocks; by state content "
                    f"{dict(sorted(counts['per_content'].items()))}; by item {dict(counts['per_item'])}.")
    lines.insert(5, '')
    (HERE/'results'/'canonical_form.md').write_text('\n'.join(lines)+'\n')
    write(HERE/'results'/'c_compare.json', out)
    print('accepted', out['accepted'], 'total terms', counts['total_terms'], dict(counts['per_content']), flush=True)


if __name__ == '__main__':
    main()
