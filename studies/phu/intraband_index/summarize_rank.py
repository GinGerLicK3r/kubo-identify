"""Render results/library_rank.json as results/library_rank.md (readable relations, grouped and classified).

python summarize_rank.py   (from this folder)

Classification (by the forms in a relation; a label, not a proof):
  rank-5      involves Re[Q_{a,bcde}] or Im[Q_{a,bcde}];
  Λ̃ identity  involves Λ̃ (the identity expressing Λ̃ through T, ∂∂Ω and gΩ, or its derivative);
  Λ antisym   involves Λ (the relation Λ_{a,ijk} − Λ_{i,ajk} = ∂_iΓ_{a,jk} − ∂_aΓ_{i,jk}, or its derivative);
  Bianchi     only derivatives of Ω carry geometric weight differences (∂_hΩ_ij + ∂_iΩ_jh + ∂_jΩ_hi = 0
              times the other factors);
  other       anything else (listed for inspection).
"""
from common import HERE, read

ORDER = ('rank-5', 'Λ̃ identity', 'Λ antisym', 'Bianchi', 'other')


def classify(rel):
    forms = set(rel['forms'])
    if forms & {'ReQ5', 'ImQ5'}:
        return 'rank-5'
    if 'Lambda_tilde' in forms:
        return 'Λ̃ identity'
    if 'Lambda' in forms:
        return 'Λ antisym'
    codes = [rel['dropped_code']]+list(rel['equals_code'])
    strip = lambda c: c.split(' | ')[1].split(' [')[0]
    geometry = [strip(c) for c in codes]
    if all('_Omega_' in g for g in geometry) and len({g.replace('_Omega_', '#').split('#')[0].count('d')+0 for g in geometry}) >= 1:
        others = {'*'.join(sorted(x for x in g.split('*') if '_Omega_' not in x or not x.startswith('d'))) for g in geometry}
        if len(others) == 1:
            return 'Bianchi'
    return 'other'


def line(rel):
    rhs = ' '.join(f"{'+' if not v.startswith('-') else '−'} {v.lstrip('-')} · [{k.split('  (')[0]}]" for k, v in rel['rational'].items())
    note = f" ({rel['note']})" if rel.get('note') else ''
    return (f"- [{rel['dropped'].split('  (')[0]}] = {rhs or '0'}{note}  "
            f"<sub>fraction dev {rel['max_fraction_deviation']:.0e}, residual {rel['relative_residual']:.0e}</sub>")


def main():
    data = read(HERE/'results'/'library_rank.json')
    out = ['# Phase 2b rank test of the index-form libraries', '',
           'Source: `library_rank.py` → `results/library_rank.json`; rendered by `summarize_rank.py`.',
           'Each column is (anti)symmetrized in ij ("− i↔j" for C1, C3; "+ i↔j" for C2, C4) and symmetrized over the',
           'dummy indices h, k, l, m, which are contracted with q^h q^k ….', '',
           '| Order | Columns | 3D rank | 3D gap | general | need Re[Q]/Im[Q] | 2D-only | kept (3D) | independent in 2D | 3D nullity n = 3 / n = 4 only |',
           '|---|---|---|---|---|---|---|---|---|---|']
    for key, r in data.items():
        gap = r['gap_3d']
        out.append(f"| {key} | {r['columns']} | {r['rank_3d']} | {gap[0]:.1e} → {gap[1]:.1e} | {len(r['general_relations'])} | "
                   f"{len(r['q5_relations'])} | {len(r['relations_2d_only'])} | {len(r['kept_after_3d'])} | {len(r['independent_in_2d'])} | "
                   f"{r['nullity_3d_by_bands']['3']} / {r['nullity_3d_by_bands']['4']} |" if gap[1] is not None else
                   f"| {key} | {r['columns']} | {r['rank_3d']} | {gap[0]:.1e} → — | 0 | 0 | {len(r['relations_2d_only'])} | {len(r['kept_after_3d'])} | "
                   f"{len(r['independent_in_2d'])} | 0 / 0 |")
    for key, r in data.items():
        out += ['', f'## {key}']
        for group, title in (('q5_relations', 'Relations that need Re[Q_{a,bcde}] or Im[Q_{a,bcde}] (pivot TENTATIVE, basis is your decision)'),
                             ('general_relations', 'General relations (hold in 2D and 3D, n = 3 and 4)'),
                             ('relations_2d_only', 'Relations that hold in 2D only (not used to drop columns)')):
            rels = r[group]
            if not rels:
                continue
            out += ['', f'### {title}: {len(rels)}']
            by = {}
            for rel in rels:
                by.setdefault(classify(rel) if group != 'relations_2d_only' else '2D only', []).append(rel)
            for cls in ORDER+('2D only',):
                if cls in by:
                    out += ['', f'**{cls}** ({len(by[cls])})', '']+[line(rel) for rel in by[cls]]
    (HERE/'results'/'library_rank.md').write_text('\n'.join(out)+'\n', encoding='utf-8')
    print('\n'.join(out[:14]))


if __name__ == '__main__':
    main()
