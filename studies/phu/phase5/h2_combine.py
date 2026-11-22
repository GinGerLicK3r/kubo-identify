"""Phase 5 Task H2: the complete conserved-current order-q² summand = the Phase 4b result + the correction, canonical.

python h2_combine.py -> results/h2_complete.json

Why the sum is canonical: the preference-ordered elimination keeps the pivot columns K of a block from the column order
alone (the columns, not the target, decide which are independent of the earlier ones), and the coefficients are the unique
solution in K, linear in the target. So if the Phase 4b run (q2_named/results/translate_3D_n6.json, frozen 425fcd4) and the
Phase 5 run (results/translate_3D_n6.json) kept the same columns in a block, the canonical form of (Phase 4b + correction)
in that block is the sum of the two coefficient vectors. This is checked block by block (the kept-column lists are
compared); a block whose kept columns differ is reported (it would need its own elimination).
Classification of the Phase 4b terms: cancelled (the sum is zero), changed (the correction has a nonzero coefficient on the
same column), unchanged (the correction has no term on that column); new: correction terms on columns without a Phase 4b
term. Blocks of the Phase 4b result without a correction block are unchanged.
"""
from fractions import Fraction
from common5 import HERE, RESULTS, Q2N, read, write, log
import frozen5

P4B = Q2N/'results'/'translate_3D_n6.json'
P5 = RESULTS/'translate_3D_n6.json'
OUT = RESULTS/'h2_complete.json'


def by_block(res):
    return {r['block']: r for r in res['blocks']}


def combine():
    a, b = by_block(read(P4B)), by_block(read(P5))
    out = dict(phase4b=str(P4B.relative_to(HERE.parent.parent.parent)), correction=str(P5.relative_to(HERE.parent.parent.parent)),
               blocks=[], summary={})
    counts = dict(cancelled=0, changed=0, unchanged=0, new=0)
    for name, r4 in a.items():
        rc = b.get(name)
        t4 = {t['index']: t for t in r4.get('terms', [])}
        entry = dict(block=name, phase4b_terms=len(t4))
        if rc is None:
            entry.update(correction_terms=0, same_kept_columns=None, terms=[dict(index=i, column=t['column'], fraction=t['fraction'],
                                                                                  status='unchanged') for i, t in t4.items()])
            counts['unchanged'] += len(t4)
            out['blocks'].append(entry)
            continue
        same = r4.get('kept_columns') == rc.get('kept_columns')
        tc = {t['index']: t for t in rc.get('terms', [])}
        terms = []
        for i in sorted(set(t4) | set(tc)):
            f4 = Fraction(t4[i]['fraction']) if i in t4 else Fraction(0)
            fc = Fraction(tc[i]['fraction']) if i in tc else Fraction(0)
            col = (t4.get(i) or tc.get(i))['column']
            s = f4+fc
            status = ('new' if i not in t4 else 'unchanged' if fc == 0 else 'cancelled' if s == 0 else 'changed')
            counts[status] += 1
            terms.append(dict(index=i, column=col, phase4b=str(f4), correction=str(fc), fraction=str(s), status=status))
        entry.update(correction_terms=len(tc), same_kept_columns=same, terms=[t for t in terms if Fraction(t['fraction']) != 0],
                     cancelled=[t for t in terms if t['status'] == 'cancelled'])
        out['blocks'].append(entry)
    for name in b:
        if name not in a:
            out['blocks'].append(dict(block=name, phase4b_terms=0, note='block absent from Phase 4b',
                                      terms=[dict(index=t['index'], column=t['column'], fraction=t['fraction'], status='new')
                                             for t in b[name].get('terms', [])]))
            counts['new'] += len(b[name].get('terms', []))
    out['summary'] = dict(counts, terms_total=sum(len(x['terms']) for x in out['blocks']),
                          all_kept_columns_equal=all(x.get('same_kept_columns') in (True, None) for x in out['blocks']))
    write(OUT, out)
    log(f"H2: {out['summary']}")
    return out


def load_complete():
    """[(block, [(Fraction, Col)])] of the complete summand, columns rebuilt in the 3D n = 6 order (Phase 4b blocks)."""
    import blocks as bk
    import translate as tr
    prev = frozen5.gf.frozen
    frozen5.use('phase4b')
    by_name = {b['name']: b for b in bk.blocks()}
    frozen5.gf.frozen = prev
    res = read(OUT)
    out = []
    for r in res['blocks']:
        if not r['terms']:
            continue
        b = by_name[r['block']]
        cols, _ = tr.ordered_columns(b, 6)
        out.append((b, [(Fraction(t['fraction']), cols[t['index']]) for t in r['terms']]))
    return out


if __name__ == '__main__':
    combine()
