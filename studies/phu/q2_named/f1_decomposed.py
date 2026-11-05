"""Phase 4b Task F1: the canonical form in decomposed blocks (Christoffel symbols Γ, Γ̃ preferred to plain derivatives).

python f1_decomposed.py -> results/f1_decomposed.json, results/log_f1_decomposed.txt

The same preference-ordered elimination as Task C (translate.translate_block, 3D n = 6 data), with one change in the order:
in items 1 and 2, Γ and Γ̃ (count 3) and ∂Γ, ∂Γ̃ (count 4) are listed before ∂g, ∂Ω and ∂∂g, ∂∂Ω (conventions v13
Section 5, building blocks: decomposed blocks preferred). Only the blocks whose canonical form contains a plain derivative
of g or Ω are redone; the others are already in decomposed blocks. The result is exact (same acceptance rules), so it equals
the canonical form as a function; it is a second canonical form for the second fixed order.
"""
import numpy as np
from common4b import HERE, models, write, read, log
import census_tools as ct
import blocks as bk
import translate as tr


def main():
    fh = open(HERE/'results'/'log_f1_decomposed.txt', 'w')
    say = lambda s: log(s, fh)
    tr.DECOMPOSED = True
    canon = read(HERE/'results'/'translate_3D_n6.json')
    redo = [r['block'] for r in canon['blocks'] if any('∂_' in t['column'] and ('g^' in t['column'] or 'Ω^' in t['column'])
                                                      and 'Tr[' not in t['column'] for t in r.get('terms', []))]
    say(f'blocks with plain derivatives of g or Ω: {redo}')
    ps = [p for p in models(dimension=3, bands=6).values() if p['category'] != 'small_gap'][:3]
    data = ct.Data(ps, 4, order=4)
    rng = np.random.default_rng(20261280)
    out = dict(order='decomposed (Γ, Γ̃ before ∂g, ∂Ω)', models=[p['case_id'] for p in ps], blocks=[])
    for b in bk.blocks():
        if b['name'] in redo:
            out['blocks'].append(tr.translate_block(b, data, rng, say))
            for t in out['blocks'][-1]['terms']:
                say(f"      {t['fraction']:>6}  {t['column']}")
            write(HERE/'results'/'f1_decomposed.json', out)


if __name__ == '__main__':
    main()
