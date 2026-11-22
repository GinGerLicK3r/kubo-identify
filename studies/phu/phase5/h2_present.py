"""Phase 5 Task H2: the complete conserved-current order-q² summand written out in full, checked literally.

python h2_present.py -> results/h2_written.md, results/h2_present.json

Source: results/h2_complete.json (Phase 4b canonical result + canonical correction, the same pivot columns in every block;
frozen 0086ce5). Written-form conventions as in h1_present.py (each canonical term c × (P_S X) written as (2c/|S|) M X and its
i, j partner −(2c/|S|) M′ X′; a partner equal to minus its term merged; nothing else merged or dropped), per Phase 4b energy
monomial (velocities and accelerations as they are: the Phase 4b blocks with two velocities have no difference structure).
Check: literal evaluation of exactly the written terms against the labels with the conserved current at both vertices
(correction.pair_coefficients, 'conserved'), contracted with random u^h u^k, on PHU_F3, PHU_S6, PHU_S3.
"""
import itertools
from fractions import Fraction
import numpy as np
from common5 import RESULTS, models, build, read, write, log
import frozen5
frozen5.use('phase4b')
import blocks as bk  # noqa: E402
import named_result as nr  # noqa: E402
import c4_assemble as ca  # noqa: E402
import h1_present as hp  # noqa: E402
import correction as cr  # noqa: E402
from labels import jet_context, multisets  # noqa: E402

frozen5.use('phase4b')            # h1_present switches to the correction at import


def written_terms():
    res = read(RESULTS/'h2_complete.json')
    by_name = {b['name']: b for b in bk.blocks()}
    out = []
    for r in res['blocks']:
        b = by_name[r['block']]
        if not r['terms']:
            continue
        _, raw = ca.raw_columns(b, 6)
        for t in r['terms']:
            out.append(dict(block=b, coef=Fraction(t['fraction'])*2/len(b['stab']), raw=raw[t['index']],
                            name=raw[t['index']].display(), status=t.get('status', 'unchanged')))
    return out


def literal(written, rng, cases=('PHU_F3', 'PHU_S6', 'PHU_S3')):
    out = {}
    for case in cases:
        p = models()[case]
        d, n = p['dimension'], p['bands']
        k = rng.uniform(-np.pi, np.pi, (8, d))
        data = nr.DataK([p], k)
        ctx = jet_context(build(p), k, 3)
        prs = list(itertools.permutations(range(n), 2))
        worst = 0.
        for nu, ga in [prs[t] for t in rng.choice(len(prs), 3, replace=False)]:
            Y = cr.pair_coefficients(ctx, nu, ga, 'conserved', 2)[2].real
            u = rng.normal(size=d)
            lab = sum((1 if h == kk else 2)*u[h]*u[kk]*Y[..., c] for c, (h, kk) in enumerate(multisets(d, 2)))
            for i in range(d):
                for j in range(i+1, d):
                    w = sum(u[h]*u[kk]*sum(float(c)*hp.single_value(data, 0, nu, ga, (i, j, h, kk), dict(t, coef=1), sw)
                                           for c, t, sw in written) for h in range(d) for kk in range(d))
                    worst = max(worst, float(np.abs(w-lab[:, i, j]).max()/max(np.abs(lab).max(), 1e-300)))
        out[case] = worst
        log(f'  {case}: complete written form vs conserved label: {worst:.1e}')
    return out


def energy(b, sw):
    M = list(b['monomial'])
    txt = bk.render_monomial(tuple(M))
    if sw:
        txt = hp.swap_text(txt)
    return f'({txt}/(ε^γ − ε^ν)²) ' if txt != '(ε^γ − ε^ν) (ε^γ − ε^ν)' else ''


def main():
    rng = np.random.default_rng(20261198)
    terms = written_terms()
    written = []
    for t in terms:
        s = hp.partner_sign(t, rng)
        if s == -1:
            written.append((2*t['coef'], t, False))
        elif s == 0:
            written += [(t['coef'], t, False), (-t['coef'], t, True)]
    chk = literal(written, np.random.default_rng(20261199))
    lines = ['# The complete order-q² interband summand with the conserved current (Phase 4b + correction; Phase 5, H2)', '',
             'Sum of every term below, times q^h q^k. Energy factors are written over (ε^γ − ε^ν)², as the Phase 4b blocks '
             '(energies as differences from ε^ν). Status in brackets: changed / new / unchanged relative to Phase 4b. '
             'Check (literal, against the conserved-current labels): ' + ', '.join(f'{k} {v:.1e}' for k, v in chk.items()) + '.', '']
    cur = None
    for c, t, sw in written:
        b = t['block']
        if b['name'] != cur:
            cur = b['name']
            lines += ['', f'**{b["name"]}** / (ε^γ − ε^ν)²', '']
        pre, _, name = ca.render(t)
        if sw:
            name = hp.swap_text(name)
        lines.append(f"  {('+ ' if c > 0 else '− ')+str(abs(Fraction(c)))} {pre}{energy(b, sw)}{name}   [{t['status']}]")
    (RESULTS/'h2_written.md').write_text('\n'.join(lines)+'\n')
    write(RESULTS/'h2_present.json', dict(canonical_terms=len(terms), written_terms=len(written), literal_check=chk))
    log(f'H2 written: {len(terms)} canonical, {len(written)} written; {chk}')


if __name__ == '__main__':
    main()
