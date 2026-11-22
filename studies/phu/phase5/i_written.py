"""Phase 5 Task I: the two-band (n = 2) correction written out in full (v14 columns), checked literally against the labels.

python i_written.py -> results/i_written_n2.md, results/i_written_n2.json

Source: the reduced n = 2 form in v14 columns (i_v14.py; the n = 2 elimination of i_reductions.py with Λ̃ replaced by its
v14 decomposition). Written-form conventions as in h1_present.py: each canonical term c × (P_S X) is written as
(2c/|S|) M X together with its i, j partner −(2c/|S|) M′ X′; a partner equal to minus its term is merged (coefficient doubled).
Velocities and accelerations are grouped as differences (v^γ − v^ν, ∂∂ε^γ − ∂∂ε^ν). With n = 2, g^{νγ} = −g^ν, Ω^{νγ} = Ω^ν,
g^γ = g^ν, Ω^γ = −Ω^ν, T^{νγ} = T^ν, 𝒯^{νγ} = 0; the elimination prefers the single-state forms of ν (item 1 of C2).
Check: literal evaluation of exactly the written terms against the correction labels contracted with random u^h u^k, on
PHU_T1 (2D) and the first 3D two-band model of Phase 4a.
"""
import itertools
from fractions import Fraction
import numpy as np
from common5 import RESULTS, build, write, log
import frozen5
frozen5.use('correction')
import blocks as bk  # noqa: E402
import named_result as nr  # noqa: E402
import c4_assemble as ca  # noqa: E402
import common as c4  # noqa: E402
import g_reductions as gr  # noqa: E402
import h1_present as hp  # noqa: E402
import i_v14  # noqa: E402
import correction as cr  # noqa: E402
from labels import jet_context, multisets  # noqa: E402


def terms_from(result, n):
    out = []
    for b, terms in result:
        proj, raw = ca.raw_columns(b, n)
        keys = {(c.key(), c.part): t for t, c in enumerate(proj)}
        for f, col in terms:
            j = keys[(col.key(), col.part)]
            out.append(dict(block=b, coef=f*2/len(b['stab']), raw=raw[j], name=raw[j].display()))
    return out


def literal(written, params, rng):
    out = {}
    for p in params:
        d, n = p['dimension'], p['bands']
        k = rng.uniform(-np.pi, np.pi, (8, d))
        data = nr.DataK([p], k)
        ctx = jet_context(build(p), k, 3)
        worst = 0.
        for nu, ga in itertools.permutations(range(n), 2):
            C = cr.pair_coefficients(ctx, nu, ga, 'difference', 2)[2].real
            u = rng.normal(size=d)
            lab = sum((1 if h == kk else 2)*u[h]*u[kk]*C[..., c] for c, (h, kk) in enumerate(multisets(d, 2)))
            for i in range(d):
                for j in range(i+1, d):
                    w = sum(u[h]*u[kk]*sum(float(c)*hp.single_value(data, 0, nu, ga, (i, j, h, kk), dict(t, coef=1), sw)
                                           for c, t, sw in written) for h in range(d) for kk in range(d))
                    worst = max(worst, float(np.abs(w-lab[:, i, j]).max()/max(np.abs(lab).max(), 1e-300)))
        out[p['case_id']] = worst
        log(f"  n = 2 written form on {p['case_id']}: {worst:.1e}")
    return out


def main():
    rng = np.random.default_rng(20261195)
    _, restated, _ = i_v14.restate(RESULTS/'i_reduced_3D_n2.json', 2)
    terms = terms_from(restated, 2)
    written = []
    for t in terms:
        s = hp.partner_sign(t, rng)
        if s == -1:
            written.append((2*t['coef'], t, False))
        elif s == 0:
            written += [(t['coef'], t, False), (-t['coef'], t, True)]
    grouped = []
    for c, t, sw in written:
        f = [x for x in t['block']['monomial'] if x != ('w', 'ga')]
        f = f[0] if f else ('w', 'ga')
        if f[0] == 'd' and f[1] == 'nu':
            continue
        grouped.append((c, t, sw, f))

    def expand():
        out = []
        for c, t, sw, f in grouped:
            out.append((c, t, sw))
            if f[0] == 'd':
                nb = dict(t['block'], monomial=tuple(sorted((('w', 'ga'), ('d', 'nu', f[2])))))
                out.append((-c, dict(t, block=nb), sw))
        return out
    params = [list(c4.models('two_band').values())[0], gr.n2_3d()[0]]
    chk_a = literal(written, params, np.random.default_rng(20261196))
    chk_b = literal(expand(), params, np.random.default_rng(20261197))
    lines = ['# The conserved-current correction for two bands (n = 2), v14 columns (Phase 5, Task I)', '',
             'Sum of every term below, times q^h q^k. Checks (literal, against the correction labels): per monomial '
             + ', '.join(f'{k} {v:.1e}' for k, v in chk_a.items()) + '; grouped ' + ', '.join(f'{k} {v:.1e}' for k, v in chk_b.items()) + '.', '']
    for c, t, sw, f in grouped:
        b = t['block']
        if f[0] == 'd':
            a = bk.render_monomial((f,))
            bn = bk.render_monomial((('d', 'nu', f[2]),))
            if sw:
                a, bn = hp.swap_text(a), hp.swap_text(bn)
            e = f'(({a} − {bn})/(ε^γ − ε^ν)) '
        else:
            e = ''
        _, _, name = ca.render(t)
        if sw:
            name = hp.swap_text(name)
        lines.append(f"  {('+ ' if c > 0 else '− ')+str(abs(Fraction(c)))} {e}{name}")
    (RESULTS/'i_written_n2.md').write_text('\n'.join(lines)+'\n')
    write(RESULTS/'i_written_n2.json', dict(terms_canonical=len(terms), written_per_monomial=len(written),
                                            written_grouped=len(grouped), literal_per_monomial=chk_a, literal_grouped=chk_b))
    log(f'n = 2 written: {len(grouped)} grouped terms; checks {chk_a} {chk_b}')


if __name__ == '__main__':
    main()
