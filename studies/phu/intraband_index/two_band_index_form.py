"""Phase 2b two-band section: the index-form factorization identity and the C2 rewrite it allows.

python two_band_index_form.py   (from this folder; writes results/two_band_index_form.json)

For two bands Q_{ab} Q_{cd} = Q_{ad} Q_{cb} (Q_{ab} = g_ab - (i/2) Omega_ab = <V|d_aP|C><C|d_bP|V>). Checked:
 (a) real part  g_ab g_cd - 1/4 Omega_ab Omega_cd - g_ad g_cb + 1/4 Omega_ad Omega_cb = 0,
     imaginary part g_ab Omega_cd + Omega_ab g_cd - g_ad Omega_cb - Omega_ad g_cb = 0, all a, b, c, d;
 (b) the consequence used in the write-up: (1/4) Omega_hi Omega_kj q^h q^k (+ i<->j) = (g_hk g_ij - g_hj g_ik) q^h q^k,
     as tensor components symmetrized over h, k (the C2 column Delta Delta Omega_hi Omega_kj).
On the two-band models PHU_N1-N4 (2D) and, as the negative control, n = 3, 4 models (PHU_A1, PHU_A7, PHU_B1).
Error: max abs over all components and points divided by the largest term.
"""
import itertools
import numpy as np
from qgeom.geometry.hermitian_forms import hermitian_form
from common import HERE, models, TwoEnergyModel, grid, write


def tensors(p):
    d = p['dimension']
    m = TwoEnergyModel(p)
    k = grid(24 if d == 2 else 8, d).reshape(-1, d)
    pj = m.projector_jets(k, 1)
    g = np.array([[hermitian_form('g', pj, (a, b)) for b in range(d)] for a in range(d)])
    om = np.array([[hermitian_form('Omega', pj, (a, b)) for b in range(d)] for a in range(d)])
    return g, om


def check(p):
    g, om = tensors(p)
    re = np.einsum('abp,cdp->abcdp', g, g)-.25*np.einsum('abp,cdp->abcdp', om, om)
    re = re-re.transpose(0, 3, 2, 1, 4)
    im = np.einsum('abp,cdp->abcdp', g, om)+np.einsum('abp,cdp->abcdp', om, g)
    im = im-im.transpose(0, 3, 2, 1, 4)
    scale = max(np.abs(g).max()**2, np.abs(om).max()**2)
    lhs = .25*np.einsum('hip,kjp->ijhkp', om, om)
    lhs = (lhs+lhs.transpose(1, 0, 2, 3, 4))/2
    lhs = (lhs+lhs.transpose(0, 1, 3, 2, 4))/2
    rhs = np.einsum('hkp,ijp->ijhkp', g, g)-np.einsum('hjp,ikp->ijhkp', g, g)
    rhs = (rhs+rhs.transpose(1, 0, 2, 3, 4))/2
    rhs = (rhs+rhs.transpose(0, 1, 3, 2, 4))/2
    return dict(real_part=float(np.abs(re).max()/scale), imaginary_part=float(np.abs(im).max()/scale),
                c2_rewrite=float(np.abs(lhs-rhs).max()/max(np.abs(lhs).max(), np.abs(rhs).max())))


def main():
    out = {}
    for cid, p in models('two_band').items():
        out[cid] = dict(bands=2, **check(p))
    for which, cid in (('development_2d', 'PHU_A1'), ('development_2d', 'PHU_A7'), ('development_3d', 'PHU_B1')):
        p = models(which)[cid]
        out[cid] = dict(bands=p['bands'], **check(p))
    for cid, r in out.items():
        print(cid, r)
    write(HERE/'results'/'two_band_index_form.json', out)


if __name__ == '__main__':
    main()
