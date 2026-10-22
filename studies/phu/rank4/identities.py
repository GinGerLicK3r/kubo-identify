"""Phase 1b Task C: verify the rank-4 identities of the Phase 1b specification, Appendix Q.

python identities.py   (from this folder; about 2 minutes; writes results/identities.json)

All objects come from exact projector jets (Phase 0 module) and the normal frame
(geometry/normal_bundle.py); nothing is differentiated numerically. Expressions with
g^{-1} use the mask det[g] > 5% of the median and the derivative rule
d_iGamma^b_jk = g^{bc}(d_iGamma_{c,jk} - d_ig_{cd} Gamma^d_jk).
Residuals are relative L2 per component over the (masked) grid:
||LHS - RHS|| / max(||LHS||, ||RHS||, 1e-12 x ||LHS tensor||).

Identities (labels as in the specification):
  I4  Lambda_tilde from d T, d d Omega and g Omega (polynomial, every n)
  I1  Lambda_{a,ijk} = d_iGamma_{a,jk} - 1/2 Tr[d_a d_iP d_j d_kP]; and the Lambda antisymmetry relation
  L10, L11  derived forms of manuscript Eqs. (10), (11) (every n; frame-free sums)
  M9, M10, M11  manuscript Eqs. (9), (10), (11) as printed (frame sums; last term of (11) read K^{a'}_ic)
  Q4a-c, P1, P2, R  two-band forms (Q4a-c and R masked; P1, P2 on the full grid)
The derivative of the frame sum sum_{a'} Omega_tilde_{aa'} K^{a'}_jk (in L11 and M11) is
evaluated through its frame-free form F2 = -2 Im[Q_{a,jk}] - Omega_ab Gamma^b_jk,
because a pointwise frame cannot be differentiated.
"""
import itertools
from pathlib import Path
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent/'common'))
sys.path.insert(0, str(HERE.parent/'q1_exact_geometry'))
from fourier_model import random_model, qwz_model, grid  # noqa: E402
from s2_family import S2Model  # noqa: E402
from study import read, write  # noqa: E402
from qgeom.geometry.projector_jets import model_jets, projector_jets, multi_indices  # noqa: E402
from qgeom.geometry.hermitian_forms import hermitian_form  # noqa: E402
import qgeom.geometry.normal_bundle as nb  # noqa: E402

AXES = 'xyz'


def models():
    out = []
    for path in (ROOT/'configs/Q1_2B_T005.json', HERE.parent/'q1_exact_geometry'/'heldout.json'):
        out += [(p['case_id'], 'two-band 2D', S2Model(p)) for p in read(path)['models']]
    p1 = read(HERE.parent/'q2_hall'/'chern_plus.json')['models'][0]
    out.append((p1['case_id'], 'two-band 2D', S2Model(p1)))
    out.append(('QWZ_m1', 'two-band 2D', qwz_model(1.0)))
    out += [(f'R3D_2band_s{s}', 'two-band 3D', random_model(2, s, dimension=3)) for s in (301, 302)]
    out += [(f'EMB_n{n}_s{s}', f'embedding CP^{n-1} 2D', random_model(n, s)) for n, s in ((3, 31), (3, 32), (4, 41), (4, 42))]
    return out


def tensor(pj, form, rank, nderiv, d):
    """Array (..., deriv axes..., index axes...) of d^deriv form_indices."""
    shape = (d,)*(nderiv+rank)
    values = [hermitian_form(form, pj, ix[nderiv:], ix[:nderiv]).real if form not in ('Q3', 'Q4') else
              hermitian_form(form, pj, ix[nderiv:], ix[:nderiv]) for ix in itertools.product(range(d), repeat=nderiv+rank)]
    return np.moveaxis(np.array(values).reshape(shape+values[0].shape), list(range(len(shape))),
                       list(range(-len(shape), 0)))


def build(model, n):
    d = model.metadata.dimensionality
    k = grid(n, d).reshape(-1, d)
    jets = model_jets(model, k, {}, multi_indices(d, 3))
    e, u = np.linalg.eigh(jets[()])
    pj = projector_jets(e, u, jets, 0, multi_indices(d, 3))
    t = dict(g=tensor(pj, 'g', 2, 0, d), Om=tensor(pj, 'Omega', 2, 0, d), Gam=tensor(pj, 'Gamma', 3, 0, d),
             ImQ=tensor(pj, 'ImQ3', 3, 0, d), T=tensor(pj, 'T', 3, 0, d), Lam=tensor(pj, 'Lambda', 4, 0, d),
             Lt=tensor(pj, 'Lambda_tilde', 4, 0, d), dg=tensor(pj, 'g', 2, 1, d), dOm=tensor(pj, 'Omega', 2, 1, d),
             dGam=tensor(pj, 'Gamma', 3, 1, d), dT=tensor(pj, 'T', 3, 1, d), dImQ=tensor(pj, 'ImQ3', 3, 1, d),
             ddOm=tensor(pj, 'Omega', 2, 2, d), ddg=tensor(pj, 'g', 2, 2, d))
    sec = lambda i, j: pj[tuple(sorted((i, j)))]
    t['S2'] = np.moveaxis(np.array([0.5*np.trace(sec(a, i)@sec(j, l), axis1=-2, axis2=-1).real
                                    for a, i, j, l in itertools.product(range(d), repeat=4)]).reshape((d,)*4+(len(k),)), -1, 0)
    ginv, mask, det = nb.inverse_metric(t['g'])
    t.update(ginv=ginv, mask=mask, det=det, gap=e[..., 1]-e[..., 0], d=d, n=n, nbands=e.shape[-1], vectors=u)
    t['Gup'] = np.einsum('...bc,...cij->...bij', ginv, t['Gam'])
    t['dGup'] = np.einsum('...bc,...icjk->...ibjk', ginv, t['dGam']-np.einsum('...icd,...djk->...icjk', t['dg'], t['Gup']))
    frame = nb.normal_frame(u, pj)
    t['frame_dim'] = frame.shape[-1]
    if frame.shape[-1]:
        objects = nb.frame_objects(u, pj, frame)
        t['Fr'] = nb.frame_sums(frame, objects)
        t['eq9'] = float(max(np.max(np.abs(np.trace(objects['N']@pj[(b,)][..., None, :, :], axis1=-2, axis2=-1)))
                             for b in range(d)))
    else:   # W = {0}: every a'-sum is absent
        t['Fr'] = dict(F2=np.zeros(e.shape[:-1]+(d,)*3), F3=np.zeros(e.shape[:-1]+(d,)*4), F5=np.zeros(e.shape[:-1]+(d,)*4))
        t['eq9'] = None
    tens = dict(g=t['g'], Omega=t['Om'], Gamma=t['Gam'], ImQ3=t['ImQ'])
    t['Ff'] = nb.frame_free_sums(pj, tens, ginv, u) if d == 2 or t['frame_dim'] else None
    return t


def rhs_all(t):
    """Right-hand sides of every identity, as arrays with full index axes (a, i, j, k)."""
    g, Om, Gam, dGam, Gup, dGup = t['g'], t['Om'], t['Gam'], t['dGam'], t['Gup'], t['dGup']
    dT, ddOm, dImQ, dOm = t['dT'], t['ddOm'], t['dImQ'], t['dOm']
    E = np.einsum
    out = {}
    out['I4'] = (E('...aijk->...aijk', dT)
                 - (E('...ijka->...aijk', dT)+E('...jkia->...aijk', dT)+E('...kija->...aijk', dT))
                 + (E('...ijak->...aijk', ddOm)+E('...jkai->...aijk', ddOm)+E('...kiaj->...aijk', ddOm))/6
                 - 2*(E('...ij,...ak->...aijk', g, Om)+E('...jk,...ai->...aijk', g, Om)+E('...ki,...aj->...aijk', g, Om)))
    out['I1'] = E('...iajk->...aijk', dGam)-t['S2']
    ggam = E('...bai,...bjk->...aijk', Gup, Gam)                               # g_bd Gamma^b_ai Gamma^d_jk
    C = (2*E('...ai,...jk->...aijk', g, g)+E('...ij,...ak->...aijk', g, g)+E('...ik,...aj->...aijk', g, g)
         - 0.25*(E('...ij,...ka->...aijk', Om, Om)+E('...ik,...ja->...aijk', Om, Om)))
    Ct = (2*E('...jk,...ia->...aijk', g, Om)
          - (E('...aj,...ki->...aijk', g, Om)+E('...ki,...aj->...aijk', g, Om)+E('...ak,...ji->...aijk', g, Om)
             + E('...ji,...ak->...aijk', g, Om)))
    Fr, Ff = t['Fr'], t['Ff']
    F3r = E('...aijk->...aijk', Fr['F3'])                                       # sum gtilde K^{b'}_ai K^{d'}_jk
    out['M10'] = E('...iajk->...aijk', dGam)-ggam-F3r
    out['M10_minus_C'] = out['M10']-C
    if Ff is not None:
        out['L10'] = E('...iajk->...aijk', dGam)-ggam-Ff['F3']-C
    d_f2 = -2*E('...iajk->...aijk', dImQ)-E('...iab,...bjk->...aijk', dOm, Gup)-E('...ab,...ibjk->...aijk', Om, dGup)
    m11 = (E('...ab,...ibjk->...aijk', Om, dGup)+E('...ab,...bic,...cjk->...aijk', Om, Gup, Gup)
           + E('...bai,...bjk->...aijk', Gup, Fr['F2'])+E('...aic,...cjk->...aijk', Fr['F2'], Gup)
           + d_f2-E('...ab,...bc,...icjk->...aijk', Om, t['ginv'], Fr['F3']))
    out['M11'] = m11
    out['M11_plus_Ct'] = m11+Ct
    if Ff is not None:
        l11 = (-2*E('...iajk->...aijk', dImQ)-E('...cd,...cia,...djk->...aijk', Om, Gup, Gup)
               - E('...cia,...cjk->...aijk', Gup, Ff['F2'])+E('...cjk,...cia->...aijk', Gup, Ff['F2'])
               - E('...iajk->...aijk', Ff['F5'])+Ct)
        out['L11'] = l11
    # Difference L11 - M11 split into term groups (both sides use verified frame sums F2, F3, F5):
    #   G1 = d_iOmega_ab Gamma^b_jk
    #   G2 = -Omega_ab Gamma^b_ic Gamma^c_jk - Omega_cd Gamma^c_ia Gamma^d_jk
    #   G3 = -2 Gamma^c_ia F2_{c,jk}
    #   G4 = Gamma^c_jk F2_{c,ia} - F2_{a,ic} Gamma^c_jk
    #   G5 = -F5_{ia,jk} + Omega_ab g^{bc} F3_{ic,jk}
    #   G6 = C_tilde_{a,ijk}
    out['M11_groups'] = dict(
        G1=E('...iab,...bjk->...aijk', dOm, Gup),
        G2=-E('...ab,...bic,...cjk->...aijk', Om, Gup, Gup)-E('...cd,...cia,...djk->...aijk', Om, Gup, Gup),
        G3=-2*E('...cia,...cjk->...aijk', Gup, Fr['F2']),
        G4=E('...cjk,...cia->...aijk', Gup, Fr['F2'])-E('...aic,...cjk->...aijk', Fr['F2'], Gup),
        G5=-E('...iajk->...aijk', Fr['F5'])+E('...ab,...bc,...icjk->...aijk', Om, t['ginv'], Fr['F3']),
        G6=Ct)
    out['Q4a'] = E('...iajk->...aijk', dGam)-ggam-4*E('...ai,...jk->...aijk', g, g)
    out['Q4b'] = (E('...ab,...ibjk->...aijk', Om, dGup)+E('...ab,...bic,...cjk->...aijk', Om, Gup, Gup)
                  - 4*E('...ai,...jk->...aijk', Om, g))
    return out, C, Ct


def residual(lhs, rhs, mask):
    lhs, rhs = lhs[mask], rhs[mask]
    num = np.linalg.norm(lhs-rhs)
    return num, max(np.linalg.norm(lhs), np.linalg.norm(rhs))


def components(t, lhs, rhs, masked):
    """Residual per independent component (a, sorted ijk), max over orderings of (i, j, k)."""
    d = t['d']
    mask = t['mask'] if masked else np.ones_like(t['mask'])
    if masked and not mask.any():
        return dict(status='not applicable: det[g] masked everywhere'), None
    whole = np.linalg.norm(lhs[mask])
    out = {}
    for a in range(d):
        for ijk in itertools.combinations_with_replacement(range(d), 3):
            worst = 0.
            for perm in set(itertools.permutations(ijk)):
                num, den = residual(lhs[..., a, perm[0], perm[1], perm[2]], rhs[..., a, perm[0], perm[1], perm[2]], mask)
                worst = max(worst, num/max(den, 1e-12*whole, 1e-300))
            out[f'{AXES[a]},{"".join(AXES[x] for x in ijk)}'] = worst
    return out, max(out.values())


def two_band_t_forms(t):
    """Q4c, P1, P2 and the Gaussian-curvature ratio (2D)."""
    g, Om, Gam, T, Gup = t['g'], t['Om'], t['Gam'], t['T'], t['Gup']
    E = np.einsum
    q4c = -(E('...ab,...bij->...aij', Om, Gup)+E('...ib,...bja->...aij', Om, Gup)+E('...jb,...bai->...aij', Om, Gup))/6
    out = dict(Q4c=(T, q4c, True))
    if t['d'] == 2:
        adj = np.stack([np.stack([g[..., 1, 1], -g[..., 0, 1]], -1), np.stack([-g[..., 1, 0], g[..., 0, 0]], -1)], -2)
        eps = np.array([[0., 1.], [-1., 0.]])
        lhs_p1 = t['det'][..., None, None, None, None]*(t['Lam']-E('...iajk->...aijk', t['dGam'])+4*E('...ai,...jk->...aijk', g, g))
        rhs_p1 = -E('...bai,...bd,...djk->...aijk', Gam, adj, Gam)
        a_gam = E('ab,...bc,...cij->...aij', eps, adj, Gam)
        rhs_p2 = -(2/3)*(a_gam+E('...ija->...aij', a_gam)+E('...jai->...aij', a_gam))
        out['P1'] = (lhs_p1, rhs_p1, False)
        out['P2'] = (Om[..., 0, 1, None, None, None]*T, rhs_p2, False)
        ddg = t['ddg']
        r = (0.5*(2*ddg[..., 0, 1, 0, 1]-ddg[..., 0, 0, 1, 1]-ddg[..., 1, 1, 0, 0])
             + E('...ef,...e,...f->...', t['ginv'], Gam[..., :, 0, 1], Gam[..., :, 0, 1])
             - E('...ef,...e,...f->...', t['ginv'], Gam[..., :, 0, 0], Gam[..., :, 1, 1]))
        out['R_over_det'] = r/t['det']
    return out


def rank3_components(t, lhs, rhs, masked):
    d = t['d']
    mask = t['mask'] if masked else np.ones_like(t['mask'])
    if masked and not mask.any():
        return dict(status='not applicable: det[g] masked everywhere'), None
    whole = np.linalg.norm(lhs[mask])
    out = {}
    for ijk in itertools.combinations_with_replacement(range(d), 3):
        worst = 0.
        for perm in set(itertools.permutations(ijk)):
            num, den = residual(lhs[..., perm[0], perm[1], perm[2]], rhs[..., perm[0], perm[1], perm[2]], mask)
            worst = max(worst, num/max(den, 1e-12*whole, 1e-300))
        out[''.join(AXES[x] for x in ijk)] = worst
    return out, max(out.values())


def fhs_chern(vectors, n, d, i, j):
    """Fukui-Hatsugai-Suzuki lattice Chern number of band 0 in the (i, j) plane, averaged over other axes.

    Sign chosen to match the convention Omega_ij = iTr[P(d_iP d_jP - d_jP d_iP)], i.e. C = -(sum of plaquette phases)/(2 pi).
    """
    v = vectors[..., :, 0].reshape((n,)*d+(vectors.shape[-2],))
    link = lambda axis: (lambda x: x/np.abs(x))(np.sum(v.conj()*np.roll(v, -1, axis=axis), axis=-1))
    ui, uj = link(i), link(j)
    phase = np.angle(ui*np.roll(uj, -1, axis=i)*np.conj(np.roll(ui, -1, axis=j))*np.conj(uj))
    return float(-np.mean(phase.sum(axis=(i, j)))/(2*np.pi))


def diagnostics(t):
    d, Om, mask = t['d'], t['Om'], t['mask']
    n = t['n']
    out = dict(dimension=d, bands=int(t['nbands']), grid_points=int(mask.size), min_gap=float(t['gap'].min()),
               normal_frame_dimension=int(t['frame_dim']), masked_fraction=float(1-mask.mean()),
               eq9_max_abs_Tr_N_dP=t['eq9'])
    planes = {}
    for i, j in itertools.combinations(range(d), 2):
        om = Om[..., i, j].reshape((n,)*d)
        flux = om.sum(axis=(i, j))*(2*np.pi/n)**2/(2*np.pi)
        planes[f'C_{AXES[i]}{AXES[j]}_riemann_sum'] = float(np.mean(flux))
        planes[f'C_{AXES[i]}{AXES[j]}_lattice'] = fhs_chern(t['vectors'], n, d, i, j)
        planes[f'{AXES[i]}{AXES[j]}_sign_change'] = bool(om.min() < 0 < om.max())
        planes[f'{AXES[i]}{AXES[j]}_min_abs_over_max_abs'] = float(np.abs(om).min()/np.abs(om).max())
    out.update(planes)
    if d == 2 and mask.any():
        rho = Om[..., 0, 1][mask]**2/(4*t['det'][mask])
        out['rho'] = dict(median=float(np.median(rho)), min=float(rho.min()), max=float(rho.max()))
    if t['frame_dim'] and mask.any():
        f2 = t['Fr']['F2']
        e_tensor = -(f2+np.einsum('...ija->...aij', f2)+np.einsum('...jai->...aij', f2))/6
        out['normal_part_of_T'] = float(np.linalg.norm(e_tensor[mask])/np.linalg.norm(t['T'][mask]))
    return out


def main():
    start = time.perf_counter()
    results = {}
    for name, family, model in models():
        n = 16 if model.metadata.dimensionality == 3 else 64
        t = build(model, n)
        rhs, _, _ = rhs_all(t)
        row = dict(family=family, diagnostics=diagnostics(t), identities={})
        for key, lhs_name, masked in (('I4', 'Lt', False), ('I1', 'Lam', False), ('L10', 'Lam', True), ('L11', 'Lt', True),
                                      ('M10', 'Lam', True), ('M10_minus_C', 'Lam', True), ('M11', 'Lt', True), ('M11_plus_Ct', 'Lt', True),
                                      ('Q4a', 'Lam', True), ('Q4b', 'Lt', True)):
            if key in rhs:
                comp, worst = components(t, t[lhs_name], rhs[key], masked)
                row['identities'][key] = dict(max=worst, components=comp)
        # Lambda antisymmetry relation of Q.2: Lambda_{a,ijk} - Lambda_{i,ajk} = d_iGamma_{a,jk} - d_aGamma_{i,jk}
        lam, dgam = t['Lam'], t['dGam']
        lhs = lam-np.einsum('...iajk->...aijk', lam)
        rhs_anti = np.einsum('...iajk->...aijk', dgam)-dgam
        comp = {}
        whole = np.linalg.norm(lhs)
        for ix in itertools.product(range(t['d']), repeat=4):
            num, den = residual(lhs[..., ix[0], ix[1], ix[2], ix[3]], rhs_anti[..., ix[0], ix[1], ix[2], ix[3]], np.ones_like(t['mask']))
            comp[''.join(AXES[x] for x in ix)] = num/max(den, 1e-12*whole, 1e-300)
        row['identities']['Lambda_antisymmetry'] = dict(max=max(comp.values()), components=comp)
        forms = two_band_t_forms(t)
        for key in ('Q4c', 'P1', 'P2'):
            if key in forms:
                lhs_t, rhs_t, masked = forms[key]
                fn = rank3_components if key != 'P1' else components
                comp, worst = fn(t, lhs_t, rhs_t, masked)
                row['identities'][key] = dict(max=worst, components=comp)
        if t['mask'].any():
            # Levi-Civita derivative of the Berry curvature (diagnostic for G1 + G2 = 0):
            # nabla_iOmega_ab = d_iOmega_ab - Gamma^c_ia Omega_cb - Gamma^c_ib Omega_ac
            nab = (t['dOm']-np.einsum('...cia,...cb->...iab', t['Gup'], t['Om'])
                   - np.einsum('...cib,...ac->...iab', t['Gup'], t['Om']))
            m = t['mask']
            row['identities']['nabla_Omega_relative'] = dict(max=float(np.linalg.norm(nab[m])/np.linalg.norm(t['dOm'][m])))
        if 'R_over_det' in forms and t['mask'].any():
            ratio = forms['R_over_det'][t['mask']]
            row['identities']['R_over_det_minus_4'] = dict(max=float(np.max(np.abs(ratio-4))/4), median_ratio=float(np.median(ratio)))
        mask = t['mask']
        if mask.any() and 'L11' in rhs:
            groups = rhs['M11_groups']
            scale = np.linalg.norm(t['Lt'][mask])
            total = sum(groups.values())
            row['M11_difference'] = dict(
                relative_norms={k: float(np.linalg.norm(v[mask])/scale) for k, v in groups.items()},
                M11_residual_overall=float(np.linalg.norm((t['Lt']-rhs['M11'])[mask])/scale),
                groups_close_M11=float(np.linalg.norm((t['Lt']-rhs['M11']-total)[mask])/scale),
                M10_minus_Lambda_equals_C=float(np.linalg.norm((rhs['M10']-t['Lam']-
                                                                  (rhs['M10']-rhs['M10_minus_C']))[mask])/np.linalg.norm(t['Lam'][mask])))
        results[name] = row
        ids = row['identities']
        print(f"{name:16s} {family:22s} mask {row['diagnostics']['masked_fraction']:.2f}",
              ' '.join(f"{k}={v['max']:.1e}" if isinstance(v.get('max'), float) else f"{k}=n/a" for k, v in ids.items()))
    write(HERE/'results'/'identities.json', dict(seconds=time.perf_counter()-start, models=results))


if __name__ == '__main__':
    main()
