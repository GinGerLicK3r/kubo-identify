"""Recorded numbers for the normal-frame checks of Phase 1b Task B (the tests assert thresholds only).

python normal_frame_checks.py   (from this folder; writes results/normal_frame_checks.json)

Embedding checks: lowest band of random 3x3 and 4x4 Hamiltonians (seeds 31, 32, 41, 42), N = 64.
Two-band: H1 and QWZ (m = 1). All a'-sum comparisons on points where det[g] passes the mask.
Every value is max|left - right| / max|right| unless named otherwise.
"""
import numpy as np
from identities import HERE, write
from fourier_model import random_model, qwz_model, grid
from s2_family import S2Model
from qgeom.geometry.projector_jets import model_jets, projector_jets, multi_indices
import qgeom.geometry.normal_bundle as nb

H1 = dict(s=0.85, tx=0.9, ty=1.1, u=0.15, v=-0.1, m=3.35, zx=0.9, zy=0.75, zm=0.2, a=0.16, b=-0.11, c=0.08)


def rel(a, b):
    return float(np.max(np.abs(a-b))/max(np.max(np.abs(b)), 1e-300))


def setup(model, phases=None):
    k = grid(64).reshape(-1, 2)
    jets = model_jets(model, k, {}, multi_indices(2, 3))
    e, u = np.linalg.eigh(jets[()])
    if phases is not None:
        u = u*np.exp(2j*np.pi*phases.uniform(size=e.shape))[..., None, :]
    pj = projector_jets(e, u, jets, 0, multi_indices(2, 3))
    t = nb.geometric_tensors(pj, 2)
    ginv, mask, _ = nb.inverse_metric(t['g'])
    frame = nb.normal_frame(u, pj)
    return u, pj, t, ginv, mask, frame


def main():
    out = {}
    rng = np.random.default_rng(7)
    for n, seed in ((3, 31), (3, 32), (4, 41), (4, 42)):
        model = random_model(n, seed)
        u, pj, t, ginv, mask, frame = setup(model)
        obj = nb.frame_objects(u, pj, frame)
        fs, ff = nb.frame_sums(frame, obj), nb.frame_free_sums(pj, t, ginv, u)
        gram = np.einsum('...ma,...mb->...ab', frame.conj(), frame)
        row = dict(normal_dimension=int(frame.shape[-1]), masked_fraction=float(1-mask.mean()),
                   re_gram_minus_identity=float(np.max(np.abs(gram.real-np.eye(frame.shape[-1])))),
                   max_abs_overlap_with_V=float(np.max(np.abs(np.einsum('...ma,...m->...a', frame.conj(), u[..., :, 0])))),
                   eq9_max_abs=float(max(np.max(np.abs(np.trace(obj['N']@pj[(b,)][..., None, :, :], axis1=-2, axis2=-1))) for b in (0, 1))),
                   g_tilde_minus_identity=float(np.max(np.abs(obj['g_tilde']-np.eye(frame.shape[-1])))))
        row.update({f'{k}_frame_vs_frame_free': rel(fs[k][mask], ff[k][mask]) for k in ('F1', 'F2', 'F3', 'F4', 'F5', 'F6')})
        # gauge and O(2n - 4) rotation
        gauged = setup(model, phases=np.random.default_rng(9))
        fg = nb.frame_sums(gauged[5], nb.frame_objects(gauged[0], gauged[1], gauged[5]))
        r, _ = np.linalg.qr(rng.normal(size=(frame.shape[-1],)*2))
        fr = nb.frame_sums(frame@r, nb.frame_objects(u, pj, frame@r))
        row['gauge_max'] = max(rel(fg[k], fs[k]) for k in fs)
        row['frame_rotation_max'] = max(rel(fr[k], fs[k]) for k in fs)
        # F0 with a random off-diagonal Hermitian X
        p = pj[()]
        q = np.eye(n)-p
        x = p@(rng.normal(size=p.shape)+1j*rng.normal(size=p.shape))@q
        x = x+np.swapaxes(x.conj(), -1, -2)
        coef = 0.5*np.trace(obj['N']@x[..., None, :, :], axis1=-2, axis2=-1).real
        row['F0'] = rel(np.einsum('...f,...fmn->...mn', coef, obj['N'])[mask], nb.tangent_completeness(x, pj, ginv, 2)[mask])
        # block decomposition
        row['block_decomposition'] = max(rel(nb.block_decomposition(pj, t, ginv, fs['F1'], i, j)[mask], pj[(i, j)][mask])
                                         for i, j in ((0, 0), (0, 1), (1, 1)))
        # counter-test: i|a'> satisfies Eq. (8) but Tr[N_{ia'} d_bP] = Omega_tilde_{ba'}
        n_rot = nb.mixing_operators(u, 1j*frame)
        tr = np.stack([np.trace(n_rot@pj[(b,)][..., None, :, :], axis1=-2, axis2=-1).real for b in (0, 1)], -2)
        row['counter_test_Tr_N_ia_dP_minus_Omega_tilde'] = rel(tr, obj['Omega_tilde'])
        row['counter_test_max_abs_Tr_N_ia_dP'] = float(np.max(np.abs(tr)))
        out[f'EMB_n{n}_s{seed}'] = row
        print(f'EMB_n{n}_s{seed}', {k: (f'{v:.1e}' if isinstance(v, float) else v) for k, v in row.items()})
    for name, model in (('H1', S2Model(H1)), ('QWZ_m1', qwz_model(1.0))):
        u, pj, t, ginv, mask, frame = setup(model)
        ff = nb.frame_free_sums(pj, t, ginv, u)
        scale = dict(F1=np.max(np.abs(pj[(0, 0)])), F2=np.max(np.abs(t['ImQ3'])), F3=np.max(t['g'])**2,
                     F4=np.max(t['g']), F5=np.max(t['g'])**2, F6=1.)
        row = dict(normal_dimension=int(frame.shape[-1]), masked_fraction=float(1-mask.mean()))
        row.update({f'{k}_frame_free_over_scale': float(np.max(np.abs(ff[k][mask]))/scale[k]) for k in scale})
        row['B2'] = max(rel(nb.two_band_block(pj, t, ginv, i, j)[mask], pj[(i, j)][mask]) for i, j in ((0, 0), (0, 1), (1, 1)))
        out[name] = row
        print(name, {k: (f'{v:.1e}' if isinstance(v, float) else v) for k, v in row.items()})
    write(HERE/'results'/'normal_frame_checks.json', out)


if __name__ == '__main__':
    main()
