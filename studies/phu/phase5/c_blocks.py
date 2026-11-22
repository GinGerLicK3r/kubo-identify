"""Phase 5 Task C: the correction label split exactly into energy-monomial blocks, and a test of Appendix B4.

python c_blocks.py [case ...]   -> cache/blocks_<case>.npz (not committed), results/c_blocks.json (hashes, norms, checks)

Method. At fixed projector jets, the energy jets of every band (ε^α, v^α_a = ∂_aε^α, ∂_a∂_bε^α, ∂_a∂_b∂_cε^α) are free
variables x. H jets are built from them, ∂^A H = Σ_α Σ_{(B, C) splits of A} ∂^Bε^α ∂^C P^α (Leibniz over derivative
positions), and the B1 series (correction.correction_label, the exact jets of the conserved-minus-midpoint summand) is
evaluated on these jets. For each ordered pair (ν, γ), with Δ = ε^γ − ε^ν:
  1. one evaluation per variable (x → x + e_v) gives the change c_v of the label; for the energies ε^μ with μ ∉ {ν, γ} and
     for every derivative variable this is the coefficient of that variable if the label is linear in it;
  2. block model: C(x) = G_1 + Σ_{μ∉{ν,γ}} G_{ε^μ} (ε^μ − ε^ν)/Δ + Σ_v G_v x_v/Δ  (v over every derivative variable of every
     band), with G = Δ₀ c at the base point and G_1 = C(x₀) − (the rest at x₀). This is the most general form that is
     linear in those variables, invariant under a common energy shift and under a common scale of all energy jets;
  3. validation: at 12 random energy settings (every variable of every band changed by order one, all zeroth-order
     energies redrawn with spacings >= 0.3) the block model must reproduce the label. Any quadratic dependence (two
     velocities, (ε^μ − ε^ν)², a velocity times an energy difference, ...), any other power of Δ, or a missing invariance
     would leave a residual. Separate checks: common scale of all energy jets (×2, ×0.5); common shift by c + b_a k^a +
     ½ a_ab k^a k^b (+ cubic) of every band's energy (adds a multiple of 𝕀 to H).
Reported per block: the norm of G relative to the norm of the label (RMS over points, pairs and components). Blocks of
Appendix B4: 1, (ε^μ − ε^ν)/Δ, v^ν, v^γ, v^μ, ∂∂ε^ν, ∂∂ε^γ (each over Δ); the velocity blocks in difference form require
G_{v^ν} = −(G_{v^γ} + Σ_μ G_{v^μ}), and G_{∂∂ε^ν} = −G_{∂∂ε^γ}. Outside the list: ∂∂ε^μ, any ∂³ε, a nonzero validation
residual. Stop condition (checkpoint 2): a block outside the list above 1e-10 relative.
Data: one model per (d, n), n = 4, 5, 6, normal or Chern; 16 random points. The base point x₀ is the model's own energy
jets (the label there is checked against b_labels' correction label).
"""
import sys
import numpy as np
from common5 import HERE, RESULTS, models, build, write, read, sha256, log
from qgeom.geometry.multiband_jets import model_band_jets, leibniz_splits
from qgeom.geometry.projector_jets import multi_indices
import correction as cr
from labels import jet_context, pairs

CASES = ['PHU_M5', 'PHU_F1', 'PHU_S1', 'PHU_M12', 'PHU_F3', 'PHU_S6']
POINTS = 16
DRAWS = 12
CACHE = HERE/'cache'
STOP = 1e-10


def variables(d, n):
    """Energy-jet variables: (band, multi-index), multi-indices sorted, orders 0..3."""
    idx = [()]+[tuple(i) for i in multi_indices(d, 3)]
    return [(b, I) for b in range(n) for I in idx]


def synthetic_ctx(ctx3, X, var):
    """Label-code context with H jets built from the projector jets and energy jets X (batch, points, n_vars)."""
    d, n = ctx3['dimension'], ctx3['bands']
    pos = {v: t for t, v in enumerate(var)}
    E = [{I: X[..., pos[(b, I)]] for (bb, I) in var if bb == b} for b in range(n)]
    H = {}
    for (b0, A) in var:
        if b0:
            continue
        H[A] = sum(E[b][tuple(sorted(B))][..., None, None]*ctx3['P'][b][tuple(sorted(C))]
                   for b in range(n) for B, C in leibniz_splits(A))
    return dict(dimension=d, bands=n, H=H, P=ctx3['P'], eps=E, energies=X[..., [pos[(b, ())] for b in range(n)]])


def evaluate(ctx3, X, var):
    return cr.correction_label(synthetic_ctx(ctx3, X, var))       # (batch, points, pairs, d, d, ms)


def run_case(case, p, rng):
    d, n = p['dimension'], p['bands']
    model = build(p)
    k = rng.uniform(-np.pi, np.pi, (POINTS, d))
    ctx3 = model_band_jets(model, k, 3, h_order=3)
    var = variables(d, n)
    m = len(var)
    x0 = np.stack([ctx3['eps'][b][I] for b, I in var], axis=-1)            # (points, m)
    # consistency: synthetic H jets at x0 equal the model's H jets
    hsyn = synthetic_ctx(ctx3, x0[None], var)['H']
    h_err = max(float(np.abs(hsyn[A][0]-ctx3['H'][A]).max()) for A in hsyn)
    # base, unit steps
    X = np.concatenate([x0[None], x0[None]+np.eye(m)[:, None, :]], axis=0)  # (1 + m, points, m)
    C = evaluate(ctx3, X, var)
    imag = float(np.abs(C.imag).max()/np.abs(C.real).max())
    C = C.real
    base, c = C[0], C[1:]-C[0]                                             # c: (m, points, pairs, d, d, ms)
    ref = cr.correction_label(jet_context(model, k)).real
    base_vs_b1 = float(np.abs(base-ref).max()/np.abs(ref).max())
    prs = pairs(n)
    order = np.array([len(I) for _, I in var])
    band = np.array([b for b, _ in var])
    G = np.zeros_like(c)                                                    # G_v per variable (zeroth order: G_{ε^μ})
    G1 = np.zeros_like(base)
    for t, (nu, ga) in enumerate(prs):
        gap = (x0[:, var.index((ga, ()))]-x0[:, var.index((nu, ()))])     # (points,)
        use = ~((order == 0) & ((band == nu) | (band == ga)))
        G[use, :, t] = c[use, :, t]*gap[None, :, None, None, None]
        # x_v/Δ at x0: zeroth order uses ε^μ − ε^ν
        xv = x0.T.copy()                                                    # (m, points)
        xv[order == 0] = xv[order == 0]-x0[:, var.index((nu, ()))][None]
        G1[:, t] = base[:, t]-np.einsum('mpabc,mp->pabc', G[use, :, t], xv[use]/gap[None])

    def predict(Xn):
        out = np.repeat(G1[None], len(Xn), 0)
        for t, (nu, ga) in enumerate(prs):
            gap = Xn[..., var.index((ga, ()))]-Xn[..., var.index((nu, ()))]         # (draws, points)
            xv = np.moveaxis(Xn, -1, 0).copy()                                       # (m, draws, points)
            xv[order == 0] = xv[order == 0]-Xn[..., var.index((nu, ()))][None]
            use = ~((order == 0) & ((band == nu) | (band == ga)))
            out[:, :, t] += np.einsum('mpabc,mdp->dpabc', G[use, :, t], xv[use]/gap[None])
        return out
    # validation draws
    sig = {o: float(np.sqrt(np.mean(x0[:, order == o]**2))) for o in range(1, 4)}
    Xv = []
    for _ in range(DRAWS):
        xn = x0.copy()
        for o in range(1, 4):
            xn[:, order == o] += sig[o]*rng.normal(size=(POINTS, int((order == o).sum())))
        e = np.cumsum(rng.uniform(0.3, 1.5, (POINTS, n)), axis=1)+rng.uniform(-2, 2, (POINTS, 1))
        for b in range(n):
            xn[:, var.index((b, ()))] = e[:, b]
        Xv.append(xn)
    Xv = np.array(Xv)
    Cv = evaluate(ctx3, Xv, var).real
    resid = float(np.abs(Cv-predict(Xv)).max()/np.abs(Cv).max())
    # scale and shift
    Cs = evaluate(ctx3, np.array([2*x0, .5*x0]), var).real
    scale_err = float(np.abs(Cs-base[None]).max()/np.abs(base).max())
    sh = np.zeros((2, POINTS, m))
    for s in range(2):
        for I in set(I for _, I in var):
            sh[s][:, [var.index((b, I)) for b in range(n)]] = rng.normal()      # the same for every band
    Csh = evaluate(ctx3, x0[None]+sh, var).real
    shift_err = float(np.abs(Csh-base[None]).max()/np.abs(base).max())
    # block norms (relative RMS)
    norm = lambda a: float(np.sqrt(np.mean(a**2)))
    lab = norm(base)
    blocks = {}
    roles = {}
    for t, (nu, ga) in enumerate(prs):
        for v, (b, I) in enumerate(var):
            role = 'ν' if b == nu else 'γ' if b == ga else 'μ'
            kind = ['ε', 'v', '∂∂ε', '∂∂∂ε'][len(I)]
            if kind == 'ε' and role != 'μ':
                continue
            roles.setdefault(f'{kind}^{role}', []).append(G[v, :, t])
    for key, arrs in roles.items():
        blocks[key] = norm(np.array(arrs))/lab*np.sqrt(len(arrs)/len(prs))   # per pair, summed over its variables
    blocks['1'] = norm(G1)/lab
    # difference relations
    vel_rel = acc_rel = 0.
    for t, (nu, ga) in enumerate(prs):
        for I in set(I for _, I in var if len(I) in (1, 2)):
            tot = sum(G[var.index((b, I)), :, t] for b in range(n))
            sc = max(np.abs(G[var.index((b, I)), :, t]).max() for b in range(n))+1e-300
            if len(I) == 1:
                vel_rel = max(vel_rel, float(np.abs(tot).max()/sc))
            else:
                acc_rel = max(acc_rel, float(np.abs(G[var.index((nu, I)), :, t]+G[var.index((ga, I)), :, t]).max()/sc))
    predicted = {'1', 'ε^μ', 'v^ν', 'v^γ', 'v^μ', '∂∂ε^ν', '∂∂ε^γ'}
    outside = {kk: vv for kk, vv in blocks.items() if kk not in predicted}
    CACHE.mkdir(exist_ok=True)
    f = CACHE/f'blocks_{case}.npz'
    np.savez(f, k=k, G1=G1, G=G, var_band=band, var_index=np.array([str(I) for _, I in var]), x0=x0,
             label=base, pairs=np.array(prs))
    r = dict(d=d, n=n, category=p['category'], points=POINTS, variables=m, evaluations=1+m+DRAWS+4,
             synthetic_H_vs_model=h_err, imag_over_max=imag, base_vs_b1_label=base_vs_b1,
             validation_residual=resid, scale_invariance=scale_err, shift_invariance=shift_err,
             block_norm_over_label=blocks, velocity_difference_relation=vel_rel, acceleration_difference_relation=acc_rel,
             outside_list=outside, stop=bool(max(list(outside.values())+[resid, vel_rel, acc_rel]) > STOP),
             file=str(f.relative_to(HERE)), sha256=sha256(f))
    return r


def main(cases):
    rng = np.random.default_rng(20261124)
    sets = models()
    out_path = RESULTS/'c_blocks.json'
    out = read(out_path) if out_path.exists() else dict(points=POINTS, draws=DRAWS, stop_threshold=STOP, models={})
    for case in (cases or CASES):
        r = run_case(case, sets[case], rng)
        out['models'][case] = r
        write(out_path, out)
        log(f'{case}: {r}')
    out['any_stop'] = any(m['stop'] for m in out['models'].values())
    write(out_path, out)
    log(f'any stop condition: {out["any_stop"]}')


if __name__ == '__main__':
    main(sys.argv[1:])
