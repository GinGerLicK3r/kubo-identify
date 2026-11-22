"""Phase 5 Task H1: collapsed computational forms of the internal band sums of the correction (option C), each checked
numerically. These forms are NOT invariants: they contain the complement projector (𝕀 − P^ν − P^γ − …) and, for an
energy weight, H.

python h1_forms.py -> results/h1_forms.json

Rule (band selection, conventions Section 3; as Phase 4b F2): for a summed band τ ∉ X with a, b ∈ X,
  Σ_{τ∉X} e^{aτ}_x e^{τb}_y = P^a ∂_xP^a (𝕀 − Σ_{c∈X} P^c) ∂_yP^b P^b,
  Σ_{τ∉X} (ε^τ − ε^ν) e^{aτ}_x e^{τb}_y = P^a ∂_xP^a (𝕀 − Σ_{c∈X} P^c)(H − ε^ν) ∂_yP^b P^b,
and, for one band α ∉ {τ}: Q^{ατ}_{jk} = −Tr[e^{τα}_j e^{ατ}_k], so
  Σ_{τ∉X} (ε^τ − ε^ν) Q^{ατ}_{jk} = −Tr[P^α ∂_kP^α (𝕀 − Σ_{c∈X} P^c)(H − ε^ν) ∂_jP^α P^α]   (g = Re[Q], Ω = −2 Im[Q]).
The forms (F-labels as in the write-up):
  F1  the double internal sum of the factor-1 block (J7): the τ sum collapsed, σ kept;
  F2  the σ sums of J7 next to the explicit μ of the (ε^μ − ε^ν) block (two link positions);
  F3  the energy-weighted μ sums of the (ε^μ − ε^ν) block: the pair forms g^{νμ}, Ω^{νμ}, g^{γμ}, Ω^{γμ}, and the J6 traces
      whose μ link carries no derivative;
  F4  unit-weight single sums: the triple Σ_σ Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k] (and so ∂ of it), and the J6 trace
      Σ_σ Tr[e^{νσ}_h e^{σγ}_i ∂_k e^{γν}_j].
No single-trace collapsed form: weighted sums of ∂(triple) and of J6 traces whose derivative sits on a link of the summed
band (the derivative acts on P^μ), unit-weight J6 sums with the derivative on the summed link, and the velocity-weighted
v^μ sums (they would need Σ_μ P^μ ∂H P^μ). Those stay as explicit internal sums.
Each identity is checked as a complex trace, every letter assignment drawn at random (12 per form), random bands, on PHU_S6
(3D n = 6) and PHU_S1 (2D n = 6), 8 random points; worst |left − right| / max |left|.
"""
import itertools
import numpy as np
from common5 import RESULTS, models, build, write, log
from qgeom.geometry.multiband_jets import model_band_jets


def tools(ctx):
    P, H = ctx['P'], ctx['H']
    n = ctx['bands']
    I = np.eye(P[0][()].shape[-1])
    p = lambda a, *x: P[a][tuple(sorted(x))]
    e = lambda a, b, x: 1j*p(a)@p(b, x)@p(b)
    de = lambda a, b, x, y: 1j*(p(a, y)@p(b, x)@p(b)+p(a)@p(b, x, y)@p(b)+p(a)@p(b, x)@p(b, y))
    R = lambda X: I-sum(p(c) for c in X)
    eps = lambda a: ctx['eps'][a][()][..., None, None]
    Hm = H[()]
    tr = lambda m: np.trace(m, axis1=-2, axis2=-1)
    return p, e, de, R, eps, Hm, tr, n


def forms(ctx, nu, ga, mu, ax):
    """[(label, left, right)] for one band choice and letters ax = (i, j, h, k)."""
    p, e, de, R, eps, Hm, tr, n = tools(ctx)
    i, j, h, k = ax
    others = [b for b in range(n) if b not in (nu, ga)]
    rest = [b for b in others if b != mu]
    W = lambda a: (eps(a)-eps(nu))
    out = []
    # F1: Σ_σ Σ_{τ∉{ν,γ,σ}} Tr[e^{νγ}_i e^{γσ}_h e^{στ}_j e^{τν}_k]
    L = sum(tr(e(nu, ga, i)@e(ga, s, h)@e(s, t, j)@e(t, nu, k)) for s in others for t in others if t != s)
    Rr = sum(tr(e(nu, ga, i)@e(ga, s, h)@p(s)@p(s, j)@R((nu, ga, s))@p(nu, k)@p(nu)) for s in others)
    out.append(('F1 Σ_σ Σ_{τ∉{ν,γ,σ}} Tr[e^{νγ}_i e^{γσ}_h e^{στ}_j e^{τν}_k] = Σ_σ Tr[e^{νγ}_i e^{γσ}_h P^σ ∂_jP^σ (𝕀 − P^ν − P^γ − P^σ) ∂_kP^ν P^ν]', L, Rr))
    # F2: σ sums next to μ
    L = sum(tr(e(nu, ga, i)@e(ga, mu, h)@e(mu, s, j)@e(s, nu, k)) for s in rest)
    Rr = tr(e(nu, ga, i)@e(ga, mu, h)@p(mu)@p(mu, j)@R((nu, ga, mu))@p(nu, k)@p(nu))
    out.append(('F2a Σ_{σ∉{ν,γ,μ}} Tr[e^{νγ}_i e^{γμ}_h e^{μσ}_j e^{σν}_k] = Tr[e^{νγ}_i e^{γμ}_h P^μ ∂_jP^μ (𝕀 − P^ν − P^γ − P^μ) ∂_kP^ν P^ν]', L, Rr))
    L = sum(tr(e(nu, ga, i)@e(ga, s, h)@e(s, mu, j)@e(mu, nu, k)) for s in rest)
    Rr = tr(e(nu, ga, i)@p(ga)@p(ga, h)@R((nu, ga, mu))@p(mu, j)@p(mu)@e(mu, nu, k))
    out.append(('F2b Σ_{σ∉{ν,γ,μ}} Tr[e^{νγ}_i e^{γσ}_h e^{σμ}_j e^{μν}_k] = Tr[e^{νγ}_i P^γ ∂_hP^γ (𝕀 − P^ν − P^γ − P^μ) ∂_jP^μ P^μ e^{μν}_k]', L, Rr))
    # F3: energy-weighted μ sums
    for a, A in ((nu, 'ν'), (ga, 'γ')):
        L = sum(W(m)[..., 0, 0]*tr(p(m)@p(a, j)@p(m, k)) for m in others)          # Σ_μ (ε^μ − ε^ν) Q^{aμ}_{jk}
        Rr = -tr(p(a)@p(a, k)@R((nu, ga))@(Hm-eps(nu)*np.eye(Hm.shape[-1]))@p(a, j)@p(a))
        out.append((f'F3 Σ_μ (ε^μ − ε^ν) Q^{{{A}μ}}_{{jk}} = −Tr[P^{A} ∂_kP^{A} (𝕀 − P^ν − P^γ)(H − ε^ν) ∂_jP^{A} P^{A}]  (g = Re, Ω = −2 Im)', L, Rr))
    Hn = Hm-eps(nu)*np.eye(Hm.shape[-1])
    for x, y, lab in ((h, i, 'h, i'), (i, h, 'i, h')):
        L = sum(W(m)[..., 0, 0]*tr(e(nu, m, x)@e(m, ga, y)@de(ga, nu, j, k)) for m in others)
        Rr = tr(p(nu)@p(nu, x)@R((nu, ga))@Hn@p(ga, y)@p(ga)@de(ga, nu, j, k))
        out.append((f'F3 Σ_μ (ε^μ − ε^ν) Tr[e^{{νμ}}_{lab[0]} e^{{μγ}}_{lab[-1]} ∂_k e^{{γν}}_j] = Tr[P^ν ∂_{lab[0]}P^ν (𝕀 − P^ν − P^γ)(H − ε^ν) ∂_{lab[-1]}P^γ P^γ ∂_k e^{{γν}}_j]', L, Rr))
    # F4: unit-weight single sums
    L = sum(tr(e(nu, ga, i)@e(ga, s, j)@e(s, nu, k)) for s in others)
    Rr = tr(e(nu, ga, i)@p(ga)@p(ga, j)@R((nu, ga))@p(nu, k)@p(nu))
    out.append(('F4 Σ_σ Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k] = Tr[e^{νγ}_i P^γ ∂_jP^γ (𝕀 − P^ν − P^γ) ∂_kP^ν P^ν]', L, Rr))
    L = sum(tr(e(nu, s, h)@e(s, ga, i)@de(ga, nu, j, k)) for s in others)
    Rr = tr(p(nu)@p(nu, h)@R((nu, ga))@p(ga, i)@p(ga)@de(ga, nu, j, k))
    out.append(('F4 Σ_σ Tr[e^{νσ}_h e^{σγ}_i ∂_k e^{γν}_j] = Tr[P^ν ∂_hP^ν (𝕀 − P^ν − P^γ) ∂_iP^γ P^γ ∂_k e^{γν}_j]', L, Rr))
    return out


def main():
    rng = np.random.default_rng(20261180)
    out = {}
    for case in ('PHU_S6', 'PHU_S1'):
        p = models()[case]
        d, n = p['dimension'], p['bands']
        k = rng.uniform(-np.pi, np.pi, (8, d))
        ctx = model_band_jets(build(p), k, 2)
        worst = {}
        for _ in range(12):
            nu, ga, mu = [int(x) for x in rng.choice(n, 3, replace=False)]
            ax = tuple(int(x) for x in rng.integers(0, d, 4))
            for lab, L, Rr in forms(ctx, nu, ga, mu, ax):
                s = max(float(np.abs(L).max()), 1e-300)
                worst[lab] = max(worst.get(lab, 0.), float(np.abs(L-Rr).max())/s)
        out[case] = worst
        log(f'{case}: worst over the forms {max(worst.values()):.1e}')
    out['worst'] = max(max(v.values()) for v in out.values() if isinstance(v, dict))
    write(RESULTS/'h1_forms.json', out)
    log(f"computational forms: worst {out['worst']:.1e}")


if __name__ == '__main__':
    main()
