"""Phase 2 Task F: assemble the Laurent coefficients of K^VV_ij[k, q x_hat] from the identified F^(n).

python assemble.py            (symbolic part only; writes results/assembly_symbolic.json)
python assemble.py --check    (also the pointwise check against the exact Laurent series;
                               needs results/selection_freeze_*.json for n = 0..4)

Symbolic part (sympy). With t = q along x, e_m = d_x^m eps^V / m!, and
eps^V[k] - eps^V[k + t x_hat] = -t (e_1 + e_2 t + e_3 t^2 + ...),
  G_ij[t] = F_ij[t] / (t^2 (e_1 + e_2 t + ...)^2),   K_ij[t] = -i (G_ij[t] - G_ji[-t]),
with F_ij[t] = sum_n F^(n)_ij t^n and F^(n)_yx = conj(F^(n)_xy) (Hermiticity), F^(n)_xx, F^(n)_yy real.
Writing F^(n)_xy = r_n + i a_n gives the coefficients of t^p, p = -2..2, as polynomials in
r_n, a_n, F^(n)_xx, F^(n)_yy and 1/e_1.
Check part: F^(n) from the frozen fitted predictors (pruned and primary) and e_m from the exact
energy jets, compared pointwise with intraband_kernel.kernel_laurent_series on the points where
|v^V_x| > 5% of its median, on H1-H6 and PHU_X1-X6 (as in Task C.4). A channel whose exact
norm is below 1e-10 x the largest Laurent coefficient of that component is treated as zero, and
the norm of the assembled value relative to that scale is reported.
"""
import sys
import sympy as sp
import numpy as np
from common import HERE, ROOT, grid, read, write, make_model

t = sp.symbols('t')
E = sp.symbols('e1:6')
R = sp.symbols('r0:5', real=True)
A = sp.symbols('a0:5', real=True)
FXX = sp.symbols('Fxx0:5', real=True)
FYY = sp.symbols('Fyy0:5', real=True)


def laurent():
    inv = sp.series(1/(sum(E[m]*t**m for m in range(5)))**2, t, 0, 5).removeO()
    f = dict(xx=sum(FXX[n]*t**n for n in range(5)), yy=sum(FYY[n]*t**n for n in range(5)),
             xy=sum((R[n]+sp.I*A[n])*t**n for n in range(5)), yx=sum((R[n]-sp.I*A[n])*t**n for n in range(5)))
    g = {key: sp.expand(value*inv) for key, value in f.items()}            # t^2 G_ij[t]
    out = {}
    for key in ('xx', 'xy', 'yx', 'yy'):
        rev = key[::-1]
        g_minus = sp.expand(g[rev].subs(t, -t))                               # t^2 G_ji[-t]
        k2 = sp.expand(-sp.I*(g[key]-g_minus))                                # t^2 K_ij[t]
        out[key] = {p: sp.simplify(k2.coeff(t, p+2)) for p in range(-2, 3)}
    out['A'] = {p: sp.simplify((out['xy'][p]-out['yx'][p])/2) for p in range(-2, 3)}
    out['S'] = {p: sp.simplify((out['xy'][p]+out['yx'][p])/2) for p in range(-2, 3)}
    return out


def numeric(expr, values):
    f = sp.lambdify(list(values), expr, 'numpy')
    return f(*values.values())


def check(symbolic):
    import qgeom.observables.intraband_kernel as ik
    from qgeom.geometry.projector_jets import model_jets, energy_jets, multi_indices
    from qgeom.geometry.intraband_library import intraband_context, design_matrix
    from fit import library_columns, CONFIG
    models = read(ROOT/'configs/Q1_2B_T005.json')['models']+read(HERE.parent/'q1_exact_geometry'/'heldout.json')['models']
    out = {}
    for variant in ('pruned', 'main'):
        predictors = {}
        for tname, spec in CONFIG['targets'].items():
            freeze = read(HERE/'results'/f'selection_freeze_{tname}_main.json') if (HERE/'results'/f'selection_freeze_{tname}_main.json').exists() else None
            if freeze is None:
                predictors[tname] = None                                  # identically zero label
                continue
            beta = freeze['pruned_beta'] if variant == 'pruned' else freeze['beta']
            predictors[tname] = (library_columns(spec['library'], 'main'), np.asarray(beta))
        rows = {}
        for p in models:
            model = make_model(p)
            k = grid(64).reshape(-1, 2)
            jets = model_jets(model, k, {}, multi_indices(2, 5))
            e, u = np.linalg.eigh(jets[()])
            context = intraband_context(e, u, jets)
            values = {}
            for n in range(5):
                for comp, sym in (('xx', FXX), ('yy', FYY)):
                    pr = predictors[f'n{n}_{comp}']
                    values[sym[n]] = design_matrix(pr[0], context)@pr[1]
                pr = predictors[f'n{n}_xy']
                values[R[n]] = design_matrix(pr[0], context)@pr[1]
                pr = predictors[f'n{n}_xy_im']
                values[A[n]] = np.zeros(len(k)) if pr is None else design_matrix(pr[0], context)@pr[1]
            ev = context['epsV']
            for m in range(1, 6):
                values[E[m-1]] = ev[(0,)*m]/np.prod(range(1, m+1))
            vx = np.abs(ev[(0,)])
            mask = vx > 0.05*np.median(vx)
            exact = ik.kernel_laurent_series(model, k, (1, 0), max_power=2)
            res = {}
            for key in ('xx', 'xy', 'yy', 'S', 'A'):
                for pw in range(-2, 3):
                    expr = symbolic[key][pw]
                    if expr == 0:
                        assembled = np.zeros(len(k))
                    else:
                        syms = sorted(expr.free_symbols, key=str)
                        assembled = sp.lambdify(syms, expr, 'numpy')(*[values[s] for s in syms])
                    ref = exact[key][pw][mask]
                    scale = max(np.linalg.norm(exact[key][q][mask]) for q in range(-2, 3))
                    res[f'{key},{pw}'] = float(np.linalg.norm(np.broadcast_to(assembled, k.shape[:1])[mask]-ref)/max(np.linalg.norm(ref), 1e-300)) \
                        if np.linalg.norm(ref) > 1e-10*scale else float(np.linalg.norm(np.broadcast_to(assembled, k.shape[:1])[mask])/scale)
            rows[p['case_id']] = dict(masked_fraction=float(1-mask.mean()), relative_error=res)
            print(variant, p['case_id'], {k2: f'{v:.1e}' for k2, v in res.items() if k2.startswith(('A,', 'S,-1', 'xx,1', 'yy,-1'))}, flush=True)
        out[variant] = rows
    return out


def main():
    symbolic = laurent()
    text = {key: {str(p): str(expr) for p, expr in d.items()} for key, d in symbolic.items()}
    result = dict(definitions='t = q (q || x); e_m = d_x^m eps^V/m!; F^(n)_xy = r_n + i a_n; Fxx_n, Fyy_n = F^(n)_xx, F^(n)_yy',
                  laurent=text)
    write(HERE/'results'/'assembly_symbolic.json', result)
    for key in ('A',):
        for p in range(-2, 3):
            print(f'K_{key} t^{p}:', text[key][str(p)])
    if '--check' in sys.argv:
        write(HERE/'results'/'assembly_check.json', check(symbolic))


if __name__ == '__main__':
    main()
