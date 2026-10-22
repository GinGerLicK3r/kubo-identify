"""Phase 2a, Task B: rewrite the fitted formulas with eps^V = eps^C - Delta (exact rational algebra).

python phase2a_epsv.py   (from this folder; writes results/formulas_epsV.md and results/phase2a_epsv.json)

Every fitted (pruned, frozen) formula, with coefficients replaced by their exact fractions (q <= 4000),
is rewritten by d^A eps^C -> d^A eps^V + d^A Delta, expanded and collected. Term counts are compared
for the (eps^C, Delta) and (eps^V, Delta) forms. The rewritten formula is checked numerically against
the original on H1 and PHU_G1.
"""
import numpy as np
from common import HERE, grid, write, development_models, make_model
from qgeom.geometry.projector_jets import model_jets, multi_indices
from qgeom.geometry.intraband_library import intraband_context
from phase2a_symbolic import fitted_polynomial, evaluate, name
from fit import CONFIG


def to_eps_v(poly):
    out = {}
    for atoms, c in poly.items():
        expansions = [()]
        for a in atoms:
            if a[0] == 'E' and a[1] == 'epsC':
                choices = [('E', 'epsV', a[2]), ('E', 'Delta', a[2])]
            else:
                choices = [a]
            expansions = [e+(ch,) for e in expansions for ch in choices]
        for e in expansions:
            key = tuple(sorted(e))
            out[key] = out.get(key, 0)+c
    return {k: v for k, v in out.items() if v != 0}


def main():
    lines = ['# Fitted formulas rewritten with eps^V (Phase 2a, Task B)', '',
             'Source: `phase2a_epsv.py`. Exact rational algebra on the frozen pruned formulas '
             '(`results/formulas.md`): d^A eps^C = d^A eps^V + d^A Delta. A term "E1*E2*B" multiplies the '
             'energy jets E1, E2 and the geometric block(s) B.', '']
    counts = {}
    models = development_models()
    checks = {}
    for target in CONFIG['targets']:
        if not (HERE/'results'/f'selection_freeze_{target}_main.json').exists():
            counts[target] = (0, 0)
            continue
        poly = fitted_polynomial(target)
        new = to_eps_v(poly)
        counts[target] = (len(poly), len(new))
        lines += [f'## {target} ({len(poly)} terms with eps^C, {len(new)} with eps^V)', '', '| Term | Coefficient |', '|---|---|']
        for atoms, c in sorted(new.items(), key=lambda kv: name(kv[0])):
            lines.append(f'| {name(atoms)} | {c} |')
        lines.append('')
        for cid in ('H1', 'PHU_G1'):
            k = grid(16).reshape(-1, 2)
            model = make_model(models[cid])
            jets = model_jets(model, k, {}, multi_indices(2, 5))
            e, u = np.linalg.eigh(jets[()])
            context = intraband_context(e, u, jets)
            a, b = evaluate(poly, context), evaluate(new, context)
            checks[f'{target}|{cid}'] = float(np.linalg.norm(a-b)/np.linalg.norm(a))
    (HERE/'results'/'formulas_epsV.md').write_text('\n'.join(lines)+'\n', encoding='utf-8')
    write(HERE/'results'/'phase2a_epsv.json', dict(term_counts={t: dict(epsC=c[0], epsV=c[1]) for t, c in counts.items()},
                                                    numeric_check_max=max(checks.values()), numeric_checks=checks))
    print('max numeric difference', f'{max(checks.values()):.1e}')
    for n in range(5):
        print(f'q^{n}:', {c: counts[f'n{n}_{c}'] for c in ('xx', 'xy', 'yy', 'xy_im')})


if __name__ == '__main__':
    main()
