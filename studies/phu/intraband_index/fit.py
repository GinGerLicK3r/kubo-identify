"""Phase 2b Task C: identify C1-C4 in index form on the frozen libraries (development data only).

python fit.py 1 2 3     (orders; from this folder)

Per order n: labels (labels.py, centred, exact) and frozen columns on the 18 development models
(config.json: 2D N = 32, 3D N = 10; training and validation split by model). Target: Im[C_n] (n odd)
or Re[C_n] (n even) at every component (i, j, alpha) of components(d, n, parity). One coefficient per
column for all components and models. Method (config.json): full least squares with the unchanged
sparse_solvers.regress on RMS-scaled columns, one pruning pass (scaled weight < 1e-8 x max), refit.
For C2 the unchanged discover_formula (LASSO path + OLS refits) also runs once, for comparison.
Outputs: results/fit_C<n>.json (summary), results/selection_freeze_C<n>.json (frozen predictor),
results/fits/C<n>_lasso.json (C2 only). The held-out models are not read here.
"""
from fractions import Fraction
import platform
import subprocess
import sys
import time
from types import SimpleNamespace
import numpy as np
from qgeom.discovery.sparse_baseline import discover_formula, response_error
import qgeom.discovery.sparse_solvers as solvers
from qgeom.geometry.index_library import generate_index_library, index_context, components, design_matrix
from common import HERE, ROOT, models, TwoEnergyModel, grid, read, write, sha256
from labels import jet_context, correlator_coefficients, multisets

CONFIG = read(HERE/'config.json')
FROZEN = read(HERE/CONFIG['library_file'])['libraries']
MAX_DENOMINATOR = 4000


def frozen_columns(n):
    pool = {c.code: c for c in generate_index_library(n)}
    return [pool[code] for code in FROZEN[f'C{n}']['columns']]


def all_models():
    out = {}
    for which in ('development_2d', 'development_3d'):
        out.update(models(which))
    return out


def model_block(p, n, columns, grid_n=None):
    """Design matrix and target for one model: rows = components x points."""
    d = p['dimension']
    model = TwoEnergyModel(p)
    k = grid(grid_n or CONFIG['grids'][str(d)], d).reshape(-1, d)
    parity = columns[0].parity
    rows = components(d, n, parity)
    c = correlator_coefficients(jet_context(model, k, order=n), order=n, centred=True)[n]
    alphas = multisets(d, n)
    part = (lambda z: z.imag) if CONFIG['targets'][f'C{n}']['part'] == 'imag' else (lambda z: z.real)
    y = np.concatenate([part(c[..., i, j, alphas.index(a)]) for i, j, a in rows])
    other = np.concatenate([(c.real if part(1j) == 1 else c.imag)[..., i, j, alphas.index(a)] for i, j, a in rows])
    x = design_matrix(columns, index_context(model, k), rows)
    return dict(X=x, y=y.astype(complex), other_part=float(np.linalg.norm(other)/np.linalg.norm(y)))


def fraction(x):
    f = Fraction(x).limit_denominator(MAX_DENOMINATOR)
    return dict(fraction=str(f), deviation=float(x-float(f)))


def errors(beta, blocks):
    return {c: response_error(b['X']@beta, b['y'])['relative_l2'] for c, b in blocks.items()}


def energy_order(column):
    return max(len(gs[0]) for _, gs in column.pattern[0])


def run(n):
    t0 = time.perf_counter()
    columns = frozen_columns(n)
    names = [c.name for c in columns]
    every = all_models()
    train = {c: model_block(every[c], n, columns) for c in CONFIG['splits']['training']}
    valid = {c: model_block(every[c], n, columns) for c in CONFIG['splits']['validation']}
    t_data = time.perf_counter()-t0
    x = np.concatenate([b['X'] for b in train.values()])
    y = np.concatenate([b['y'] for b in train.values()]).real
    scales = np.sqrt(np.mean(x*x, axis=0))
    z = x/scales
    full = solvers.regress(z, y, list(range(len(columns))))
    beta_full = np.asarray(full['scaled_coefficients'])/scales
    weight = np.abs(beta_full)*scales
    kept = [int(j) for j in np.flatnonzero(weight >= CONFIG['pruning_tolerance']*weight.max())]
    pruned = solvers.regress(z, y, kept)
    beta = np.asarray(pruned['scaled_coefficients'])/scales
    val_full, val = errors(beta_full, valid), errors(beta, valid)
    high = [j for j, c in enumerate(columns) if energy_order(c) >= 2]
    report = dict(order=n, git_commit=subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True).stdout.strip(),
                  config_sha256=sha256(HERE/'config.json'), library_sha256=sha256(HERE/CONFIG['library_file']),
                  versions=dict(python=platform.python_version(), numpy=np.__version__),
                  columns=len(columns), training_rows=int(len(y)),
                  label_other_part={c: b['other_part'] for c, b in {**train, **valid}.items()},
                  full_ols=dict(condition_number=full['condition_number'], rank=full['rank'], validation=val_full,
                                training=response_error(x@beta_full, y)['relative_l2'],
                                max_scaled_weight_energy_order_ge_2=float(weight[high].max()/weight.max()) if high else None),
                  pruned=dict(size=len(kept), condition_number=pruned['condition_number'], rank=pruned['rank'], validation=val,
                              training=response_error(x@beta, y)['relative_l2'],
                              acceptable=all(v < 1e-8 for v in val.values()),
                              terms=[dict(name=names[j], code=columns[j].code, coefficient=repr(float(beta[j])), **fraction(beta[j]))
                                     for j in kept]))
    if n == 2:
        opts = CONFIG['lasso_comparison']['fit_options']
        try:
            result = discover_formula(train, valid, SimpleNamespace(names=names), opts)
            write(HERE/'results'/'fits'/f'C{n}_lasso.json', result)
            sel = result['selected']
            path, seen = [], set()
            for rec in result['lasso']:
                s = tuple(rec['support'])
                if s and s not in seen:
                    seen.add(s)
                    path.append(dict(index=rec['path_index'], lambda_over_max=rec['lambda_value']/result['lambda_max'], size=len(s)))
            report['lasso'] = dict(selected_size=len(sel['support']) if sel else None,
                                   selected_validation=max(sel['validation_errors'][c]['relative_l2'] for c in valid) if sel else None,
                                   contains_pruned_support=set(kept) <= set(sel['support']) if sel else None,
                                   selected_minus_pruned=[names[j] for j in sel['support'] if j not in kept] if sel else None,
                                   path=path, failure=None)
        except ArithmeticError as exc:
            report['lasso'] = dict(failure=str(exc))
    write(HERE/'results'/f'selection_freeze_C{n}.json',
          dict(order=n, codes=[c.code for c in columns], names=names, support=kept, beta=beta.tolist(), beta_full=beta_full.tolist(),
               heldout_file_read=False))
    report['freeze_sha256'] = sha256(HERE/'results'/f'selection_freeze_C{n}.json')
    report['seconds'] = dict(data=t_data, total=time.perf_counter()-t0)
    write(HERE/'results'/f'fit_C{n}.json', report)
    print(f"C{n}: {len(columns)} cols, rows {len(y)}, full cond {full['condition_number']:.1e} val {max(val_full.values()):.1e}; "
          f"pruned {len(kept)} terms, cond {pruned['condition_number']:.1e}, val {max(val.values()):.1e}, "
          f"train {report['pruned']['training']:.1e}; max fraction dev {max(abs(t['deviation']) for t in report['pruned']['terms']):.1e}; "
          f"{time.perf_counter()-t0:.0f}s", flush=True)
    if 'lasso' in report:
        print('  LASSO:', {k: v for k, v in report['lasso'].items() if k != 'path'}, flush=True)


if __name__ == '__main__':
    for order in (int(a) for a in sys.argv[1:]):
        run(order)
