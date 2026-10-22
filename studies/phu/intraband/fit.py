"""Phase 2 Task E: identify F^(n)_{ij,x...x} order by order on the frozen libraries, then test once.

python fit.py 0 1 2     (orders to run; from this folder)
python fit.py 3 --ols-only   (skip the LASSO and use the OLS fallback directly; see config amendments)

Per order n: Stage A builds labels (route b of the intraband observable) and frozen-library columns
on the 34 development models (N from config.json), fits Re F^(n)_xx, Re F^(n)_xy, Re F^(n)_yy and
Im F^(n)_xy with the unchanged discover_formula on the main and the Delta^r control library, applies
the pre-declared pruning diagnostic, and writes results/selection_freeze_<target>_<library>.json.
Stage B then reads heldout.json and evaluates every frozen predictor of this order once (N = 256).
Outputs: results/fit_n<n>.json (summary) and results/fits/<target>_<library>.json (full records).
"""
import platform
import subprocess
import sys
import time
from types import SimpleNamespace
import numpy as np
from qgeom.discovery.sparse_baseline import discover_formula, response_error
import qgeom.discovery.sparse_solvers as solvers
from qgeom.geometry.projector_jets import model_jets, multi_indices
from qgeom.geometry.intraband_library import generate_intraband_library, intraband_context, design_matrix
import qgeom.observables.intraband_kernel as ik
from common import HERE, ROOT, grid, read, write, sha256, development_models, make_model
sys.path.insert(0, str(HERE.parent/'q2_hall'))
from data import nearest_fraction  # noqa: E402

CONFIG = read(HERE/'config.json')
FROZEN = read(HERE/CONFIG['library_file'])['libraries']
PRUNE_TOL = 1e-8
T005_PATH = dict(lasso_points=31, lasso_decades=5)


def library_columns(name, kind):
    target = tuple(FROZEN[name]['target'])
    wanted = FROZEN[name]['columns' if kind == 'main' else 'control_columns']
    pool = {c.name: c for c in generate_intraband_library(target, delta_powers=(0,) if kind == 'main' else (-1, 0, 1))}
    return [pool[w] for w in wanted]


def ols_fallback(train, valid, names):
    """Full OLS (sparse_solvers.regress, unchanged) and one pruning pass, in discover_formula's record format."""
    x = np.concatenate([b['X'] for b in train.values()])
    y = np.concatenate([b['y'] for b in train.values()]).real
    scales = np.sqrt(np.mean(x*x, axis=0))
    z = x/scales

    def augment(fit):
        beta = np.asarray(fit['scaled_coefficients'])/scales
        errors = {c: response_error(b['X']@beta, b['y']) for c, b in valid.items()}
        fit.update(beta=beta.tolist(), validation_errors=errors, training_error=response_error(z@np.asarray(fit['scaled_coefficients']), y),
                   validation_aggregate=float(np.sqrt(np.mean([e['relative_l2']**2 for e in errors.values()]))),
                   acceptable=all(e['relative_l2'] < CONFIG['fit_options']['selection']['response_relative_limit'] for e in errors.values()),
                   first_lambda=0.)
        return fit
    full = augment(solvers.regress(z, y, list(range(len(names)))))
    weight = np.abs(np.asarray(full['beta']))*scales
    kept = [int(j) for j in np.flatnonzero(weight >= PRUNE_TOL*weight.max())]
    pruned = augment(solvers.regress(z, y, kept))
    return dict(method='ols_prune', column_names=names, scales=scales.tolist(), full_ols=full, selected=pruned,
                refits=[pruned], lasso=[], lambda_max=1.)


def evaluate_model(p, n_grid, order, libraries):
    model = make_model(p)
    k = grid(n_grid).reshape(-1, 2)
    series = ik.taylor_coefficients(model, k, (1, 0), order=order)
    jets = model_jets(model, k, {}, multi_indices(2, 5))
    e, u = np.linalg.eigh(jets[()])
    context = intraband_context(e, u, jets)
    labels = {key: series[key][order] for key in ('xx', 'xy', 'yx', 'yy')}
    designs = {name: design_matrix(cols, context) for name, cols in libraries.items()}
    return labels, designs, float((e[..., 1]-e[..., 0]).min())


def target_label(labels, spec):
    value = labels[spec['component']]
    return (value.imag if spec['part'] == 'imag' else value.real).astype(complex)


def summarize(result, names, chosen):
    path, seen = [], set()
    for rec in result.get('lasso', []):
        s = tuple(rec['support'])
        if s and s not in seen:
            seen.add(s)
            path.append(dict(index=rec['path_index'], lambda_over_max=rec['lambda_value']/result['lambda_max'], size=len(s)))
    sel = None
    if chosen is not None:
        sel = dict(size=len(chosen['support']), validation=max(e['relative_l2'] for e in chosen['validation_errors'].values()),
                   training=chosen['training_error']['relative_l2'],
                   terms={names[j]: dict(coefficient=repr(chosen['beta'][j]), nearest=nearest_fraction(chosen['beta'][j]))
                          for j in chosen['support']})
    full = result['full_ols']
    return dict(selected=sel, lasso_path=path,
                full_ols=dict(validation=max(e['relative_l2'] for e in full['validation_errors'].values()),
                              condition_number=full['condition_number'], rank=full['rank']))


def run_order(n):
    t0 = time.perf_counter()
    targets = {t: s for t, s in CONFIG['targets'].items() if s['n'] == n}
    libs = sorted({s['library'] for s in targets.values()})
    libraries = {f'{lib}|{kind}': library_columns(lib, kind) for lib in libs for kind in ('main', 'control')}
    models = development_models()
    splits = CONFIG['splits']
    data = {}
    for cid in splits['training']+splits['validation']:
        data[cid] = evaluate_model(models[cid], CONFIG['N_fit'][str(n)], n, libraries)
    report = dict(order=n, git_commit=subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True).stdout.strip(),
                  config_sha256=sha256(HERE/'config.json'), library_sha256=sha256(HERE/CONFIG['library_file']),
                  versions=dict(python=platform.python_version(), numpy=np.__version__),
                  label_imag_over_real={}, fits={}, heldout={})
    predictors = {}
    for tname, spec in targets.items():
        sizes = [np.max(np.abs(target_label(data[c][0], spec))) for c in data]
        reference = max(np.max(np.abs(data[c][0][spec['component']])) for c in data)
        if max(sizes) <= 1e-12*reference:
            report['fits'][tname] = dict(identically_zero=True, max_abs_over_component=float(max(sizes)/reference))
            print(f"n{n} {tname:9s} label identically zero: max|label|/max|F| = {max(sizes)/reference:.1e}", flush=True)
            continue
        for kind in ('main', 'control'):
            key = f"{spec['library']}|{kind}"
            names = [c.name for c in libraries[key]]
            train = {c: dict(X=data[c][1][key], y=target_label(data[c][0], spec)) for c in splits['training']}
            valid = {c: dict(X=data[c][1][key], y=target_label(data[c][0], spec)) for c in splits['validation']}
            failure, options, result = None, CONFIG['fit_options'], None
            if '--ols-only' in sys.argv:
                failure = 'LASSO skipped (--ols-only): discover_formula failed on the smallest library of this order (n3_xx, n4_xx main)'
            try:
                if '--ols-only' in sys.argv:
                    raise ArithmeticError('skipped')
                result = discover_formula(train, valid, SimpleNamespace(names=names), options)
            except ArithmeticError as exc:
                if '--ols-only' not in sys.argv:
                    failure, options = str(exc), dict(CONFIG['fit_options'], **T005_PATH)
                    try:
                        result = discover_formula(train, valid, SimpleNamespace(names=names), options)
                    except ArithmeticError as exc2:
                        failure += ' | T005 path: '+str(exc2)
            method = 'discover_formula'
            if result is None or result['selected'] is None:
                if result is not None:
                    failure = (failure or '')+' | no acceptable support on the path'
                result, method = ols_fallback(train, valid, names), 'ols_prune'
            write(HERE/'results'/'fits'/f'{tname}_{kind}.json', result)
            chosen = result['selected']
            entry = summarize(result, names, chosen)
            entry.update(solver_failure=failure, columns=len(names), method=method)
            one_pct = solvers.select([dict(r, acceptable=all(e['relative_l2'] < 0.01 for e in r['validation_errors'].values()))
                                      for r in result['refits']], 1e-12)
            entry['one_percent_rule_size'] = len(one_pct['support']) if one_pct else None
            beta = np.asarray(chosen['beta']) if chosen else None
            freeze = dict(target=tname, library=kind, names=names, beta=chosen['beta'] if chosen else None,
                          support=chosen['support'] if chosen else None, heldout_file_read=False)
            if kind == 'main' and chosen is not None:
                # Pruning diagnostic: drop scaled weight < PRUNE_TOL x max, plain OLS refit (sparse_solvers.regress).
                x = np.concatenate([b['X'] for b in train.values()])
                y = np.concatenate([b['y'] for b in train.values()]).real
                scales = np.sqrt(np.mean(x*x, axis=0))
                weight = {j: abs(beta[j])*scales[j] for j in chosen['support']}
                kept = [j for j in chosen['support'] if weight[j] >= PRUNE_TOL*max(weight.values())]
                fit = solvers.regress(x/scales, y, kept)
                pbeta = np.asarray(fit['scaled_coefficients'])/scales
                pick = dict(support=kept, beta=pbeta.tolist(),
                            validation_errors={c: response_error(b['X']@pbeta, b['y']) for c, b in valid.items()},
                            training_error=response_error(x@pbeta, y))
                entry['pruned'] = summarize(dict(full_ols=dict(pick, condition_number=fit['condition_number'], rank=fit['rank'])), names, pick)
                freeze['pruned_beta'] = pbeta.tolist()
                predictors[(tname, 'pruned')] = (key, pbeta)
            if kind == 'control':
                full = np.asarray(result['full_ols']['beta'])
                scales = np.sqrt(np.mean(np.concatenate([train[c]['X'] for c in train])**2, axis=0))
                w = np.abs(full)*scales
                powers = np.array([c.delta_power for c in libraries[key]])
                entry['full_ols_weight_by_power'] = {str(r): float(w[powers == r].max()/w.max()) for r in (-1, 0, 1)}
            write(HERE/'results'/f'selection_freeze_{tname}_{kind}.json', freeze)
            entry['freeze_sha256'] = sha256(HERE/'results'/f'selection_freeze_{tname}_{kind}.json')
            if beta is not None:
                predictors[(tname, kind)] = (key, beta)
            report['fits'][f'{tname}|{kind}'] = entry
            sel = entry['selected']
            print(f"n{n} {tname:9s} {kind:7s} cols {len(names):4d} selected {sel['size'] if sel else None}"
                  f" val {sel['validation'] if sel else float('nan'):.1e} pruned {entry.get('pruned', {}).get('selected', {}) and entry['pruned']['selected']['size']}"
                  f" fail {bool(failure)} t {time.perf_counter()-t0:.0f}s", flush=True)
    for cid in splits['training']+splits['validation']:
        report['label_imag_over_real'][cid] = {key: float(np.max(np.abs(v.imag))/max(np.max(np.abs(v.real)), 1e-300)) for key, v in data[cid][0].items()}
    del data
    held = read(HERE/'heldout.json')
    report['heldout_sha256'] = sha256(HERE/'heldout.json')
    needed = {key for key, _ in predictors.values()}
    for p in held['models']:
        labels, designs, gap = evaluate_model(p, CONFIG['N_heldout'], n, {k: libraries[k] for k in needed})
        row = dict(category=p['category'], min_gap=gap)
        for (tname, kind), (key, beta) in predictors.items():
            y = target_label(labels, targets[tname])
            row[f'{tname}|{kind}'] = response_error(designs[key]@beta, y)['relative_l2']
        report['heldout'][p['case_id']] = row
        print(p['case_id'], p['category'], {k: f'{v:.1e}' for k, v in row.items() if '|' in k}, flush=True)
    report['seconds'] = time.perf_counter()-t0
    write(HERE/'results'/f'fit_n{n}.json', report)


if __name__ == '__main__':
    for order in (int(a) for a in sys.argv[1:] if not a.startswith('--')):
        run_order(order)
