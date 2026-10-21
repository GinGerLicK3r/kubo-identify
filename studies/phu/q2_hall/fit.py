"""Task D: identify Re K_A^(2) (Hall channel, q || x) on the frozen library, then test once.

python fit.py   (from this folder; about two minutes)

Stage A: development models only (train/validation split from config.json).
  Labels from the q_kernel observable; columns from the frozen library.
  discover_formula (unchanged) on the main library and on the Delta^r control
  library; selections are written to results/selection_freeze_<library>.json.
Stage B: only then is heldout.json read; frozen predictors are evaluated once at N=256.

Amendments fixed after the first development run (2026-10-21) and before any
held-out evaluation (that run stopped before Stage B):
  * control library: the 61-point path fails the solver's KKT check at point 31
    (lambda/lambda_max ~ 10^-5.2); the failure is recorded and the control fit is
    rerun with T005's original 31-point, 5-decade path;
  * main library, diagnostic only: terms of the selected support whose scaled
    coefficient |beta_j| s_j is below PRUNE_TOL x the largest are dropped and the
    rest refitted (full OLS of discover_formula on that subset). The unpruned
    selection remains the primary result.
"""
import platform
import subprocess
import time
from types import SimpleNamespace
import numpy as np
from qgeom.discovery.sparse_baseline import discover_formula, response_error
import qgeom.discovery.sparse_solvers as solvers
from qgeom.geometry.library_generator import generate_library
from data import (HERE, ROOT, CONFIG, read, write, sha256, development_models, columns_for, label_for,
                  nearest_fraction)

TARGET = (0, 0, 0, 1)
FROZEN_SHA = '5c35202116d5ec4db1e2a99f90aea0b3ea4409f0bbdf4f2f841d51b3756f1a49'
PRUNE_TOL = 1e-8
T005_PATH = dict(lasso_points=31, lasso_decades=5)


def libraries():
    if sha256(HERE/'library_frozen.json') != FROZEN_SHA:
        raise SystemExit('library_frozen.json differs from the committed freeze')
    frozen = read(HERE/'library_frozen.json')
    main = {c.name: c for c in generate_library(TARGET)}
    control = {c.name: c for c in generate_library(TARGET, delta_powers=(-1, 0, 1))}
    return dict(main=[main[n] for n in frozen['columns']], control=[control[n] for n in frozen['control_columns']])


def path_summary(result, names):
    seen, out = set(), []
    for rec in result['lasso']:
        support = tuple(rec['support'])
        if support and support not in seen:
            seen.add(support)
            out.append(dict(path_index=rec['path_index'], lambda_over_max=rec['lambda_value']/result['lambda_max'],
                            size=len(support), terms=[names[j] for j in support]))
    return out


def report_selection(chosen, names):
    if chosen is None:
        return None
    return dict(support=chosen['support'], size=len(chosen['support']),
                terms={names[j]: dict(coefficient=repr(chosen['beta'][j]), nearest=nearest_fraction(chosen['beta'][j]))
                       for j in chosen['support']},
                validation_errors={k: v['relative_l2'] for k, v in chosen['validation_errors'].items()},
                training_relative_l2=chosen['training_error']['relative_l2'])


def one_percent_rule(result):
    """Diagnostic: what T005's 1% acceptance would have selected from the same refits."""
    refits = [dict(r, acceptable=all(e['relative_l2'] < CONFIG['diagnostic_selection_limit'] for e in r['validation_errors'].values()))
              for r in result['refits']]
    return solvers.select(refits, CONFIG['fit_options']['selection']['tie_tolerance'])


def main():
    t0 = time.perf_counter()
    libs = libraries()
    models = development_models()
    splits = CONFIG['splits']
    n = CONFIG['N_fit']
    report = dict(config_sha256=sha256(HERE/'config.json'), library_sha256=FROZEN_SHA,
                  git_commit=subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True).stdout.strip(),
                  versions=dict(python=platform.python_version(), numpy=np.__version__, platform=platform.platform()),
                  development={}, fits={})
    blocks = {name: {} for name in libs}
    for cid in splits['training']+splits['validation']:
        y, imag = label_for(models[cid], n)
        for name, cols in libs.items():
            x, gap = columns_for(models[cid], cols, n)
            blocks[name][cid] = dict(X=x, y=y)
        report['development'][cid] = dict(min_gap=gap, label_imag_over_real=imag, label_rms=float(np.sqrt(np.mean(np.abs(y)**2))))
        print('dev', cid, f'gap {gap:.3f}', f'imag/real {imag:.1e}')
    fits = {}
    for name, cols in libs.items():
        names = [c.name for c in cols]
        train = {c: blocks[name][c] for c in splits['training']}
        valid = {c: blocks[name][c] for c in splits['validation']}
        options = CONFIG['fit_options']
        try:
            result = discover_formula(train, valid, SimpleNamespace(names=names), options)
            failure = None
        except ArithmeticError as exc:
            failure = str(exc)
            options = dict(options, **T005_PATH)
            result = discover_formula(train, valid, SimpleNamespace(names=names), options)
        fits[name] = (names, result, failure, options)
    names, result, _, _ = fits['main']
    chosen = result['selected']
    scales = np.sqrt(np.mean(np.concatenate([blocks['main'][c]['X'] for c in splits['training']])**2, axis=0))
    weight = {j: abs(chosen['beta'][j])*scales[j] for j in chosen['support']}
    kept = [j for j in chosen['support'] if weight[j] >= PRUNE_TOL*max(weight.values())]
    pruned = discover_formula({c: dict(X=blocks['main'][c]['X'][:, kept], y=blocks['main'][c]['y']) for c in splits['training']},
                              {c: dict(X=blocks['main'][c]['X'][:, kept], y=blocks['main'][c]['y']) for c in splits['validation']},
                              SimpleNamespace(names=[names[j] for j in kept]), CONFIG['fit_options'])
    beta = np.zeros(len(names))
    beta[kept] = pruned['full_ols']['beta']
    pruned_pick = dict(support=kept, beta=beta.tolist(), validation_errors=pruned['full_ols']['validation_errors'],
                       training_error=pruned['full_ols']['training_error'])
    write(HERE/'results'/'fit_main_pruned.json', pruned)
    fits['main_pruned'] = (names, dict(selected=pruned_pick, lasso=[], refits=[], lambda_max=1., full_ols=pruned['full_ols']), None,
                           dict(rule=f'drop |beta_j| s_j < {PRUNE_TOL} x max; full OLS of discover_formula on the rest'))
    libs = dict(libs, main_pruned=libs['main'])
    for name, (names, result, failure, options) in fits.items():
        if name != 'main_pruned':          # the pruned refit's full record was written above
            write(HERE/'results'/f'fit_{name}.json', result)
        chosen = result['selected']
        freeze = HERE/'results'/f'selection_freeze_{name}.json'
        write(freeze, dict(library=name, support=chosen['support'] if chosen else None,
                           beta=chosen['beta'] if chosen else None, names=names, heldout_file_read=False,
                           library_sha256=FROZEN_SHA, config_sha256=report['config_sha256']))
        full = result['full_ols']
        if name == 'main_pruned':
            full = dict(full, beta=list(beta))
        report['fits'][name] = dict(
            columns=len(names), selected=report_selection(chosen, names), freeze_sha256=sha256(freeze),
            solver_failure=failure, path_options={k: options.get(k) for k in ('lasso_points', 'lasso_decades', 'rule')},
            lasso_path=path_summary(result, names), lambda_max=result['lambda_max'],
            one_percent_rule=report_selection(one_percent_rule(result), names) if result['refits'] else None,
            full_ols=dict(validation_errors={k: v['relative_l2'] for k, v in full['validation_errors'].items()},
                          training_relative_l2=full['training_error']['relative_l2'], condition_number=full['condition_number'],
                          rank=full['rank'], beta={names[j]: repr(b) for j, b in enumerate(full['beta'])}),
            refits=[dict(size=len(r['support']), terms=[names[j] for j in r['support']],
                         validation_aggregate=r['validation_aggregate']) for r in result['refits']])
        sel = report['fits'][name]['selected']
        print(name, 'selected', None if sel is None else {k: v['coefficient'] for k, v in sel['terms'].items()})
    # Stage B: held-out, read only now.
    held = read(HERE/CONFIG['models']['heldout']['file'])
    report['heldout_sha256'] = sha256(HERE/CONFIG['models']['heldout']['file'])
    report['heldout'] = {}
    for p in held['models']:
        y, imag = label_for(p, CONFIG['N_heldout'])
        row = dict(category=p['category'], characterization=p['characterization'], label_imag_over_real=imag)
        for name, cols in libs.items():
            freeze = read(HERE/'results'/f'selection_freeze_{name}.json')
            if freeze['beta'] is None:
                continue
            x, gap = columns_for(p, cols, CONFIG['N_heldout'])
            row[name] = response_error(x@np.asarray(freeze['beta']), y)
            row['min_gap'] = gap
        report['heldout'][p['case_id']] = row
        print('heldout', p['case_id'], p['category'], {k: f"{row[k]['relative_l2']:.2e}" for k in libs if k in row})
    report['heldout_aggregate'] = {name: float(np.sqrt(np.mean([r[name]['relative_l2']**2 for r in report['heldout'].values()])))
                                   for name in libs if all(name in r for r in report['heldout'].values())}
    report['seconds'] = time.perf_counter()-t0
    write(HERE/'results'/'results.json', report)


if __name__ == '__main__':
    main()
