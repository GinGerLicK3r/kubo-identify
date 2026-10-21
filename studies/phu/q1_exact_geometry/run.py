"""Run the Q1 exact-geometry study: development fit -> freeze -> one held-out evaluation.

python run.py    (from this folder, project environment active; about one minute)

Stage A uses only H1-H6 (previously exposed development data). Each geometry
method's selection is written to results/selection_freeze_<method>.json before
Stage B reads heldout.json. Every reported number is saved in results/.
"""
import json
import platform
import subprocess
import time
from types import SimpleNamespace
import numpy as np
from qgeom.discovery.sparse_baseline import discover_formula, response_error
from qgeom.benchmarks.q1_two_band.q1_discovery_model import matrices as collaborator_matrices
from qgeom.benchmarks.q1_two_band.q1_discovery_geometry import analytic, features as collaborator_features
from qgeom.geometry.periodic_fft import periodic_derivative
from study import (HERE, ROOT, read, write, sha256, jets, solve, geometry, features, spectrum_summary,
                   relative_l2)

CONFIG = read(HERE/'config.json')
OUT = HERE/'results'
METHODS = ('exact', 'fft', 'fd')
SOURCE = np.zeros(12)
SOURCE[[0, 3, 7]] = (1., -1., -1.)   # [M] Eq. (14); used only after every selection is frozen


def git_commit():
    return subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def model_checks(n):
    """Study copy of the Hamiltonian jets versus the collaborator's matrices (H1-H6 only)."""
    out = {}
    for p in CONFIG['development_models']:
        from qgeom.core.domain import periodic_grid
        x, y = periodic_grid(n)
        mine, theirs = jets(x, y, p), collaborator_matrices(x, y, p)
        rows = {k: float(np.max(np.abs(mine[a]-theirs[k]))) for k, a in
                (('H', ()), ('Jx', (0,)), ('Jy', (1,)), ('Hxx', (0, 0)), ('Hxy', (0, 1)))}
        # Hyy is not in the collaborator's model: check it spectrally against d_y Jy.
        rows['Hyy_vs_fft_dyJy'] = float(np.max(np.abs(mine[(1, 1)]-periodic_derivative(mine[(1,)], (0, 1)))))
        out[p['case_id']] = rows
    return out


def development(n):
    data, records = {m: {} for m in METHODS}, {}
    for p in CONFIG['development_models']:
        cid = p['case_id']
        t = time.perf_counter()
        solved = solve(p, n)
        ref = analytic(solved['x'], solved['y'], p)   # collaborator's n-vector diagnostic, H1-H6 only
        rec = dict(label_imag_over_real=float(np.max(np.abs(solved['label'].imag))/np.max(np.abs(solved['label'].real))),
                   Sx_imag=solved['Sx_imag'], Sy_imag=solved['Sy_imag'], geometry_error={}, feature_check={})
        for method in METHODS:
            g = geometry(solved, method, n)
            x = features(g, solved['gap'], solved['Sx'], solved['Sy'])
            theirs = collaborator_features(g, solved['gap'], solved['Sx'], solved['Sy'], cid)
            rec['feature_check'][method] = float(np.max(np.abs(x-theirs)))
            rec['geometry_error'][method] = {k: relative_l2(g[k], ref[k]) for k in ('gxx', 'gxy', 'dgxy', 'dygxx')}
            data[method][cid] = dict(X=x.reshape(-1, 12), y=solved['label'].ravel())
            if method == 'exact':
                rec['spectrum'] = spectrum_summary(solved, g['Omega'], n)
        rec['seconds'] = time.perf_counter()-t
        records[cid] = rec
        print(cid, 'geometry rel. error (dgxy):', {m: f"{rec['geometry_error'][m]['dgxy']:.2e}" for m in METHODS})
    return data, records


def fit(data, method):
    split = CONFIG['splits']
    library = SimpleNamespace(names=CONFIG['library']['names'])
    result = discover_formula({c: data[c] for c in split['training']}, {c: data[c] for c in split['validation']},
                              library, CONFIG['fit_options'])
    chosen = result['selected']
    supports = sorted({tuple(r['support']) for r in result['lasso'] if r['support']}, key=len)
    summary = dict(method=method, selected_support=chosen['support'] if chosen else None,
                   selected_beta=chosen['beta'] if chosen else None,
                   validation_errors={k: v['relative_l2'] for k, v in chosen['validation_errors'].items()} if chosen else None,
                   training_relative_l2=chosen['training_error']['relative_l2'] if chosen else None,
                   supports_reached=[list(s) for s in supports], full_ols_beta=result['full_ols']['beta'],
                   lambda_max=result['lambda_max'], formula=result.get('formula'))
    write(OUT/f'fit_{method}.json', result)
    freeze = OUT/f'selection_freeze_{method}.json'
    write(freeze, dict(method=method, support=summary['selected_support'], beta=summary['selected_beta'],
                       heldout_file_read=False, config_sha256=sha256(HERE/'config.json')))
    summary['freeze_sha256'] = sha256(freeze)
    return summary


def heldout(frozen, n, t005_beta):
    spec = read(HERE/CONFIG['heldout']['file'])
    rows = {}
    for p in spec['models']:
        cid = p['case_id']
        solved = solve(p, n)
        geo = {m: geometry(solved, m, n) for m in METHODS}
        x = {m: features(geo[m], solved['gap'], solved['Sx'], solved['Sy']).reshape(-1, 12) for m in METHODS}
        y = solved['label'].ravel()
        rows[cid] = dict(category=p['category'], spectrum=spectrum_summary(solved, geo['exact']['Omega'], n),
                         label_imag_over_real=float(np.max(np.abs(y.imag))/np.max(np.abs(y.real))),
                         frozen_prediction={m: response_error(x[m]@np.asarray(frozen[m]['selected_beta']), y) for m in METHODS},
                         t005_frozen_fd_predictor=response_error(x['fd']@t005_beta, y),
                         source_formula_after_freeze={m: response_error(x[m]@SOURCE, y) for m in METHODS},
                         fft_vs_exact_features=float(np.linalg.norm(x['fft']-x['exact'])/np.linalg.norm(x['exact'])))
        print(cid, p['category'], {m: f"{rows[cid]['frozen_prediction'][m]['relative_l2']:.2e}" for m in METHODS})
    return rows, sha256(HERE/CONFIG['heldout']['file'])


def main():
    n = CONFIG['N']
    t0 = time.perf_counter()
    report = dict(config_sha256=sha256(HERE/'config.json'), git_commit=git_commit(),
                  versions=dict(python=platform.python_version(), numpy=np.__version__, platform=platform.platform()))
    report['model_checks'] = model_checks(n)
    data, report['development'] = development(n)
    report['fits'] = {m: fit(data[m], m) for m in METHODS}
    for m in METHODS:
        f = report['fits'][m]
        print(m, 'support', f['selected_support'], 'beta', [f['selected_beta'][i] for i in f['selected_support']])
    # Stage B: only now is the held-out file read.
    t006 = read(ROOT/'configs/Q1_2B_T006.json')
    t005_beta = np.asarray(t006['predictors']['primary'])
    report['t005_reproduction'] = dict(t005_frozen_beta=t005_beta.tolist(),
                                       max_abs_difference=float(np.max(np.abs(np.asarray(report['fits']['fd']['selected_beta'])-t005_beta))))
    report['heldout'], report['heldout_sha256'] = heldout(report['fits'], n, t005_beta)
    report['coefficient_deviation_from_source'] = {m: float(np.max(np.abs(np.asarray(report['fits'][m]['selected_beta'])-SOURCE)))
                                                    for m in METHODS}
    report['heldout_aggregate'] = {m: float(np.sqrt(np.mean([r['frozen_prediction'][m]['relative_l2']**2 for r in report['heldout'].values()])))
                                   for m in METHODS}
    report['heldout_worst'] = {m: max(r['frozen_prediction'][m]['relative_l2'] for r in report['heldout'].values()) for m in METHODS}
    report['seconds'] = time.perf_counter()-t0
    write(OUT/'results.json', report)
    print(json.dumps(dict(coefficient_deviation=report['coefficient_deviation_from_source'],
                          heldout_aggregate=report['heldout_aggregate'], heldout_worst=report['heldout_worst'],
                          t005_reproduction=report['t005_reproduction']['max_abs_difference']), indent=1))


if __name__ == '__main__':
    main()
