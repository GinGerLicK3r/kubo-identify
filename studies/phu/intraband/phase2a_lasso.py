"""Phase 2a, Task D1/D2: limited LASSO retry with relaxed solver settings (development models only).

python phase2a_lasso.py <target> <basis> <path>
    target: n3_xy_im (q^3 coefficient of Im[F_xy]) or n4_xx (q^4 coefficient of Re[F_xx])
    basis:  epsC (frozen Phase 2 library) or epsV (library_frozen_epsV.json)
    path:   p61 (61 points, 10 decades) or t005 (31 points, 5 decades)
Writes results/lasso_retry/<target>_<basis>_<path>.json after every path point.

discover_formula is unchanged; only its exposed solver settings are relaxed (user-approved before any
run): KKT normalized tolerance 1e-7 (was 1e-9) and max_sweeps 1,000,000 (was 200,000). Same split and
grid (N = 64) as fit.py. It stops at the first KKT failure by design; the failing point is recorded.
Per path point: support size, KKT status and the validation error of the LASSO coefficients themselves.
The reference support is the frozen OLS + pruning formula (epsC) or its exact eps^V rewrite (epsV).
PHU_Z1-Z6 are evaluated once only if a selected support differs from the reference.
"""
import sys
import time
from types import SimpleNamespace
import numpy as np
from qgeom.discovery.sparse_baseline import discover_formula, response_error
import qgeom.discovery.sparse_solvers as solvers
from qgeom.geometry.intraband_library import generate_intraband_library
from common import HERE, read, write, sha256, development_models
from fit import CONFIG, library_columns, evaluate_model, target_label
from phase2a_symbolic import fitted_polynomial, atoms_of
from phase2a_epsv import to_eps_v

SETTINGS = dict(kkt_normalized_tolerance=1e-7, max_sweeps=1000000, polish_every=5)
PATHS = dict(p61=dict(lasso_points=61, lasso_decades=10), t005=dict(lasso_points=31, lasso_decades=5))
LIBRARY = dict(n3_xy_im='n3_xy', n4_xx='n4_xx')


def columns_for(target, basis):
    lib = LIBRARY[target]
    if basis == 'epsC':
        return library_columns(lib, 'main')
    frozen = read(HERE/'library_frozen_epsV.json')['libraries'][lib]
    pool = {c.name: c for c in generate_intraband_library(tuple(frozen['target']), band_energy='epsV')}
    return [pool[n] for n in frozen['columns']]


def reference(target, basis, columns):
    poly = fitted_polynomial(target)
    if basis == 'epsV':
        poly = to_eps_v(poly)
    by_atoms = {atoms_of(c): c.name for c in columns}
    names = [by_atoms[a] for a in poly if a in by_atoms]
    missing = [str(a) for a in poly if a not in by_atoms]
    return names, missing


def main():
    target, basis, path = sys.argv[1:4]
    out_path = HERE/'results'/'lasso_retry'/f'{target}_{basis}_{path}.json'
    spec = CONFIG['targets'][target]
    n = spec['n']
    columns = columns_for(target, basis)
    names = [c.name for c in columns]
    ref, missing = reference(target, basis, columns)
    models = development_models()
    split = CONFIG['splits']
    data = {cid: evaluate_model(models[cid], CONFIG['N_fit'][str(n)], n, {'lib': columns}) for cid in split['training']+split['validation']}
    train = {c: dict(X=data[c][1]['lib'], y=target_label(data[c][0], spec)) for c in split['training']}
    valid = {c: dict(X=data[c][1]['lib'], y=target_label(data[c][0], spec)) for c in split['validation']}
    x = np.concatenate([b['X'] for b in train.values()])
    y = np.concatenate([b['y'] for b in train.values()]).real
    scales = np.sqrt(np.mean(x*x, axis=0))
    full = solvers.regress(x/scales, y, list(range(len(names))))
    report = dict(target=target, basis=basis, path=path, settings=SETTINGS, path_options=PATHS[path], columns=len(names),
                  full_ols_condition_number=full['condition_number'], reference_support=ref, reference_size=len(ref),
                  reference_missing_from_library=missing, points=[], status='running',
                  library_sha256=sha256(HERE/('library_frozen.json' if basis == 'epsC' else 'library_frozen_epsV.json')))
    t0 = time.perf_counter()

    def progress(result):
        rec = result['lasso'][-1]
        beta = np.asarray(rec['scaled_coefficients'])/np.asarray(result['scales'])
        val = max(response_error(b['X']@beta, b['y'])['relative_l2'] for b in valid.values())
        report['points'].append(dict(index=rec['path_index'], lambda_over_max=rec['lambda_value']/result['lambda_max'],
                                     size=len(rec['support']), converged=rec['converged'], kkt=rec['kkt_normalized'],
                                     sweeps=rec['sweeps'], validation=val, seconds=time.perf_counter()-t0))
        write(out_path, report)
    options = dict(CONFIG['fit_options'], lasso=SETTINGS, **PATHS[path])
    try:
        result = discover_formula(train, valid, SimpleNamespace(names=names), options, progress=progress)
        chosen = result['selected']
        report['status'] = 'completed'
        if chosen is not None:
            sel = [names[j] for j in chosen['support']]
            report['selected_support'] = sel
            report['selected_size'] = len(sel)
            report['overlap_with_reference'] = len(set(sel) & set(ref))
            report['first_acceptable_path_index'] = chosen.get('first_path_index')
            report['selected_validation'] = max(e['relative_l2'] for e in chosen['validation_errors'].values())
            if set(sel) != set(ref):
                beta = np.asarray(chosen['beta'])
                report['heldout'] = {}
                for p in read(HERE/'heldout.json')['models']:
                    labels, designs, _ = evaluate_model(p, CONFIG['N_heldout'], n, {'lib': columns})
                    report['heldout'][p['case_id']] = response_error(designs['lib']@beta, target_label(labels, spec))['relative_l2']
        else:
            report['selected_support'] = None
    except ArithmeticError as exc:
        report['status'] = f'KKT failure: {exc}'
    report['seconds'] = time.perf_counter()-t0
    write(out_path, report)
    print(target, basis, path, report['status'], 'points', len(report['points']), f"{report['seconds']:.0f}s")


if __name__ == '__main__':
    main()
