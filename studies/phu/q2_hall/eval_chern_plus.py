"""Task D1 (Phase 1b): evaluate the frozen Phase 1 Hall q_x^2 formula once on fresh C = +1 models.

python eval_chern_plus.py   (from this folder; writes results/chern_plus_eval.json; no refit)

Uses results/selection_freeze_main.json (20-term primary) and
results/selection_freeze_main_pruned.json (11-term diagnostic) exactly as frozen in
Phase 1, the frozen library, and labels from the q_kernel observable, at N = 256.
"""
import numpy as np
from qgeom.discovery.sparse_baseline import response_error
from data import HERE, read, write, sha256, columns_for, label_for
from fit import libraries

N = 256


def main():
    out = dict(models_sha256=sha256(HERE/'chern_plus.json'), freezes={}, cases={})
    columns = libraries()['main']
    freezes = {}
    for name in ('main', 'main_pruned'):
        path = HERE/'results'/f'selection_freeze_{name}.json'
        freezes[name] = np.asarray(read(path)['beta'])
        out['freezes'][name] = sha256(path)
    for p in read(HERE/'chern_plus.json')['models']:
        y, imag = label_for(p, N)
        x, gap = columns_for(p, columns, N)
        row = dict(category=p['category'], chern=p['characterization']['chern'], min_gap=gap, label_imag_over_real=imag)
        for name, beta in freezes.items():
            row[name] = response_error(x@beta, y)
        out['cases'][p['case_id']] = row
        print(p['case_id'], p['category'], f'gap {gap:.3f}', {k: f"{row[k]['relative_l2']:.2e}" for k in freezes})
    write(HERE/'results'/'chern_plus_eval.json', out)


if __name__ == '__main__':
    main()
