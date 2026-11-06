"""v14 migration, Task M5: re-evaluate the frozen fitted formulas on development data. No fit, no library, no census.

python m5_formulas.py <phase> <tag>     phase: p1 p2 p2b p3b p4a p4b labels     tag: before | after
Run with PYTHONPATH on the source tree to test (tag before: the source of commit 828c29a; tag after: the working tree).
Writes results/m5_<phase>_<tag>.json. The same seeds and points in both runs, so the two files must agree exactly. Hard stop
after 280 s per phase (Phase 2b: 540 s, its 3D model is slow). Development models only; a model list that also holds held-out models is cut to its development part.
"""
import hashlib
import json
import signal
import sys
import time
from pathlib import Path
import numpy as np

phase, tag = sys.argv[1:3]
HERE = Path(__file__).resolve().parent
PHU = HERE.parent
start = time.time()
signal.signal(signal.SIGALRM, lambda *_: sys.exit(f'STOPPED at the limit: {phase} {tag}'))
signal.alarm(540 if phase == 'p2b' else 280)


def enter(study):
    sys.path.insert(0, str(PHU/study))


def say(*a):
    print(f'[{time.time()-start:.0f} s]', *a, flush=True)


def p1():
    enter('q2_hall')
    import data
    from fit import libraries
    from qgeom.discovery.sparse_baseline import response_error
    columns = libraries()['main']
    dev = data.development_models()
    out = {}
    for case in ('H1', 'PHU_R1'):
        y, imag = data.label_for(dev[case], 128)
        x, gap = data.columns_for(dev[case], columns, 128)
        out[case] = {name: response_error(x@np.asarray(data.read(data.HERE/'results'/f'selection_freeze_{name}.json')['beta']), y)
                     for name in ('main', 'main_pruned')}
        say(case, out[case])
    return out


def p2():
    enter('intraband')
    import assemble
    real = assemble.read

    def read(path):
        if 'heldout' in str(path):
            return dict(models=[])
        if 'Q1_2B_T005' in str(path):
            return dict(models=real(path)['models'][:2])
        return real(path)
    assemble.read = read
    got = assemble.check(assemble.laurent())
    stored = real(assemble.HERE/'results'/'assembly_check.json')
    worst = max(abs(got[v][c]['relative_error'][k]-stored[v][c]['relative_error'][k]) for v in got for c in got[v]
                for k in got[v][c]['relative_error'])
    say('largest difference from the stored assembly_check.json', worst)
    return dict(result=got, difference_from_stored=worst)


def p2b():
    enter('intraband_index')
    import assemble
    from common import models, read
    stored = read(assemble.HERE/'results'/'assembly_check.json')['models']
    out = {}
    for which in ('development_2d', 'development_3d'):
        cid, p = next(iter(models(which).items()))
        out[cid] = assemble.check_model(p)
        say(cid, 'identical to the stored record:', json.dumps(out[cid], sort_keys=True) == json.dumps(stored[cid], sort_keys=True))
    return dict(result=out, identical_to_stored={c: json.dumps(out[c], sort_keys=True) == json.dumps(stored[c], sort_keys=True) for c in out})


def p3b():
    enter('interband')
    import itertools
    from common import models
    from formula_eval import predict_pair, predict_summed
    from fit_tools import model_ctx
    from library_eval import axes_list, target, occupations, M5_SIZES
    from labels import pair_coefficients
    grid = {2: 8, 3: 4}
    keys = (('order q^0 pair inv', 'pair'), ('order q^0 summed oriented inv', 'summed'), ('order q^1 pair inv_w2', 'pair'),
            ('order q^1 pair inv_H', 'pair'), ('order q^1 summed oriented inv', 'summed'))
    sets = models(('development', 'development_n5', 'development_3b'))
    out = {}
    for case in ('PHU_M5', 'PHU_M12'):
        p = sets[case]
        ctx = model_ctx(p, grid)
        n, d = p['bands'], p['dimension']
        prs = list(itertools.permutations(range(n), 2))
        r = {}
        for key, kind in keys:
            order = int(key.split('q^')[1][0])
            lab = {pr: pair_coefficients(ctx, pr[0], pr[1], order)[order] for pr in prs}
            num = den = 0.
            for ax in axes_list(d, order):
                if kind == 'pair':
                    pairs = [(target(lab[pr], ax, order), predict_pair(ctx, key, pr[0], pr[1], ax)) for pr in prs]
                else:
                    pairs = [(sum(target(lab[(a, b)], ax, order) for a in occ for b in range(n) if b not in occ),
                              predict_summed(ctx, key, occ, ax)) for occ in occupations(n, M5_SIZES[n])]
                for y, f in pairs:
                    num += float(np.sum((f-y)**2))
                    den += float(np.sum(y**2))
            r[key] = float(np.sqrt(num/den))
        out[case] = r
        say(case, {k: f'{v:.1e}' for k, v in r.items()})
    return out


def p4a():
    enter('q2_named')
    import common4b
    import a_check
    box = {}
    a_check.write = lambda path, obj: box.update(obj)
    a_check.main()
    stored = common4b.read(common4b.HERE/'results'/'a_check.json')
    return dict(result=box, identical_to_stored=json.dumps(box, sort_keys=True) == json.dumps(stored, sort_keys=True))


def p4b():
    enter('q2_named')
    from common4b import HERE as Q, models
    import named_result as nr
    import e_validate as ev
    result = nr.load(Q/'results'/'translate_3D_n6.json', 6)
    sets = models()
    out = {}
    rng = np.random.default_rng(20261105)
    for case in ('PHU_M5', 'PHU_M12', 'PHU_D1', 'PHU_F3', 'PHU_S6'):
        out[case] = ev.compare_model(sets[case], result, rng)
        say(case, {k: v for k, v in out[case].items() if 'relative' in k or k == 'category'})
    return out


def labels():
    enter('interband')
    from common import build, grid, models, read
    from labels import jet_context, multisets
    import store_labels as sl
    out = {}
    scratch = HERE/'results'/f'_label_scratch_{tag}.npz'
    sets = dict(models(sl.SETS['development']))
    sets['PHU_S1'] = next(p for p in read(PHU/'fourth_order'/'development_4a.json')['models'] if p['case_id'] == 'PHU_S1')
    for case, root, man in (('PHU_M1', PHU/'interband', 'labels_manifest_development.json'),
                            ('PHU_S1', PHU/'fourth_order', 'labels_manifest_4a.json')):
        p = sets[case]
        d, n = p['dimension'], p['bands']
        k = grid(sl.GRID[d], d).reshape(-1, d)
        Y = sl.all_pairs(jet_context(build(p), k))
        np.savez(scratch, k=k, Y0=Y[0], Y1=Y[1], Y2=Y[2], pairs=np.array(sl.pairs(n)), multisets1=np.array(multisets(d, 1)),
                 multisets2=np.array(multisets(d, 2)))
        h = hashlib.sha256(scratch.read_bytes()).hexdigest()
        info = read(root/'results'/man)['labels'][case]
        z = np.load(root/info['file'])
        out[case] = dict(sha256=h, stored_sha256=info['sha256'], same_hash=h == info['sha256'],
                         largest_array_difference=max(float(np.abs(z[f'Y{o}']-Y[o]).max()) for o in range(3)))
        say(case, out[case])
    scratch.unlink()
    return out


import qgeom  # noqa: E402
result = globals()[phase]()
with open(HERE/'results'/f'm5_{phase}_{tag}.json', 'w') as fh:
    json.dump(dict(qgeom=qgeom.__file__, seconds=time.time()-start, result=result), fh, indent=1, ensure_ascii=False, sort_keys=True,
              default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o))
say('done', phase, tag)
