"""Four affine quotient units, trained by damped nonlinear least squares."""
import json
import os
from pathlib import Path

import numpy as np
from qgeom.benchmarks.q1_two_band.q1_selection_data import (
    _textures, _geometry, _spectral_inputs, _labels, periodic_grid,
)

out = Path(os.environ['QGEOM_OUTPUT_DIR'])
assert os.environ['QGEOM_TASK_ID'] == 'Q1_RATIONAL'
grid = periodic_grid(128)
indices = np.random.default_rng(801).permutation(128**2)
config = json.loads(Path('configs/Q1_2B_SELECTION001.json').read_text())


def dataset(scales, ntex, seed, idx):
    textures = _textures(seed, ntex, 'R')
    geom = np.stack([_geometry(*grid, t, idx) for t in textures], axis=1)
    x, y = (v.ravel()[idx] for v in grid)
    batches = []
    for scale in scales:
        settings = dict(config, spectrum=dict(config['spectrum'], scale=scale))
        z = _spectral_inputs(x, y, settings)
        target = np.stack([_labels(x, y, t, z, settings) for t in textures], axis=1)
        batches.append((z, geom, target))
    return tuple(map(np.concatenate, zip(*batches)))


def quotient(w, x):
    num = x @ w[:, :4].T
    den = 1 + x[:, 1:] @ w[:, 4:].T
    return num / den, den


def fit(x, geom, y, table, seed, arm):
    w = np.random.default_rng(seed).normal(0, .015, (4, 7))
    damping = .001
    for step in range(80):
        c, den = quotient(w, x)
        derivative = np.concatenate((np.broadcast_to(x[:, None, :], (len(x), 4, 4)),
                                     -c[:, :, None]*x[:, None, 1:]), axis=2)/den[:, :, None]
        if arm == 'response':
            residual = (geom*c[:, None, :]).sum(axis=2)-y
            jac = (geom[:, :, :, None]*derivative[:, None]).reshape(residual.size, 28)
        else:
            residual = c-table
            jac = (np.eye(4)[None, :, :, None]*derivative[:, None]).reshape(residual.size, 28)
        gram = jac.T @ jac
        delta = np.linalg.solve(gram+damping*np.diag(1+np.diag(gram)), jac.T @ residual.ravel())
        trial = w-delta.reshape(4, 7)
        ct, dt = quotient(trial, x)
        rt = (geom*ct[:, None]).sum(axis=2)-y if arm=='response' else ct-table
        if dt.min() > .05 and np.sum(rt**2) < np.sum(residual**2):
            w = trial
            damping = max(1e-10, damping/3)
            if np.max(np.abs(delta)) < 1e-8:
                break
        else:
            damping *= 5
    return w


def simplify(w):
    # Convert centered/scaled affine operands back to physical coordinates.
    def raw(a):
        slope = a[1:]/spread
        return np.r_[a[0]-slope@mean, slope]
    num, den = raw(w[:4]), raw(np.r_[1., w[4:]])
    pivot = den[np.argmax(abs(den))]
    num, den = num/pivot, den/pivot
    # A priori absolute 0.02 tolerance in normalized physical coordinates.
    if max(abs(num)) < .02:
        return [0]*4, [1,0,0,0]
    ratio = num@den/(den@den)
    if max(abs(num-ratio*den)) < .02:
        num, den = np.array([ratio,0,0,0]), np.array([1.,0,0,0])
    def snap(a):
        return np.where(abs(a-np.rint(a)) < .02, np.rint(a), a).tolist()
    return snap(num), snap(den)


z,g,y = dataset([.75,1.,1.3], 12, 93821, indices[:160])
table = np.stack([np.linalg.lstsq(a,b,rcond=None)[0] for a,b in zip(g,y)])
mean, spread = z.mean(axis=0), z.std(axis=0)
def features(z):
    return np.column_stack((np.ones(len(z)), (z-mean)/spread))

models = {(arm,seed):fit(features(z),g,y,table,seed,arm)
          for arm in ('response','table') for seed in (17,29,41,53,67)}
np.savez(out/'weights.npz',mean=mean,spread=spread,**{f'{a}_{s}':v for (a,s),v in models.items()})
forms = {key:[simplify(row) for row in w] for key,w in models.items()}
# Only now evaluate new textures, disjoint momenta, and two extrapolation scales.
z,g,y = dataset([.55,1.65], 6, 93822, indices[160:672])
truth = np.column_stack((z[:,1]/z[:,0],-z[:,2]/z[:,0],-np.ones(len(z)),np.zeros(len(z))))
rows=[]
for (arm,seed),w in models.items():
    c,den = quotient(w,features(z))
    def metrics(c):
        response = (g*c[:,None]).sum(axis=2)
        return dict(response_pct=100*np.linalg.norm(response-y)/np.linalg.norm(y),
                    coefficient_pct=100*np.linalg.norm(c-truth)/np.linalg.norm(truth))
    f=forms[arm,seed]
    raw=np.column_stack((np.ones(len(z)),z))
    cs=np.column_stack([(raw@a)/(raw@b) for a,b in f])
    rows.append(dict(arm=arm,seed=seed,raw=metrics(c),simplified=metrics(cs),forms=f,
                     minimum_abs_den=float(np.abs(den).min())))
(out/'scores.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
for arm in ('response','table'):
    rs=[r for r in rows if r['arm']==arm]
    print(arm,[(r['raw'],r['simplified']) for r in rs],rs[0]['forms'])
