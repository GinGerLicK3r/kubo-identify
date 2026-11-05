"""Phase 4b: evaluate the assembled named order-q² integrand Y^{νγ}_{ij,hk} (Tasks C4, E, F, G).

The translated result (translate.py, one data set chosen as the source of the column order) is
  Y^{νγ}_{ij,hk} = Σ_blocks (1/|stab|) Σ_{g ∈ {e,(ij),(hk),(ij)(hk)}} sign(g) g·[ M G_M ] / (ε^γ − ε^ν)²,
with the monomial's summed bands μ (and λ ≠ μ) running over the bands other than ν, γ. The sum over g restores the images of
the representative monomial (antisymmetry in ij, symmetry in hk); each G_M is already projected on its stabilizer.

evaluate(data, model, nu, ga, axes, result) -> array over the grid points of data (axes = (i, j, h, k) as axis numbers).
"""
import numpy as np
import census_tools as ct
import blocks as bk
import translate as tr

LET = bk.LET


def load(path_json, n_source):
    """[(block, [(Fraction, Col)])] from a translate_<tag>.json; the columns are rebuilt in the order of n_source."""
    from fractions import Fraction
    from common4b import read
    res = read(path_json)
    by_name = {b['name']: b for b in bk.blocks()}
    out = []
    for r in res['blocks']:
        b = by_name[r['block']]
        if not r.get('terms'):
            continue
        cols, _ = tr.ordered_columns(b, n_source)
        out.append((b, [(Fraction(t['fraction']), cols[t['index']]) for t in r['terms']]))
    return out


def _energy(data, model, factor, bands, ax_of):
    eps = data.eps[model]                          # (n, multi-index, pts)
    kind = factor[0]
    if kind == 'w':
        return eps[bands[factor[1]], 0]-eps[bands['nu'], 0]
    if kind == 'e':
        return eps[bands['nu'], 0]
    lets = factor[2]
    idx = data.table[len(lets)][tuple(ax_of[x] for x in lets)]
    return eps[bands[factor[1]], idx]


def block_value(data, model, nu, ga, axes, b, terms, mono=True, mu_rank=None):
    """Contribution of one block (all images, all summed-band choices); mono=False drops the energy monomial and the
    1/(ε^γ − ε^ν)² factor (returns Σ_images G only; for checks). mu_rank: keep only the summed band μ whose rank among the
    bands other than ν, γ (band indices are ordered by energy) equals mu_rank."""
    n = data.n
    ax = dict(zip(LET, axes))
    others = [m for m in range(n) if m not in (nu, ga)]
    extra = [l for l in b['fixed'] if l in ('mu', 'la')]
    if not extra:
        choices = [()]
    elif len(extra) == 1:
        choices = [(m,) for m in others]
    else:
        choices = [(m, l) for m in others for l in others if l != m]
    if mu_rank is not None:                         # universality test: only the summed band μ of this rank (by energy)
        choices = [ch for ch in choices if ch and others.index(ch[0]) == mu_rank]
    total = np.zeros(data.pts)
    eps = data.eps[model]
    inv_d2 = 1/(eps[ga, 0]-eps[nu, 0])**2
    for perm, sign in bk.GROUP:
        gl = {LET[t]: LET[perm[t]] for t in range(4)}            # letter x -> g(x)
        ax_of = {x: ax[gl[x]] for x in LET}
        for ch in choices:
            bands = dict(nu=nu, ga=ga, **dict(zip(extra, ch)))
            assign = np.array([[bands[l] for l in b['fixed']]])
            blk = ct.Blocks(data, b['fixed'], b['letters'], np.array([model]), assign,
                            np.array([[ax_of[x] for x in b['letters']]]))
            G = sum(float(c)*col.values(blk) for c, col in terms)
            if mono:
                E = np.ones(data.pts)
                for f in b['monomial']:
                    E = E*_energy(data, model, f, bands, ax_of)
                G = G*E*inv_d2
            total = total+sign*G
    return total/len(b['stab'])


def evaluate(data, model, nu, ga, axes, result):
    return sum(block_value(data, model, nu, ga, axes, b, terms) for b, terms in result)


class DataK(ct.Data):
    """census_tools.Data at arbitrary momenta k (array (points, d)) instead of a uniform grid."""

    def __init__(self, params, k, order=4):
        import itertools
        from qgeom.geometry.multiband_jets import model_band_jets
        from qgeom.geometry.projector_jets import multi_indices
        from common import build
        self.d, self.n = params[0]['dimension'], params[0]['bands']
        self.cases = None
        self.mi = [()]+multi_indices(self.d, order)
        mi_id = {m: t for t, m in enumerate(self.mi)}
        ctxs = [model_band_jets(build(p), k, order) for p in params]
        self.ctxs = ctxs
        self.pts = k.shape[0]
        self.P = np.stack([np.stack([np.stack([c['P'][b][m] for m in self.mi]) for b in range(self.n)]) for c in ctxs])
        self.eps = np.stack([np.stack([np.stack([c['eps'][b][m] for m in self.mi]) for b in range(self.n)]) for c in ctxs])
        self.H = np.stack([np.stack([c['H'][m] for m in self.mi]) for c in ctxs])
        self.table = {}
        for r in range(order+1):
            t = np.zeros((self.d,)*r, dtype=int)
            for ax in itertools.product(range(self.d), repeat=r):
                t[ax] = mi_id[tuple(sorted(ax))]
            self.table[r] = t


# --- vectorized evaluation over many (model, ν, γ, axes) rows -------------------------------------------------------

def choices(b, n, nu_ga_rows):
    extra = [l for l in b['fixed'] if l in ('mu', 'la')]
    if not extra:
        return extra, [()]
    if len(extra) == 1:
        return extra, [(c,) for c in range(n-2)]
    return extra, [(c1, c2) for c1 in range(n-2) for c2 in range(n-2) if c1 != c2]


def block_rows(data, rows, b, cols, mu_rank=None):
    """(len(rows) * pts, len(cols)) values of the library columns of one energy factor on label rows."""
    n = data.n
    R = len(rows)
    model = np.array([r[0] for r in rows])
    nu = np.array([r[1] for r in rows])
    ga = np.array([r[2] for r in rows])
    others = np.array([[m for m in range(n) if m not in (r[1], r[2])] for r in rows])
    extra, chs = choices(b, n, rows)
    if mu_rank is not None:                     # universality: only the summed band μ of this rank (by energy)
        chs = [ch for ch in chs if ch and ch[0] == mu_rank]
    eps = data.eps
    inv_d2 = (1/(eps[model, ga, 0]-eps[model, nu, 0])**2).reshape(-1)
    out = np.zeros((R*data.pts, len(cols)))
    for perm, sign in bk.GROUP:
        gl = {bk.LET[t]: bk.LET[perm[t]] for t in range(4)}
        axes = {x: np.array([r[3][bk.LET.index(gl[x])] for r in rows]) for x in bk.LET}
        for ch in chs:
            bands = dict(nu=nu, ga=ga, **{l: others[:, c] for l, c in zip(extra, ch)})
            assign = np.stack([bands[l] for l in b['fixed']], 1)
            blk = ct.Blocks(data, b['fixed'], b['letters'], model, assign, np.stack([axes[x] for x in b['letters']], 1)
                            if b['letters'] else np.zeros((R, 0), dtype=int))
            X = ct.evaluate(cols, blk)
            E = np.ones((R, data.pts))
            for f in b['monomial']:
                if f[0] == 'w':
                    E = E*(eps[model, bands[f[1]], 0]-eps[model, nu, 0])
                else:
                    idx = data.table[len(f[2])][tuple(axes[x] for x in f[2])]
                    E = E*eps[model, bands[f[1]], idx]
            out += (sign/len(b['stab']))*X*(E.reshape(-1)*inv_d2)[:, None]
    return out




def rows_value(data, rows, result):
    """Named result on rows [(model, ν, γ, (i, j, h, k))]: array (len(rows), pts)."""
    tot = np.zeros(len(rows)*data.pts)
    for b, terms in result:
        if len(b['fixed']) > data.n:
            continue
        X = block_rows(data, rows, b, [c for _, c in terms])
        tot += X@np.array([float(f) for f, _ in terms])
    return tot.reshape(len(rows), data.pts)


class DataCtx(ct.Data):
    """census_tools.Data built from existing jet contexts (e.g. the unoccupied-split contexts of split_model)."""

    def __init__(self, ctxs, d, order=3):
        import itertools
        from qgeom.geometry.projector_jets import multi_indices
        self.d, self.n = d, len(ctxs[0]['P'])
        self.cases = None
        self.mi = [()]+multi_indices(d, order)
        mi_id = {m: t for t, m in enumerate(self.mi)}
        self.ctxs = ctxs
        self.pts = ctxs[0]['P'][0][()].shape[0]
        self.P = np.stack([np.stack([np.stack([c['P'][b][m] for m in self.mi]) for b in range(self.n)]) for c in ctxs])
        self.eps = np.stack([np.stack([np.stack([c['eps'][b][m] for m in self.mi]) for b in range(self.n)]) for c in ctxs])
        self.H = np.stack([np.stack([c['H'][m] for m in self.mi]) for c in ctxs])
        self.table = {}
        for r in range(order+1):
            t = np.zeros((d,)*r, dtype=int)
            for ax in itertools.product(range(d), repeat=r):
                t[ax] = mi_id[tuple(sorted(ax))]
            self.table[r] = t
