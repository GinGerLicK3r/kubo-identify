"""Phase 2b, Task C6: the general result on two-band models, and its reduction to the Phase 2 formulas (q || x).

python two_band_check.py   (from this folder; writes results/two_band_check.json)

1. Numerical: the frozen index-form C1-C4 predictors against the exact labels on the n = 2 models
   PHU_N1-N4 (all components, N = 32). They were fitted on n = 3, 4 only.
2. Symbolic: the general C_r are evaluated at q || x (every dummy index = x) as exact rational polynomials
   in atoms (energy jets d^A eps^C, d^A Delta; forms with indices and derivative axes), converted to the
   uncentred coefficients of F^{VV}_ij[k, t x] by
       F_n = sum_{m=0..n} (1/2)^m/m! d_x^m C_{n-m},   C_0 = v^V_i v^V_j,
   (since F[k, q] = (centred F)[k + q/2, q]), and rewritten in the (eps^C, Delta) basis of Phase 2
   (d^A eps^V = d^A eps^C - d^A Delta). Phase 2's pruned formulas (studies/phu/intraband,
   selection_freeze_n<n>_<ij>_main.json, nearest fractions q <= 4000) are subtracted.
3. The difference D is reduced with the Phase 2 rank-test relations (studies/phu/intraband/results/
   library_rank.json, exact fractions): every atom monomial that Phase 2 dropped is replaced by its
   relation, repeatedly, until only Phase 2's kept columns remain. Agreement means D = 0 exactly after
   the reduction; the relations used are listed. Each relation used is evaluated on the n = 2 models and
   on n = 3, 4 models (PHU_A1, PHU_A7): it is a two-band identity if it fails there, and holds for every
   n otherwise. Two-band relations are then matched to the named identities
   Omega_xy^2 = 4 det[g] and X = 0 (Phase 2a) times energy factors, where possible.
"""
from fractions import Fraction
import itertools
import math
import sys
import numpy as np
from qgeom.geometry.hermitian_forms import hermitian_form
from qgeom.geometry.index_library import generate_index_library, _flat, groups
from qgeom.geometry.intraband_library import generate_intraband_library
from common import HERE, models, TwoEnergyModel, grid, read, write
import fit as F

P2 = HERE.parent/'intraband'
P2_CONFIG = read(P2/'config.json')
P2_FROZEN = read(P2/P2_CONFIG['library_file'])['libraries']
P2_RANK = read(P2/'results'/'library_rank.json')
SYM = {'g', 'T'}
TAIL = {'Lambda', 'Lambda_tilde', 'ReQ5', 'ImQ5'}


# ---------- atoms and polynomials ---------------------------------------------------------
def energy_atom(kind, idx):
    return ('E', kind, tuple(sorted(idx)))


def form_atom(form, idx, der=()):
    """Canonical block atom and sign (0 if it vanishes): Omega antisymmetric, g/T symmetric, tails sorted."""
    idx, sign = tuple(idx), 1
    if form == 'Omega':
        if idx[0] == idx[1]:
            return None, 0
        if idx[0] > idx[1]:
            idx, sign = idx[::-1], -1
    elif form in SYM:
        idx = tuple(sorted(idx))
    elif form in TAIL:
        idx = (idx[0],)+tuple(sorted(idx[1:]))
    return ('B', form, idx, tuple(sorted(der))), sign


def mul(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(sorted(ka+kb))
            out[k] = out.get(k, 0)+va*vb
    return {k: v for k, v in out.items() if v != 0}


def add(*terms):
    out = {}
    for factor, poly in terms:
        for k, v in poly.items():
            out[k] = out.get(k, 0)+Fraction(factor)*v
    return {k: v for k, v in out.items() if v != 0}


def d_atom(atom, axis=0):
    if atom[0] == 'E':
        return energy_atom(atom[1], atom[2]+(axis,))
    return form_atom(atom[1], atom[2], atom[3]+(axis,))[0]


def dx(poly):
    out = {}
    for atoms, c in poly.items():
        for i in range(len(atoms)):
            new = tuple(sorted(atoms[:i]+(d_atom(atoms[i]),)+atoms[i+1:]))
            out[new] = out.get(new, 0)+c
    return {k: v for k, v in out.items() if v != 0}


def eps_v(idx):
    """d^A eps^V in the (eps^C, Delta) basis."""
    return {(energy_atom('epsC', idx),): Fraction(1), (energy_atom('Delta', idx),): Fraction(-1)}


def factor_poly(factor, values):
    kind, d = factor
    if kind == 'epsV':
        return eps_v(values)
    if kind == 'Delta':
        return {(energy_atom('Delta', values),): Fraction(1)}
    atom, sign = form_atom(kind, values[d:], values[:d])
    return {(atom,): Fraction(sign)} if sign else {}


def pattern_poly(column, i, j, axis=0):
    factors, labels = _flat(column.pattern)
    values = [i if c == 'i' else j if c == 'j' else axis for c in labels]
    out, pos = {(): Fraction(1)}, 0
    for f in factors:
        size = sum(s for s, _ in groups(f))
        out = mul(out, factor_poly(f, tuple(values[pos:pos+size])))
        pos += size
    return out


def general_c(r, i, j):
    """C_r at q || x (dummy indices = x) for the frozen predictor; odd r: the coefficient of i."""
    fit = read(HERE/'results'/f'fit_C{r}.json')
    pool = {c.code: c for c in generate_index_library(r)}
    total = {}
    for t in fit['pruned']['terms']:
        col = pool[t['code']]
        s = 1 if col.parity == 'sym' else -1
        half = add((Fraction(1, 2), pattern_poly(col, i, j)), (Fraction(s, 2), pattern_poly(col, j, i)))
        total = add((1, total), (Fraction(t['fraction']), half))
    return total


def uncentred(n, i, j):
    """(real part, imaginary part) of F_n_{ij} along x from the general result."""
    c0 = mul(eps_v((i,)), eps_v((j,)))
    re, im = {}, {}
    for m in range(n+1):
        r = n-m
        poly = c0 if r == 0 else general_c(r, i, j)
        for _ in range(m):
            poly = dx(poly)
        w = Fraction(1, 2**m*math.factorial(m))
        if r % 2:
            im = add((1, im), (w, poly))
        else:
            re = add((1, re), (w, poly))
    return re, im


# ---------- Phase 2 side ------------------------------------------------------------------
def p2_atoms(column):
    atoms = [energy_atom(e.kind, e.indices) for e in column.energy]
    for b in column.geometry:
        atom, sign = form_atom(b.form, b.indices, b.derivative)
        assert sign == 1
        atoms.append(atom)
    return tuple(sorted(atoms))


def p2_library(lib):
    target = tuple(P2_FROZEN[lib]['target'])
    return generate_intraband_library(target)


def p2_formula(target):
    spec = P2_CONFIG['targets'][target]
    freeze = read(P2/'results'/f'selection_freeze_{target}_main.json')
    pool = {c.name: c for c in p2_library(spec['library'])}
    cols = [pool[w] for w in P2_FROZEN[spec['library']]['columns']]
    out = {}
    for c, b in zip(cols, freeze['pruned_beta']):
        if b != 0:
            out[p2_atoms(c)] = out.get(p2_atoms(c), 0)+Fraction(b).limit_denominator(4000)
    return out


def p2_relations(lib):
    """{dropped atoms: (polynomial it equals, relation record)} with exact fractions."""
    by_name = {c.name: p2_atoms(c) for c in p2_library(lib)}
    out = {}
    for rel in P2_RANK[lib]['relations']:
        rhs = {}
        for name, frac in rel['rational'].items():
            rhs[by_name[name]] = rhs.get(by_name[name], 0)+Fraction(frac['p'], frac['q'])
        out[by_name[rel['dropped']]] = (rhs, rel)
    return out, set(by_name.values())


def reduce(poly, relations):
    used = []
    for _ in range(50):
        hits = [k for k in poly if k in relations]
        if not hits:
            return poly, used
        for k in hits:
            c = poly.pop(k)
            used.append(k)
            poly = add((1, poly), (c, relations[k][0]))
    raise RuntimeError('reduction did not terminate')


# ---------- numerics ----------------------------------------------------------------------
class AtomContext:
    def __init__(self, model, k):
        self.model, self.k = model, k
        self.P = model.projector_jets(k, 6)
        self.cache = {}

    def value(self, atom):
        if atom not in self.cache:
            if atom[0] == 'E':
                f = self.model.eps_c if atom[1] == 'epsC' else self.model.delta
                self.cache[atom] = f(self.k, atom[2])
            else:
                self.cache[atom] = np.asarray(hermitian_form(atom[1], self.P, atom[2], atom[3]), dtype=float)
        return self.cache[atom]

    def evaluate(self, poly):
        total = 0
        for atoms, c in poly.items():
            term = float(c)
            for a in atoms:
                term = term*self.value(a)
            total = total+term
        return total


def relation_violation(ctx, dropped, rhs):
    lhs = ctx.evaluate({dropped: Fraction(1)})
    return float(np.linalg.norm(lhs-ctx.evaluate(rhs))/max(np.linalg.norm(lhs), 1e-300))


def named_identities():
    """Omega_xy^2 - 4 det[g] and 16 X (Phase 2a) as polynomials."""
    b = lambda f, i, d=(): form_atom(f, i, d)[0]
    y = {tuple(sorted((b('Omega', (0, 1)), b('Omega', (0, 1))))): Fraction(1),
         tuple(sorted((b('g', (0, 0)), b('g', (1, 1))))): Fraction(-4), tuple(sorted((b('g', (0, 1)), b('g', (0, 1))))): Fraction(4)}
    x = {tuple(sorted((b('Omega', (0, 1)), b('g', (0, 0), (0,))))): Fraction(1), tuple(sorted((b('T', (0, 0, 0)), b('g', (0, 1))))): Fraction(4),
         tuple(sorted((b('T', (0, 0, 1)), b('g', (0, 0))))): Fraction(-4), tuple(sorted((b('Omega', (0, 1), (0,)), b('g', (0, 0))))): Fraction(-4, 3)}
    return {'Omega_xy^2 - 4 det[g]': y, '16 X': x}


def name(atoms):
    out = []
    for a in atoms:
        d = ''.join('∂_'+'xy'[x] for x in (a[2] if a[0] == 'E' else a[3]))
        if a[0] == 'E':
            out.append(d+(' ' if d else '')+('Δ' if a[1] == 'Delta' else 'ε^C'))
        else:
            idx = ''.join('xy'[x] for x in a[2])
            if a[1] in TAIL:
                idx = idx[0]+','+idx[1:]
            out.append(d+(' ' if d else '')+dict(g='g', Omega='Ω', T='T', Lambda='Λ', Lambda_tilde='Λ̃', ReQ5='Re[Q', ImQ5='Im[Q')[a[1]]
                       + f'_{idx}'+(']' if a[1] in ('ReQ5', 'ImQ5') else ''))
    return ' '.join(out)


def main():
    out = dict(numeric_general_on_two_band={}, symbolic={}, relations_used={})
    # 1. numerical check of the index-form predictors on n = 2 models
    two = models('two_band')
    for n in (1, 2, 3, 4):
        columns = F.frozen_columns(n)
        beta = np.asarray(read(HERE/'results'/f'selection_freeze_C{n}.json')['beta'])
        for cid, p in two.items():
            block = F.model_block(p, n, columns, grid_n=32)
            out['numeric_general_on_two_band'].setdefault(cid, {})[f'C{n}'] = float(np.linalg.norm(block['X']@beta-block['y'].real)/np.linalg.norm(block['y']))
    print('general C on two-band models', out['numeric_general_on_two_band'], flush=True)
    # 2-3. symbolic comparison with Phase 2
    ctxs = {cid: AtomContext(TwoEnergyModel(p), grid(24, 2).reshape(-1, 2)) for cid, p in two.items()}
    multi = {cid: AtomContext(TwoEnergyModel(models('development_2d')[cid]), grid(24, 2).reshape(-1, 2)) for cid in ('PHU_A1', 'PHU_A7')}
    ids = named_identities()
    for n in range(5):
        for ij, (i, j) in (('xx', (0, 0)), ('xy', (0, 1)), ('yy', (1, 1))):
            re, im = uncentred(n, i, j)
            for part, ours in (('', re), ('_im', im)):
                target = f'n{n}_{ij}{part}'
                if target not in P2_CONFIG['targets']:
                    assert not ours, target
                    continue
                theirs = p2_formula(target) if (P2/'results'/f'selection_freeze_{target}_main.json').exists() else {}
                diff = add((1, ours), (-1, theirs))
                lib = P2_CONFIG['targets'][target]['library']
                rels, generated = p2_relations(lib)
                outside = [k for k in ours if k not in generated]
                reduced, used = reduce(dict(diff), rels)
                rec = dict(terms_general=len(ours), terms_phase2=len(theirs), difference_terms=len(diff),
                           atoms_outside_phase2_library=[name(k) for k in outside],
                           after_reduction_terms=len(reduced), relations_used=[name(k) for k in used])
                if reduced:
                    rec['after_reduction'] = {name(k): str(v) for k, v in reduced.items()}
                if diff:
                    rec['difference_numeric_two_band'] = max(float(np.linalg.norm(c.evaluate(diff))/max(np.linalg.norm(c.evaluate(ours)), 1e-300))
                                                            for c in ctxs.values())
                out['symbolic'][target] = rec
                for k in used:
                    if name(k) in out['relations_used']:
                        out['relations_used'][name(k)]['targets'].append(target)
                        continue
                    rhs, rel = rels[k]
                    two_v = max(relation_violation(c, k, rhs) for c in ctxs.values())
                    multi_v = max(relation_violation(c, k, rhs) for c in multi.values())
                    entry = dict(library=lib, equals={name(a): str(v) for a, v in rhs.items()},
                                 violation_two_band=two_v, violation_n3_n4=multi_v,
                                 kind='two-band identity' if multi_v > 1e-8 else 'every n', targets=[target])
                    if entry['kind'] == 'two-band identity':
                        entry['matches'] = match_named(k, rhs, ids)
                    out['relations_used'][name(k)] = entry
                print(target, {a: b for a, b in rec.items() if a not in ('after_reduction', 'relations_used')}, flush=True)
    write(HERE/'results'/'two_band_check.json', out)


def match_named(dropped, rhs, ids):
    """Is relation (dropped - rhs) = (energy factors) x (named identity or its d_x derivatives)? Exact search."""
    rel = add((1, {dropped: Fraction(1)}), (-1, rhs))
    energy = tuple(a for a in dropped if a[0] == 'E')
    for label, poly in ids.items():
        for m in range(3):
            base = poly
            for _ in range(m):
                base = dx(base)
            cand = {tuple(sorted(k+energy)): v for k, v in base.items()}
            lead = next((cand[k] for k in rel if k in cand), None)
            if lead is None:
                continue
            ratio = rel[next(k for k in rel if k in cand)]/lead
            if not add((1, rel), (-ratio, cand)):
                return f'{ratio} x {name(energy)} x d_x^{m}({label})'
    return 'combination (see equals); not a single named identity times energy factors'


if __name__ == '__main__':
    main()
