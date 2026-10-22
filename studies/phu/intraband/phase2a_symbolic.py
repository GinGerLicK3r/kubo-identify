"""Phase 2a, Task A2: the order relations on the fitted formulas, symbolically, and the two-band identity X = 0.

python phase2a_symbolic.py   (from this folder; writes results/phase2a_symbolic.json)

Each fitted (pruned, frozen) formula is a sum of rational coefficients (nearest p/q, q <= 4000; the
stored values agree to <= 5.7e-11) times products of atoms: energy jets d^A eps^C, d^A Delta and
geometric blocks (form, indices, derivative axes). d_x acts by the product rule, adding an x to one
atom's derivative axes; atoms are canonicalized (symmetric indices and derivative axes sorted).
For each relation the residual polynomial is collected; surviving terms are then evaluated
numerically. X = (1/16) Omega_xy d_xg_xx + 1/4 (T_xxx g_xy - T_xxy g_xx) - (1/12) g_xx d_xOmega_xy is
evaluated with the exact geometry module on all two-band models (34 development + 6 held-out PHU_Z,
used here only as geometry) and on the CP^2, CP^3 embedding checks; the Phase 2 rank-test relations
are searched for X times an energy factor.
"""
from fractions import Fraction
import sys
import numpy as np
from common import HERE, grid, read, write, development_models, make_model
from qgeom.geometry.projector_jets import model_jets, multi_indices
from qgeom.geometry.intraband_library import intraband_context
from qgeom.geometry.library_generator import Block
from fit import library_columns, CONFIG
sys.path.insert(0, str(HERE.parent/'common'))
from fourier_model import random_model  # noqa: E402

SYM_FORMS = {'g', 'T'}


def canon_block(form, indices, derivative):
    if form in SYM_FORMS:
        indices = tuple(sorted(indices))
    elif form in ('Lambda', 'Lambda_tilde', 'ReQ5', 'ImQ5'):
        indices = (indices[0],)+tuple(sorted(indices[1:]))
    return ('B', form, tuple(indices), tuple(sorted(derivative)))


def atoms_of(column):
    atoms = [('E', e.kind, tuple(sorted(e.indices))) for e in column.energy]
    atoms += [canon_block(b.form, b.indices, b.derivative) for b in column.geometry]
    return tuple(sorted(atoms))


def fitted_polynomial(target):
    spec = CONFIG['targets'][target]
    freeze = read(HERE/'results'/f'selection_freeze_{target}_main.json')
    cols = library_columns(spec['library'], 'main')
    poly = {}
    for c, b in zip(cols, freeze['pruned_beta']):
        if b != 0:
            key = atoms_of(c)
            poly[key] = poly.get(key, 0)+Fraction(b).limit_denominator(4000)
    return poly


def d_atom(atom):
    if atom[0] == 'E':
        return ('E', atom[1], tuple(sorted(atom[2]+(0,))))
    return canon_block(atom[1], atom[2], atom[3]+(0,))


def dx(poly):
    out = {}
    for atoms, c in poly.items():
        for i in range(len(atoms)):
            new = tuple(sorted(atoms[:i]+(d_atom(atoms[i]),)+atoms[i+1:]))
            out[new] = out.get(new, 0)+c
    return {k: v for k, v in out.items() if v != 0}


def add(*terms):
    out = {}
    for factor, poly in terms:
        for k, v in poly.items():
            out[k] = out.get(k, 0)+Fraction(factor)*v
    return {k: v for k, v in out.items() if v != 0}


def atom_value(atom, context):
    if atom[0] == 'E':
        return context[atom[1]][atom[2]]
    return np.asarray(Block(atom[1], atom[2], atom[3]).evaluate(context['pj']), dtype=float)


def evaluate(poly, context):
    total = 0
    for atoms, c in poly.items():
        term = float(c)
        for a in atoms:
            term = term*atom_value(a, context)
        total = total+term
    return total


def name(atoms):
    out = []
    for a in atoms:
        d = ''.join('d'+'xy'[x] for x in (a[2] if a[0] == 'E' else a[3]))
        out.append((d+'_' if d else '')+(a[1] if a[0] == 'E' else f"{a[1]}_{''.join('xy'[x] for x in a[2])}"))
    return '*'.join(out)


X = {(('B', 'Omega', (0, 1), ()), ('B', 'g', (0, 0), (0,))): Fraction(1, 16),
     (('B', 'T', (0, 0, 0), ()), ('B', 'g', (0, 1), ())): Fraction(1, 4),
     (('B', 'T', (0, 0, 1), ()), ('B', 'g', (0, 0), ())): Fraction(-1, 4),
     (('B', 'Omega', (0, 1), (0,)), ('B', 'g', (0, 0), ())): Fraction(-1, 12)}
X = {tuple(sorted(k)): v for k, v in X.items()}


def times(poly, atoms, factor=1):
    return {tuple(sorted(k+atoms)): Fraction(factor)*v for k, v in poly.items()}


def contexts():
    for cid, p in list(development_models().items())+[(p['case_id'], p) for p in read(HERE/'heldout.json')['models']]:
        yield cid, 'two-band', make_model(p)
    for n, s in ((3, 31), (3, 32), (4, 41), (4, 42)):
        yield f'EMB_n{n}_s{s}', f'embedding CP^{n-1}', random_model(n, s)


def main():
    A = {n: fitted_polynomial(f'n{n}_xy_im') for n in (1, 2, 3, 4)}
    relations = {'A2 = 1/2 dA1': add((1, A[2]), (-Fraction(1, 2), dx(A[1]))),
                 'A4 = 1/2 dA3 - 1/24 d3A1': add((1, A[4]), (-Fraction(1, 2), dx(A[3])), (Fraction(1, 24), dx(dx(dx(A[1])))))}
    for ij in ('xx', 'xy', 'yy'):
        R = {n: fitted_polynomial(f'n{n}_{ij}') for n in range(4)}
        relations[f'R1_{ij} = 1/2 dR0'] = add((1, R[1]), (-Fraction(1, 2), dx(R[0])))
        relations[f'R3_{ij} = 1/2 dR2 - 1/24 d3R0'] = add((1, R[3]), (-Fraction(1, 2), dx(R[2])), (Fraction(1, 24), dx(dx(dx(R[0])))))
    # The chat's residual for A4: Delta (d_xDelta + 3 d_xeps^V) X - 1/2 Delta^2 d_xX, with d_xeps^V = d_xeps^C - d_xDelta
    delta, dxd, dxc = ('E', 'Delta', ()), ('E', 'Delta', (0,)), ('E', 'epsC', (0,))
    chat = add((1, times(X, (delta, dxd), -2)), (3, times(X, (delta, dxc))), (-Fraction(1, 2), times(dx(X), (delta, delta))))
    out = dict(symbolic={}, numeric={}, X={})
    for key, res in relations.items():
        out['symbolic'][key] = dict(surviving_terms=len(res), terms={name(k): str(v) for k, v in res.items()})
        print(key, 'surviving terms:', len(res))
    a4 = relations['A4 = 1/2 dA3 - 1/24 d3A1']
    out['symbolic']['A4_residual_minus_chat_expression'] = len(add((1, a4), (-1, chat)))
    print('A4 residual minus chat expression: surviving terms', out['symbolic']['A4_residual_minus_chat_expression'])
    for cid, family, model in contexts():
        k = grid(32).reshape(-1, 2)
        jets = model_jets(model, k, {}, multi_indices(2, 5))
        e, u = np.linalg.eigh(jets[()])
        context = intraband_context(e, u, jets)
        terms = [abs(evaluate({kk: v}, context)) for kk, v in X.items()]
        xval = evaluate(X, context)
        out['X'][cid] = dict(family=family, relative=float(np.linalg.norm(xval)/max(np.linalg.norm(t) for t in terms)))
        if family == 'two-band':
            row = {}
            for key, res in relations.items():
                if res:
                    scale = max(np.linalg.norm(evaluate({kk: v}, context)) for kk, v in res.items())
                    row[key] = float(np.linalg.norm(evaluate(res, context))/scale)
            out['numeric'][cid] = row
        print(cid, family, f"X {out['X'][cid]['relative']:.1e}", {kk: f'{v:.0e}' for kk, v in out['numeric'].get(cid, {}).items()})
    # Was X times an energy factor a Phase 2 rank-test relation?
    rank = read(HERE/'results'/'library_rank.json')
    xnames = {'g_xy*T_xxx', 'g_xx*T_xxy', 'Omega_xy*dx_g_xx', 'g_xx*dx_Omega_xy'}
    found = []
    for lib, d in rank.items():
        for rel in d['relations']:
            geoms = {t.split(' | ')[1] for t in [rel['dropped']]+list(rel['equals'])}
            if geoms <= xnames and len(geoms) >= 3:
                found.append(dict(library=lib, dropped=rel['dropped'], equals={k: f"{v['p']}/{v['q']}" for k, v in rel['rational'].items()}))
    out['rank_test_X_relations'] = found
    for f in found:
        print('rank-test relation', f)
    write(HERE/'results'/'phase2a_symbolic.json', out)


if __name__ == '__main__':
    main()
