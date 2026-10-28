"""Phase 3b task T3, unoccupied-split test: which band-summed pieces depend only on the occupied bands?

python t3_split.py   (from this folder) -> results/t3_split.json

For a model H and an occupied set, H' (split_model.py) keeps every occupied P^nu[k] and eps^nu[k] and splits the
unoccupied subspace into new bands (three random M per pattern). For each band-summed piece
S = sum_{nu occ} sum_{gamma unocc} X^{nu gamma} (every component, every point) the relative change
||S[H'] - S[H]|| / ||S[H]|| is reported (maximum and minimum over the three draws). Pieces:
  two-state forms with no energy factor (default of Q3: the geometric factor of each band-summed term):
    order 2: g^{nu gamma}, Omega^{nu gamma};
    order 3: d g^{nu gamma}, d Omega^{nu gamma}, Re[Xi], Im[Xi], Re[Torsion], Im[Torsion], T^{nu gamma};
  the unit-weight triple sum sum_{mu != nu, gamma} Tr[e^{nu gamma}_x e^{gamma mu}_y e^{mu nu}_z] (Re and Im);
  the w1-weighted triple sum (eps^mu - eps^nu)/(eps^gamma - eps^nu) x triple (energy factors of unoccupied bands);
  controls: sum_{nu occ} g^nu (unchanged), sum_{gamma unocc} g^gamma (changes);
  the band-summed labels at orders q^0 and q^1 (they carry 1/(eps^gamma - eps^nu)^p, so they change).
A piece with relative change at roundoff is a function of the occupied bands alone.
Models: development n = 4 and 5 (2D and 3D, normal and Chern), every occupation pattern of M5. Grids 2D N = 5, 3D N = 3.
"""
import itertools
import zlib
import numpy as np
from common import HERE, models, build, grid, write
from split_model import split_context
from qgeom.geometry.multiband_jets import model_band_jets
from qgeom.geometry import multistate_invariants as mi
from labels import pair_coefficients
from library_eval import occupations, M5_SIZES

GRID = {2: 5, 3: 3}
DRAWS = 3


def comps(d, r):
    return list(itertools.product(range(d), repeat=r))


def pieces(ctx, occ, unocc):
    d = ctx['dimension']
    ev = lambda e: mi.evaluate(ctx, e)
    pairs = [(a, b) for a in occ for b in unocc]
    out = {}
    for name in ('g_ab', 'Omega_ab'):
        out[name] = np.stack([sum(ev(mi.two_state(name, a, b, c)).real for a, b in pairs) for c in comps(d, 2)])
    for name in ('Xi_ab', 'Torsion_ab'):
        vals = np.stack([sum(ev(mi.two_state(name, a, b, c)) for a, b in pairs) for c in comps(d, 3)])
        out['Re'+name], out['Im'+name] = vals.real, vals.imag
    out['T_ab'] = np.stack([sum(ev(mi.two_state('T_ab', a, b, c)).real for a, b in pairs) for c in comps(d, 3)])
    for name in ('g', 'Omega'):
        out['d'+name+'_ab'] = np.stack([sum(ev(mi.derivative(mi.two_state(name+'_ab', a, b, c[1:]), (c[0],))).real
                                            for a, b in pairs) for c in comps(d, 3)])
    eps = ctx['eps']
    tri = np.stack([sum(ev(mi.three_state('triple', a, b, m, c)) for a, b in pairs
                        for m in range(ctx['bands']) if m not in (a, b)) for c in comps(d, 3)])
    out['Re unit-weight triple sum'], out['Im unit-weight triple sum'] = tri.real, tri.imag
    triw = np.stack([sum((eps[m][()]-eps[a][()])/(eps[b][()]-eps[a][()])*ev(mi.three_state('triple', a, b, m, c))
                         for a, b in pairs for m in range(ctx['bands']) if m not in (a, b)) for c in comps(d, 3)])
    out['Re w1 triple sum'], out['Im w1 triple sum'] = triw.real, triw.imag
    out['control: sum_nu occ g^nu'] = np.stack([sum(ev(mi.single('g', a, c)).real for a in occ) for c in comps(d, 2)])
    out['control: sum_gamma unocc g^gamma'] = np.stack([sum(ev(mi.single('g', b, c)).real for b in unocc) for c in comps(d, 2)])
    for o in (0, 1):
        y = sum(pair_coefficients(ctx, a, b, o)[o] for a, b in pairs)
        out[f'label order q^{o}'] = y.real if o == 0 else y.imag
    return out


def main():
    sets = models(('development', 'development_n5', 'development_3b'))
    report = {}
    for case, p in sets.items():
        d, n = p['dimension'], p['bands']
        if n < 4:
            continue
        model = build(p)
        k = grid(GRID[d], d).reshape(-1, d)
        ctx = model_band_jets(model, k, 3)
        r = {}
        for occ in occupations(n, M5_SIZES[n]):
            unocc = [b for b in range(n) if b not in occ]
            ref = pieces(ctx, list(occ), unocc)
            changes = {key: [] for key in ref}
            preserved = 0.
            for draw in range(DRAWS):
                ctx2, info = split_context(model, k, occ, 3, seed=zlib.crc32(f'{case}{occ}{draw}'.encode()))
                for r_, b in enumerate(occ):
                    preserved = max(preserved, float(np.abs(ctx2['P'][r_][()]-ctx['P'][b][()]).max()))
                new = pieces(ctx2, list(range(len(occ))), list(range(len(occ), n)))
                for key in ref:
                    changes[key].append(float(np.linalg.norm(new[key]-ref[key])/max(np.linalg.norm(ref[key]), 1e-300)))
            r[str(occ)] = dict(occupied_projector_preserved=preserved,
                               relative_change={k_: [min(v), max(v)] for k_, v in changes.items()})
        report[case] = dict(d=d, n=n, patterns=r)
        worst = {k_: max(v['relative_change'][k_][1] for v in r.values()) for k_ in next(iter(r.values()))['relative_change']}
        least = {k_: min(v['relative_change'][k_][0] for v in r.values()) for k_ in worst}
        print(case, d, n, {k_: f'{least[k_]:.1e}..{worst[k_]:.1e}' for k_ in worst}, flush=True)
    keys = next(iter(next(iter(report.values()))['patterns'].values()))['relative_change']
    summary = {k_: [min(v['relative_change'][k_][0] for r in report.values() for v in r['patterns'].values()),
                    max(v['relative_change'][k_][1] for r in report.values() for v in r['patterns'].values())] for k_ in keys}
    write(HERE/'results'/'t3_split.json', dict(summary=summary, per_model=report, settings=dict(grid=GRID, draws=DRAWS)))
    for k_, v in summary.items():
        print(f'{v[0]:.1e} .. {v[1]:.1e}  {k_}')


if __name__ == '__main__':
    main()
