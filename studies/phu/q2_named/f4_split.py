"""Phase 4b Task F4: the unoccupied-split test on the named terms of the band-summed result.

python f4_split.py -> results/f4_split.json

The terms with no unoccupied energy are those of the energy block 1 (no energy factor at all; every other block carries
(ε^γ − ε^ν)^{-1} or ^{-2} or ε^γ − ε^ν). For each such term X (with its images), band-summed: S = Σ_{ν∈occ} Σ_{γ∉occ} X^{νγ}.
H′ = Σ_{ν∈occ} ε^ν P^ν + P^u M P^u + E₀ P^u keeps every occupied P^ν[k] and ε^ν[k] and changes how the unoccupied subspace
splits into bands (studies/phu/interband/split_model.split_context, as in Phases 3b and 4a). Relative change ||S′ − S|| / ||S||
over 8 development models (n = 4, 5, 6; 2D and 3D, normal gaps), every occupation pattern with 1 or 2 occupied bands
(non-adjacent included), 2 draws of M, 6 letter assignments, grids 2D N = 5, 3D N = 3.
A term is "unchanged" if the largest relative change is <= 1e-10 (it depends on occupied-band quantities only).
"""
import itertools
import numpy as np
from common4b import HERE, models, build, grid, write, log
import named_result as nr
from labels import jet_context  # noqa: E402
from split_model import split_context  # noqa: E402
from library_eval import axes_list  # noqa: E402

CASES = ['PHU_M5', 'PHU_M12', 'PHU_F1', 'PHU_F3', 'PHU_F4', 'PHU_S1', 'PHU_S2', 'PHU_S6']


def summed(data, occ, n, rows_ax, b, col):
    rows = [(0, nu, ga, ax) for ax in rows_ax for nu in occ for ga in range(n) if ga not in occ]
    V = nr.block_rows(data, rows, b, [col])[:, 0].reshape(len(rows_ax), -1, data.pts)
    return V.sum(1)


def main():
    rng = np.random.default_rng(20261270)
    result = nr.load(HERE/'results'/'translate_3D_n6.json', 6)
    free = [(b, terms) for b, terms in result if b['name'] == '(ε^γ − ε^ν) (ε^γ − ε^ν)']
    sets = models()
    change = {}
    whole = []
    for case in CASES:
        p = sets[case]
        d, n = p['dimension'], p['bands']
        model = build(p)
        k = grid({2: 5, 3: 3}[d], d).reshape(-1, d)
        ctx = jet_context(model, k, 3)
        data = nr.DataCtx([ctx], d)
        axs = axes_list(d, 2)
        axs = [axs[t] for t in rng.choice(len(axs), 6, replace=False)]
        for occ in [o for s in (1, 2) for o in itertools.combinations(range(n), s)]:
            for _ in range(2):
                try:
                    ctx2, _ = split_context(model, k, list(occ), 3, seed=int(rng.integers(1 << 30)))
                except ValueError:
                    continue
                data2 = nr.DataCtx([ctx2], d)
                occ2 = list(range(len(occ)))
                tot, tot2 = 0, 0
                for b, terms in free:
                    for c, col in terms:
                        S = summed(data, occ, n, axs, b, col)
                        S2 = summed(data2, occ2, n, axs, b, col)
                        nm = col.display()
                        r = float(np.linalg.norm(S2-S)/max(np.linalg.norm(S), 1e-300))
                        change.setdefault(nm, []).append(r)
                        tot = tot+float(c)*S
                        tot2 = tot2+float(c)*S2
                whole.append(float(np.linalg.norm(tot2-tot)/np.linalg.norm(tot)))
        log(f'{case}: done ({len(change)} terms)')
    out = dict(models=CASES, terms={nm: dict(min=min(v), max=max(v), unchanged=max(v) <= 1e-10) for nm, v in change.items()},
               energy_free_part=dict(min=min(whole), max=max(whole)))
    for nm, v in out['terms'].items():
        log(f"{'UNCHANGED' if v['unchanged'] else 'changes  '}  {v['min']:.1e} .. {v['max']:.1e}   {nm}")
    log(f"energy-free part as a whole: {out['energy_free_part']}")
    write(HERE/'results'/'f4_split.json', out)


if __name__ == '__main__':
    main()
