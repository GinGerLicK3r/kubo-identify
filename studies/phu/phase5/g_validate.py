"""Phase 5 Task G (and the H2 validation): the named result against labels, with the Phase 4b validation code.

python g_validate.py MODE TARGET
  MODE   pointwise | finiteq | universality | symmetry | heldout
  TARGET correction  the canonical correction (results/translate_3D_n6.json) against the correction labels (B1)
         complete    the complete conserved-current order-q² summand (H2: results/h2_complete.json) against the labels
                     with the conserved current at both vertices (B1, before the subtraction)
-> results/g_<MODE>_<TARGET>.json

The functions of q2_named/e_validate.py are used unchanged; only the module globals that select the data are replaced in
this process: the label (pair_coefficients) is the correction series (correction.pair_coefficients with the weight
difference) or the conserved-current series; the finite-q literal summand is the conserved minus the midpoint summand
(or the conserved summand), Gauss–Legendre λ integral with 12 nodes; the held-out set is PHU_E1-E9; outputs go to
studies/phu/phase5/results/. Checks (as Phase 4b):
  pointwise    development models n = 4, 5, 6 (2D, 3D; normal, Chern, small gap), 16 random points, 12 random letter
               assignments, every ordered pair; band-summed over every occupation pattern with 1-3 occupied bands
               (non-adjacent included); worst error / largest label per model;
  finiteq      PHU_F3, PHU_S3 (Chern), PHU_S6: q = ±t u, t = 0.04, 0.02, 0.01, two Richardson steps;
  universality n = 6: every term of a block with a summed band μ split into one column per summed band (μ ranked by
               energy), least squares, deviation from the tied coefficients;
  symmetry     every named term with its images: real by construction; i, j antisymmetry and h, k symmetry per term;
  heldout      PHU_E1-E9, once, after the result is frozen and committed (as pointwise).
"""
import json
import sys
from common5 import HERE, RESULTS, models as models5, read
import frozen5
import correction as cr


def setup(target):
    """Select the frozen formula, the labels and the result; returns (e_validate module, result)."""
    frozen5.use('correction')
    import e_validate as ev
    import named_result as nr
    ev.HERE = HERE
    ev.models = lambda which=None, *a, **k: models5('heldout_5') if which == 'heldout_4b' else models5()
    if target == 'correction':
        ev.pair_coefficients = lambda ctx, a, b, order=2: cr.pair_coefficients(ctx, a, b, 'difference', order)
        ev.literal_summand = lambda model, k, q, a, b: (cr.literal_summand(model, k, q, a, b, 'conserved')
                                                       - cr.literal_summand(model, k, q, a, b, 'midpoint'))
        result = nr.load(RESULTS/'translate_3D_n6.json', 6)
    else:
        import h2_combine
        ev.pair_coefficients = lambda ctx, a, b, order=2: cr.pair_coefficients(ctx, a, b, 'conserved', order)
        ev.literal_summand = lambda model, k, q, a, b: cr.literal_summand(model, k, q, a, b, 'conserved')
        result = h2_combine.load_complete()
    return ev, result


def main(mode, target):
    ev, result = setup(target)
    names = dict(pointwise='e_pointwise.json', finiteq='e_finiteq.json', universality='e_universality.json',
                 symmetry='e_symmetry.json', heldout='e_heldout.json')
    run = dict(pointwise=lambda: ev.run_pointwise(result), finiteq=lambda: ev.run_finiteq(result),
               universality=lambda: ev.run_universality(result), symmetry=lambda: ev.run_symmetry(result),
               heldout=lambda: ev.run_pointwise(result, heldout=True))[mode]
    run()
    src = RESULTS/names[mode]
    dst = RESULTS/f'g_{mode}_{target}.json'
    data = read(src)
    data = dict(target=target, mode=mode, result=data)
    dst.write_text(json.dumps(data, indent=1, ensure_ascii=False))
    src.unlink()


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
