"""Phase 4b Task G check: the reduced n = 2 canonical form (g_reduced_3D_n2.json, single-state forms of ν) against the exact
labels, pointwise (e_validate.compare_model), on PHU_T1-T4 (2D) and the two 3D two-band models; and 2D vs 3D reduced forms.

python g_check_n2.py -> results/g_check_n2.json
"""
import numpy as np
from common4b import HERE, read, write, log
import common as c4
import named_result as nr
import e_validate as ev
import g_reductions as gr

ev.SIZES.update({2: (1,)})


def main():
    rng = np.random.default_rng(20261320)
    red = nr.load(HERE/'results'/'g_reduced_3D_n2.json', 2)
    out = {}
    for p in list(c4.models('two_band').values())+gr.n2_3d():
        out[p['case_id']] = ev.compare_model(p, red, rng)
        log(f"reduced n = 2 form on {p['case_id']}: pair-resolved {out[p['case_id']]['pair_resolved_worst_over_max']:.1e}")
    t = lambda f: sorted((b['block'], x['fraction'], x['column']) for b in read(HERE/'results'/f)['blocks'] for x in b.get('terms', []))
    out['2D_and_3D_reduced_forms_identical'] = t('g_reduced_2D_n2.json') == t('g_reduced_3D_n2.json')
    log(f"2D and 3D reduced n = 2 forms identical: {out['2D_and_3D_reduced_forms_identical']}")
    write(HERE/'results'/'g_check_n2.json', out)


if __name__ == '__main__':
    main()
