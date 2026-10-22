"""Check the closed form of the q^0 coefficient of K^VV_A (derived in phu_phase2.md, section 6).

python check_q0_closed_form.py   (from this folder; writes results/q0_closed_form.json)

K^{VV,(0)}_A = 1/2 (d_xDelta Omega_xy + Delta d_xOmega_xy)/v^V_x - 1/2 Delta Omega_xy d_xv^V_x/(v^V_x)^2,
from the identified a_1 = 1/2 Delta v^V_x Omega_xy and a_2 = 1/4 d_x(Delta v^V_x Omega_xy), compared with the
exact Laurent coefficient (intraband_kernel.kernel_laurent_series) where |v^V_x| > 5% of its median, N = 48,
on PHU_Z1-Z6 and H1, H2.
"""
import numpy as np
from common import grid, read, write, make_model, HERE, ROOT
import qgeom.observables.intraband_kernel as ik
from qgeom.geometry.projector_jets import model_jets, projector_jets, energy_jets, multi_indices
from qgeom.geometry.hermitian_forms import hermitian_form

out = {}
for p in read(HERE/'heldout.json')['models']+read(ROOT/'configs/Q1_2B_T005.json')['models'][:2]:
    model, k = make_model(p), grid(48).reshape(-1, 2)
    jets = model_jets(model, k, {}, multi_indices(2, 3))
    e, u = np.linalg.eigh(jets[()])
    pj = projector_jets(e, u, jets, 0, multi_indices(2, 2))
    ev, ec = energy_jets(e, u, jets, 0, multi_indices(2, 2)), energy_jets(e, u, jets, 1, multi_indices(2, 2))
    delta = {key: ec[key]-ev[key] for key in ec}
    om, dom = hermitian_form('Omega', pj, 'xy'), hermitian_form('Omega', pj, 'xy', 'x')
    v, dv = ev[(0,)], ev[(0, 0)]
    closed = 0.5*(delta[(0,)]*om+delta[()]*dom)/v-0.5*delta[()]*om*dv/v**2
    exact = ik.kernel_laurent_series(model, k, (1, 0), max_power=0)['A'][0]
    mask = np.abs(v) > 0.05*np.median(np.abs(v))
    out[p['case_id']] = float(np.linalg.norm((closed-exact)[mask])/np.linalg.norm(exact[mask]))
    print(p['case_id'], f"{out[p['case_id']]:.1e}")
write(HERE/'results'/'q0_closed_form.json', out)
