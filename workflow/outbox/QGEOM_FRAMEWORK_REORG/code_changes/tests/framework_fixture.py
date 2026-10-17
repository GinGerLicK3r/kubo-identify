"""Tiny preservation fixture using original public entry points, not research grids."""
import json
import os
from pathlib import Path
import numpy as np
from qgeom import q1_kernel, q1_geometry, q1_discovery_model, q1_discovery_geometry
from qgeom import mits_dc_tomography_run as jets
from qgeom import geometry, kubo, tomography
from qgeom.physics import periodic_grid
from qgeom.quadrature import EnergyQuadrature


def snapshot():
    x,y=periodic_grid(8)
    config=json.loads(Path('configs/Q1_2B_T005.json').read_text())
    # The first prescribed training family; never reserved final families.
    p=config['models'][0]
    base=q1_discovery_model.matrices(x,y,p)
    base['energies'],base['vectors']=np.linalg.eigh(base['H'])
    label=q1_kernel.direct_derivative(base)['Y_K']
    g=q1_geometry.evaluate(base['vectors'],2*np.pi/8)
    g=q1_discovery_geometry.add_dy(g,2*np.pi/8,p['case_id'])
    sums=q1_kernel.spectral_sums(base)
    features=q1_discovery_geometry.features(g,np.diff(base['energies'],axis=-1)[...,0],sums['Sx'].real,sums['Sy'].real,p['case_id'])
    cfg=json.loads(Path('configs/MITS_DC_T003R.json').read_text())
    h,v=jets.local_jets(np.array([[.4,-.8],[.6,-.7]]),cfg['jet_templates'])
    structures=jets.local_structures(h,v)
    nodes,weights=EnergyQuadrature(64).nodes_weights()
    labels,qa=kubo.symmetric_dc_integrand(h,v,nodes,weights,.15,0.,.18)
    coeff=tomography.coefficient_tomography(structures,labels.real,cfg['jet_subsets'])
    return dict(q1_label_real=label.real.tolist(),q1_label_imag=label.imag.tolist(),
                q1_features=features.real.tolist(),dc_labels=labels.real.tolist(),
                dc_structures=structures.tolist(),dc_coefficients=coeff['coefficients'].tolist())


if __name__=='__main__':
    output=Path(os.environ['QGEOM_REORG_OUTPUT'])/'golden.json'
    output.write_text(json.dumps(snapshot(),indent=2)+'\n')
    print('Tiny baseline fixture saved:',output)
