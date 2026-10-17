"""Two spectra and eight local jets, solely for API smoke verification."""
import numpy as np
from qgeom.core.model import MatrixJetModel,ModelMetadata,PointState
from qgeom.discovery.pipeline import build_discovery_dataset
from qgeom.discovery.tomography import tomograph_coefficients
from .observable import observable
from .structures import grammar
from .tomography_design import local_jets


def smoke():
    templates=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[1,1,1,0],
               [1,0,0,1],[0,1,1,0],[1,1,0,0],[1,-1,1,1]]
    points=np.array([[.4,-.8],[.6,-.7]])
    h,v=local_jets(points,templates)
    model=MatrixJetModel(h.reshape(-1,2,2),(v.reshape(-1,2,2),),ModelMetadata(1,((0,16),),band_count=2))
    states=[PointState(np.arange(8*i,8*(i+1))[:,None],{},f'jet_{i}','train',
                       dict(xi_plus=p[0],xi_minus=p[1])) for i,p in enumerate(points)]
    data=build_discovery_dataset(model,observable(),grammar(),states,{})
    result=tomograph_coefficients(data.raw_labels.reshape(2,8),data.structure_matrix.reshape(2,8,3),
        dict(xi_plus=points[:,0],xi_minus=points[:,1]),['jet_0','jet_1'],
        dict(subsets=[[0,1,2,3],[4,5,6,7]],max_condition=30,max_residual=1e-10,max_subset_discrepancy=1e-8))
    return data,result
