"""Explicit finite candidate list, tomography, dependency selection and splines."""
import numpy as np
from qgeom.discovery.tomography import tomograph_coefficients
from qgeom.discovery.dependency import select_dependencies
from qgeom.discovery.pipeline import fit_smooth_coefficients
from qgeom.results.formula import FormulaResult
from qgeom.validation.provenance import content_hash


def run():
    # Training includes support boundaries; validation is strictly interlaced.
    train=np.linspace(-1,1,9);validation=(train[:-1]+train[1:])/2
    a,b=np.meshgrid(train,train,indexing='ij');c,d=np.meshgrid(validation,validation,indexing='ij')
    coords=dict(x=np.r_[a.ravel(),c.ravel()],y=np.r_[b.ravel(),d.ravel()])
    values=2+.3*np.arcsinh(coords['x']/.18)
    design=np.broadcast_to(np.array([1.,2.,3.,4.])[None,:,None],(len(values),4,1)).copy()
    raw=design[...,0]*values[:,None]
    tomography=tomograph_coefficients(raw,design,coords,list(range(len(values))),
        dict(subsets=[[0,1],[2,3]],max_condition=30,max_residual=1e-10,max_subset_discrepancy=1e-8))
    measured={'amplitude':tomography.coefficients[:,0]}
    splits=dict(train=list(range(81)),validation=list(range(81,len(values))),final=[])
    config=dict(coefficient_names=['amplitude'],spectral_names=['x','y'],class_names=['constant','x','y','xy'],max_candidates=4,
        basis=dict(univariate_n_basis=6,full_2d_n_basis=[6,6],degree=3),domains=dict(x=[-1,1],y=[-1,1]),
        warp=dict(scale=.18),lambda_s=[0],max_retained_condition=1e5,solver=dict(tolerance=1e-10),
        near_zero_absolute_rms_max=1e-8,validation_relative_l2_max=1e-8)
    dependencies=select_dependencies(coords,measured,[(),('x',),('y',),('x','y')],splits,config)
    if dependencies.model is None: raise RuntimeError(dependencies.diagnostics)
    learner=dict(domains=dict(x=[-1,1],y=[-1,1]),warp_scale=.18,degree=3,counts=[6],lambda_s=[0],tau=1e-6,
                 max_condition=1e5,validation_relative_max=1e-8,validation_q95_max=1e-8)
    fit=fit_smooth_coefficients(coords,measured,dependencies.dependencies,splits,{'amplitude':learner})
    if fit['model'] is None: raise RuntimeError(fit['diagnostics'])
    provenance=dict(model_config_hash=content_hash({'fixture':'synthetic_linear_warped','config':config}),
        observable_definition={'definition':'G times synthetic amplitude; not physical evidence'},observable_hash=content_hash(raw),
        structure_list=['synthetic_channel'],structure_hash=content_hash(['synthetic_channel']),
        spectral_coordinates=coords,split_ids=splits,tomography_hash=content_hash(tomography.to_dict()),
        dependency_selection=dependencies.to_dict(),learner_config=learner,final_test_exposure=[])
    formula=FormulaResult(['synthetic_channel'],fit['model'],dependencies.dependencies,
        {'amplitude':fit['diagnostics']['amplitude']['selected']},provenance)
    return tomography,dependencies,formula,coords,measured


if __name__=='__main__':
    _,dependencies,result,_,_=run()
    print({'dependencies':dependencies.dependencies,'status':result.status,'validation':result.validation_metrics,
           'claim':'synthetic software demonstration only'})
