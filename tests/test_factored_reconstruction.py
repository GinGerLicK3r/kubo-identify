"""Synthetic factor-solver controls, independent of measured coefficients."""
import json
import numpy as np
from qgeom.discovery.spectral_factors import compile_spectral_factors
from qgeom.discovery.factored_reconstruction import (fit_factored,predict_factored,raw_expression,
    factor_screen,FactoredSolveRejected,basis,denominator)
from test_spectral_ir import toy_graph,toy_certificate


def recovery(ctx):
    arrays=np.load(ctx['work']/'synthetic_functions.npz',allow_pickle=False)
    train={n:arrays['train'][:,j] for j,n in enumerate(('u','v'))}
    dev={n:arrays['evaluation'][:,j] for j,n in enumerate(('u','v'))}
    domain=dict(bounds=dict(u=[-.8,.8],v=[1.5,2.5]))
    examples=[(toy_graph(4),toy_certificate(),[5,0],1,'repeated_positive'),
              (toy_graph(),toy_certificate([2]),[0,0,2],2,'excluded_gap')]
    models=[];records=[]
    for graph,cert,exponents,p,name in examples:
        metadata=compile_spectral_factors(graph,cert)
        model=fit_factored(train,arrays[name+'_train'],metadata['factors'],exponents,p,domain=domain)
        ctx['save']('synthetic/'+name+'.json',model)
        pred=predict_factored(model,dev);truth=arrays[name+'_evaluation']
        relative=float(np.linalg.norm(pred-truth)/np.linalg.norm(truth))
        records.append(dict(name=name,relative_l2=relative,poles=factor_screen(model,dev),parameters=model['diagnostics']))
        ctx['save']('synthetic/recovery_progress.json',records)
        assert relative<=1e-10 and records[-1]['poles']['passed']
        models.append((model,train,dev,arrays[name+'_train']))
    ctx['models']=models
    return dict(controls=records,expanded_repeated_denominator_degree=10,renamed_variables=['u','v'])


def weighting(ctx):
    records=[]
    for model,train,dev,y in ctx['models']:
        prediction=predict_factored(model,train);rms=np.sqrt(np.mean(y*y))
        direct=float(np.sum((prediction-y)**2/np.maximum(np.abs(y),1e-6*rms)**2))
        assert abs(direct-model['weighted_objective'])<=1e-12*max(1.,direct)
        restored=np.asarray(model['scaled_solution'])/model['column_rms']*rms
        assert np.array_equal(restored,np.asarray(model['numerator_coefficients']))
        # Round-trip denominator normalization into the physical numerator.
        x=np.column_stack(list(train.values()))
        unnormalized=(basis(x,model['center'],model['scale'],model['p'])@(restored*model['denominator_normalization']))/denominator(model['factors'],model['exponents'],train)
        assert np.linalg.norm(unnormalized-prediction)/np.linalg.norm(prediction)<=1e-12
        # Compare with an independently assembled weighted least-squares design.
        z=basis(x,model['center'],model['scale'],model['p'])/(denominator(model['factors'],model['exponents'],train)/model['denominator_normalization'])[:,None]
        floor=np.maximum(np.abs(y),1e-6*rms)
        direct_theta=np.linalg.lstsq(z/floor[:,None],y/floor,rcond=1e-12)[0]
        assert np.linalg.norm(z@direct_theta-prediction)/np.linalg.norm(prediction)<=1e-10
        records.append(dict(recorded_objective=model['weighted_objective'],direct_objective=direct,full_rank=model['diagnostics']['rank']==model['diagnostics']['parameter_count']))
    model,train,_,y=ctx['models'][0]
    dependent=dict(u=train['u'],v=train['u'])
    try:fit_factored(dependent,y,model['factors'],model['exponents'],2,domain={})
    except FactoredSolveRejected as exc:
        assert exc.diagnostics['rank']<exc.diagnostics['parameter_count']
        rejection=exc.diagnostics
    else:raise AssertionError('Rank deficient columns silently accepted')
    return dict(objectives=records,rank_rejection=rejection)


def serialization(ctx):
    records=[]
    for model,train,dev,y in ctx['models']:
        saved=json.loads(json.dumps(model));p=predict_factored(model,dev);q=predict_factored(saved,dev)
        error=float(np.linalg.norm(p-q)/np.linalg.norm(p))
        expression=raw_expression(model);raw=expression.evaluate(dev)
        conversion=float(np.linalg.norm(raw-p)/np.linalg.norm(p))
        records.append(dict(serialization_relative=error,raw_expression_relative=conversion,expression=expression.to_spec()))
        ctx['save']('synthetic/serialization_progress.json',records)
        assert error<=1e-12 and conversion<=1e-10
    return dict(checks=records)
