"""Explicit orchestration: labels and structures meet only at this layer."""
from dataclasses import dataclass
import numpy as np
from qgeom.core.bands import diagonalize_state
from qgeom.validation.provenance import content_hash,definition_hash,jsonable
from qgeom.validation.splits import validate_split
from qgeom.discovery.smooth_coeff import fit_coefficient_function,ContinuousCoefficientModel
from qgeom.discovery.sparse_baseline import response_error


@dataclass
class DiscoveryDataset:
    raw_labels: np.ndarray
    structure_matrix: np.ndarray
    spectral_coordinates: dict
    group_ids: list
    split_ids: list
    provenance: dict


def build_discovery_dataset(model,observable,grammar,states,config,band_state_builder=diagonalize_state):
    labels=[];features=[];spectra={};groups=[];splits=[]
    if not states: raise ValueError('Empty state list')
    for state in states:
        y=np.asarray(observable.evaluate_pointwise(model,state,config))
        band_state=band_state_builder(model,state,config)
        design=grammar.evaluate(band_state,config)
        if design.shape!=y.shape+(len(grammar.names),) or not np.isfinite(y).all(): raise ValueError('Incompatible raw/structural samples')
        coordinates=state.spectral_coordinates or band_state.context.get('spectral_coordinates',{})
        if not coordinates: raise ValueError('Supply explicit raw spectral coordinates')
        if spectra and set(spectra)!=set(coordinates): raise ValueError('Inconsistent coordinate names')
        labels.append(y.ravel());features.append(design.reshape(-1,len(grammar.names)))
        for name,value in coordinates.items(): spectra.setdefault(name,[]).append(np.broadcast_to(value,y.shape).ravel())
        groups.extend([state.group_id]*y.size);splits.extend([state.split]*y.size)
    definitions=[dict(name=p.name,tensor_signature=list(p.tensor_signature),derivative_order=p.derivative_order,
                      evaluator_hash=definition_hash(getattr(p,'evaluator',p))) for p in grammar.primitives]
    provenance=dict(model_config_hash=content_hash(dict(definition_hash=definition_hash(model),metadata=jsonable(model.metadata),model_parameters=vars(model),
                       states=[dict(k=s.k,params=s.params,group_id=s.group_id,split=s.split) for s in states],config=config)),
        observable_definition=jsonable(observable.tensor_metadata()),observable_hash=definition_hash(observable),
        structure_list=definitions,structure_hash=content_hash(definitions))
    return DiscoveryDataset(np.concatenate(labels),np.concatenate(features),{n:np.concatenate(v) for n,v in spectra.items()},groups,splits,provenance)


def fit_smooth_coefficients(coordinates,coefficients,dependencies,split_ids,configs,target_transforms=('IDENTITY','LOG_POSITIVE')):
    names=list(coefficients);split=validate_split(split_ids,len(coefficients[names[0]]))
    take=lambda indices:{n:np.asarray(v)[indices] for n,v in coordinates.items()}
    components={};diagnostics={}
    for name in names:
        values=np.asarray(coefficients[name])
        record=fit_coefficient_function(take(split['train']),values[split['train']],dependencies[name],target_transforms,configs[name],
            dict(spectral=take(split['validation']),coefficients=values[split['validation']]),name=name)
        diagnostics[name]=record
        if record['specification'] is not None: components[name]=record['specification']
    model=ContinuousCoefficientModel(list(coordinates),names,components) if len(components)==len(names) else None
    return dict(model=model,diagnostics=diagnostics,split_ids=jsonable(split_ids),final_targets_used=False)


def verify_on_new_models(result,model_ids,dataset_factory,freeze,exposure_sink):
    """Persist exposure BEFORE raw evaluation. The factory must evaluate independent labels.

    exposure_sink must save the complete freeze event record durably. Failed
    evaluations stay exposed; neither this function nor a passing metric promotes
    scientific acceptance. No thresholds are inferred here.
    """
    for model_id in model_ids:
        freeze.expose(result,model_id)
        event=dict(model_id=model_id,status='EXPOSURE_STARTED',frozen_model_hash=freeze.model_hash)
        result.provenance['final_test_exposure'].append(event)
        exposure_sink(jsonable(vars(freeze)),event)
        try:
            data=dataset_factory(model_id)
            if data.provenance['structure_hash']!=result.provenance['structure_hash']:
                raise ValueError('Verification structure definition differs from frozen result')
            if data.provenance['observable_hash']!=result.provenance['observable_hash'] or data.provenance['observable_definition']!=result.provenance['observable_definition']:
                raise ValueError('Verification observable differs from frozen result')
            if set(data.split_ids)!={'final'}: raise ValueError('Verification requires explicit final-role samples')
            prediction=result.predict(data.spectral_coordinates,data.structure_matrix)
            result.test_metrics[model_id]=response_error(prediction,data.raw_labels)
            result.test_metrics[model_id]['model_config_hash']=data.provenance['model_config_hash']
            result.test_metrics[model_id]['spectral_coordinates_hash']=content_hash(data.spectral_coordinates)
            event['status']='EXPOSED'
        except Exception:
            event['status']='EXPOSED_FAILED';exposure_sink(jsonable(vars(freeze)),event);raise
        exposure_sink(jsonable(vars(freeze)),event)
    return result
