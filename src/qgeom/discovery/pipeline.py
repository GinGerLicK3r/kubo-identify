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
    """Aligned pointwise arrays; each row has one group and one split role."""
    raw_labels: np.ndarray
    structure_matrix: np.ndarray
    spectral_coordinates: dict
    group_ids: list
    split_ids: list
    provenance: dict

    def __post_init__(self):
        self.raw_labels = np.asarray(self.raw_labels)
        self.structure_matrix = np.asarray(self.structure_matrix)
        if self.raw_labels.ndim != 1 or not self.raw_labels.size:
            raise ValueError('Labels must be a nonempty one-dimensional array')
        rows = len(self.raw_labels)
        if self.structure_matrix.ndim != 2 or self.structure_matrix.shape[0] != rows or not self.structure_matrix.shape[1]:
            raise ValueError('Structures must have shape (label rows, channels)')
        if not np.isfinite(self.raw_labels).all() or not np.isfinite(self.structure_matrix).all():
            raise ValueError('Labels and structures must be finite')
        if len(self.group_ids) != rows or len(self.split_ids) != rows:
            raise ValueError('Each label needs a group and split ID')
        self.spectral_coordinates = {name: np.asarray(value) for name, value in self.spectral_coordinates.items()}
        if not self.spectral_coordinates or any(value.shape != (rows,) or not np.isfinite(value).all()
                                                for value in self.spectral_coordinates.values()):
            raise ValueError('Each spectral coordinate must be a finite array matching the label rows')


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
    """Fit each supplied channel on TRAIN; select on validation, never final targets."""
    if not coefficients:
        raise ValueError('At least one coefficient column is required')
    names=set(coefficients)
    if names-set(dependencies) or names-set(configs):
        raise ValueError('Each coefficient needs dependencies and a learner configuration')
    rows=len(next(iter(coefficients.values())))
    if any(np.asarray(v).shape != (rows,) for v in (*coefficients.values(), *coordinates.values())):
        raise ValueError('Coefficient and coordinate columns must have the same one-dimensional shape')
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
