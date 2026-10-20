"""Generic continuous coefficient functions, target transforms and support guards."""
import json
from pathlib import Path
import numpy as np
from qgeom.validation.coverage import CoverageGuard, CoverageError
from qgeom.validation.metrics import continuous_metrics
from qgeom.discovery.coefficient_table import SmoothCoefficientTableModel
from qgeom.discovery.coordinate_charts import AffineMonotoneChart








class ContinuousCoefficientFunction:
    def __init__(self,specification):
        self.specification=specification
        self.chart=AffineMonotoneChart.from_dict(specification['coordinate_chart']) if specification.get('coordinate_chart') else None
        if not specification['dependency']:
            if not np.isfinite(specification['constant_value']): raise ValueError('Nonfinite constant coefficient')
            self.guard=None;self.model=None
            return
        self.guard=CoverageGuard.from_dict(specification['coverage'])
        s=specification['spline']
        self.model=SmoothCoefficientTableModel(self.guard.dependency,[specification['name']],self.guard.domains,
            energy_scale=self.guard.scale,degree=s['degree'],n_basis=s['counts'],coordinate_warp=self.guard.warp)
        if any(not np.array_equal(k,saved) for k,saved in zip(self.model.knots,s['knots'])): raise ValueError('Frozen knots changed')
        self.model.theta=np.asarray(specification['theta'])[:,None]

    def predict(self,spectral):
        if self.guard is None:
            size=len(np.broadcast_arrays(*[np.atleast_1d(v) for v in spectral.values()])[0]) if spectral else 1
            return np.full(size,self.specification['constant_value'])
        if self.chart is not None: spectral=self.chart.forward(spectral)
        self.guard.coordinates(spectral)
        result=self.model.predict({n:np.atleast_1d(spectral[n]) for n in self.guard.dependency})[:,0]
        if self.specification['transform'] in ('LOG_POSITIVE','LOG_FIXED_SIGN'):
            with np.errstate(over='ignore',under='ignore',invalid='ignore'):
                result=self.specification.get('fixed_sign',1.)*np.exp(self.specification['log_scale']+result)
        return result

    def to_dict(self): return self.specification

    def save(self,path):
        from qgeom.results.serialization import save_record
        save_record(path,'smooth_coefficient',self.to_dict())

    @classmethod
    def load(cls,path):
        from qgeom.results.serialization import load_record
        return cls(load_record(path,'smooth_coefficient'))

    @classmethod
    def fit(cls,coordinates,values,dependency,config,validation,name='coefficient',target_transforms=('IDENTITY','LOG_POSITIVE')):
        result=fit_coefficient_function(coordinates,values,dependency,target_transforms,config,validation,name)
        # The full rejected path is retained in the error object.
        if result['specification'] is None: raise CoefficientFitError(result)
        function=cls(result['specification']);function.fit_diagnostics=result
        return function


class CoefficientFitError(ValueError):
    def __init__(self,result):
        super().__init__('No coefficient function passed the fixed validation gates')
        self.result=result


SmoothCoefficientFunction=ContinuousCoefficientFunction


def rerank_coefficient_candidates(result,validation_evaluator,selection_key,kkt_tolerance=1e-10):
    """Rerank an existing fitted pool without fitting or using coefficient q95 gates.

    The caller supplies a frozen validation-only evaluator of a serialized
    coefficient specification. Legacy fit results and their selections are not
    mutated. Every evaluable candidate, including numerical rejects, is retained.
    """
    rows=[]
    for original in result['candidates']:
        row=dict(original)
        if row.get('parameter_index') is None:
            row.update(response_acceptable=False,response_validation=None)
        else:
            row['response_validation']=validation_evaluator(result['parameters'][row['parameter_index']])
            row['kkt_passed']=bool(np.isfinite(row['kkt_normalized']) and row['kkt_normalized']<kkt_tolerance)
            row['response_acceptable']=bool(row['eligible'] and row['kkt_passed'] and row['response_validation']['acceptable'])
        rows.append(row)
    passed=[r for r in rows if r['response_acceptable']]
    selected=min(passed,key=selection_key) if passed else None
    return dict(candidates=rows,parameters=result['parameters'],selected=selected,
                specification=result['parameters'][selected['parameter_index']] if selected else None)


class ContinuousCoefficientModel:
    def __init__(self,spectral_names,coefficient_names,components):
        self.spectral_names=list(spectral_names); self.coefficient_names=list(coefficient_names); self.components=components
        if set(components)!=set(coefficient_names): raise ValueError('Incomplete coefficient model')
        self.functions={n:ContinuousCoefficientFunction(components[n]) for n in self.coefficient_names}
    def coefficient(self,name,**spectral):
        if set(spectral)-set(self.spectral_names): raise ValueError('Unknown raw coordinate')
        return self.functions[name].predict(spectral)
    def predict(self,spectral): return np.column_stack([self.coefficient(n,**spectral) for n in self.coefficient_names])
    def to_dict(self): return dict(spectral_names=self.spectral_names,coefficient_names=self.coefficient_names,components=self.components)
    def save(self,path): Path(path).write_text(json.dumps(self.to_dict(),indent=2,allow_nan=False)+'\n',encoding='utf-8')
    @classmethod
    def load(cls,path): return cls(**json.loads(Path(path).read_text(encoding='utf-8')))


def fit_coefficient_function(raw_coordinates,measured_coefficients,dependency,target_transforms,spline_config,validation,
                             name='coefficient',constraints=()):
    """Fit a fixed path and select only on continuous validation metrics."""
    c=np.asarray(measured_coefficients,dtype=float); vc=np.asarray(validation['coefficients'],dtype=float)
    if c.ndim!=1 or not np.isfinite(c).all(): raise ValueError('Invalid training coefficients')
    raw_deps=list(dependency);deps=list(dependency); domain=[spline_config['domains'][n] for n in deps]
    if not deps:
        return _fit_constant(c,vc,target_transforms,spline_config,name)
    chart=AffineMonotoneChart.from_dict(spline_config['coordinate_chart']) if spline_config.get('coordinate_chart') else None
    fit_coordinates=raw_coordinates;val_coordinates=validation['spectral']
    if chart is not None:
        if raw_deps!=chart.raw_names or spline_config.get('coordinate_warp')!='identity':
            raise ValueError('Chart requires matching raw dependencies and identity spline warp')
        fit_coordinates=chart.forward(raw_coordinates);val_coordinates=chart.forward(validation['spectral'])
        deps=chart.output_names;domain=chart.image_domains().tolist()
    train=np.column_stack([fit_coordinates[n] for n in deps])
    guard=CoverageGuard(deps,domain,train,spline_config['warp_scale'],constraints,warp=spline_config.get('coordinate_warp','asinh'),
                        support_policy='declared_domain' if chart else 'observed_box')
    guard.coordinates(fit_coordinates); guard.coordinates(val_coordinates)
    train_rms=float(np.sqrt(np.mean(c*c))); records=[]; parameter_sets=[]
    for transform in target_transforms:
        if transform not in ('IDENTITY','LOG_POSITIVE','LOG_FIXED_SIGN'): raise ValueError('Unknown target transform')
        floor=float(spline_config.get('log_noise_floor',0.))
        if not np.isfinite(floor) or floor<0: raise ValueError('Invalid training noise floor')
        signed=transform=='LOG_FIXED_SIGN';logged=transform in ('LOG_POSITIVE','LOG_FIXED_SIGN')
        sign=float(np.sign(c[0])) if signed else 1.
        if (transform=='LOG_POSITIVE' and not np.all(c>0)) or (signed and not (np.all(np.abs(c)>floor) and np.all(sign*c>0))):
            records.append(dict(coefficient=name,transform=transform,lambda_s=None,eligible=False,acceptable=False,
                                exclusion_reason='nonpositive_training_coefficient' if not signed else 'training_sign_or_noise_floor',finite=True,log_noise_floor=floor))
            continue
        log_scale=float(np.mean(np.log(np.abs(c)))) if logged else 0.
        target=np.log(np.abs(c))-log_scale if logged else c
        # Validation targets do not set a transform parameter or training normalization.
        transformed_validation=np.log(np.abs(vc))-log_scale if logged and np.all(sign*vc>0) else vc
        model=SmoothCoefficientTableModel(deps,[name],domain,energy_scale=spline_config['warp_scale'],
            degree=spline_config['degree'],n_basis=spline_config['counts'],coordinate_warp=guard.warp)
        fit=model.fit({n:fit_coordinates[n] for n in deps},target[:,None],
            dict(spectral={n:val_coordinates[n] for n in deps},coefficients=transformed_validation[:,None]),spline_config['lambda_s'])
        for index,lam in enumerate(spline_config['lambda_s']):
            theta=fit['candidates'][index,:,0]
            spec=dict(name=name,dependency=raw_deps,transform=transform,lambda_s=lam,log_scale=log_scale,
                geometric_mean_scale=float(np.exp(log_scale)) if logged else None,fixed_sign=sign,log_noise_floor=floor,
                coordinate_chart=chart.to_dict() if chart else None,
                physical_training_rms=train_rms,transformed_training_rms=float(model.train_rms[0]),theta=theta.tolist(),
                coverage=guard.to_dict(),nearest_training_support=guard.nearest(val_coordinates),
                spline=dict(degree=spline_config['degree'],counts=spline_config['counts'],knots=[k.tolist() for k in model.knots]))
            function=ContinuousCoefficientFunction(spec); prediction=function.predict(validation['spectral'])
            metrics=continuous_metrics(prediction,vc,train_rms,spline_config['tau'])
            solver=fit['path'][index]
            numerical=metrics['finite'] and solver['retained_condition']<=spline_config['max_condition']
            if logged: numerical=numerical and bool(np.all(sign*prediction>0)) and bool(np.all(sign*vc>0)) and metrics['sign_violations']==0
            accepted=numerical and metrics['relative_l2']<spline_config['validation_relative_max'] and metrics['pointwise_q95']<spline_config['validation_q95_max']
            record=dict(coefficient=name,transform=transform,lambda_s=lam,**metrics,retained_condition=solver['retained_condition'],
                kkt_normalized=solver['kkt_normalized'],rank=solver['rank'],parameter_count=solver['design_columns'],
                eligible=bool(numerical),acceptable=bool(accepted),
                exclusion_reason=None if numerical else 'nonfinite_condition_or_log_sign',parameter_index=len(parameter_sets))
            records.append(record); parameter_sets.append(spec)
    accepted=[r for r in records if r['acceptable']]
    selected=min(accepted,key=lambda r:(r['pointwise_q95'],r['relative_l2'],-r['lambda_s'],r['transform']!='IDENTITY')) if accepted else None
    spec=parameter_sets[selected['parameter_index']] if selected else None
    return dict(candidates=records,selected=selected,specification=spec,parameters=parameter_sets)


def _fit_constant(values,validation,transforms,config,name):
    """Coordinate-free branch selected by the same explicit dependency search."""
    if not len(values) or validation.ndim!=1 or not len(validation) or not np.isfinite(validation).all():
        raise ValueError('Require nonempty finite constant training/validation targets')
    rms=float(np.sqrt(np.mean(values**2)));records=[];parameters=[]
    for transform in transforms:
        if transform not in ('IDENTITY','LOG_POSITIVE','LOG_FIXED_SIGN'): raise ValueError('Unknown target transform')
        signed=transform=='LOG_FIXED_SIGN';logged=transform in ('LOG_POSITIVE','LOG_FIXED_SIGN')
        sign=float(np.sign(values[0])) if signed else 1.
        floor=float(config.get('log_noise_floor',0.))
        if (transform=='LOG_POSITIVE' and not np.all(values>0)) or (signed and not (np.all(np.abs(values)>floor) and np.all(sign*values>0))):
            records.append(dict(coefficient=name,transform=transform,eligible=False,acceptable=False,
                                exclusion_reason='training_sign_or_noise_floor' if signed else 'nonpositive_training_coefficient'))
            continue
        transformed=np.log(np.abs(values)) if logged else values
        mean=float(np.mean(transformed));constant=sign*float(np.exp(mean)) if logged else mean
        metrics=continuous_metrics(np.full(len(validation),constant),validation,rms,config['tau'])
        acceptable=metrics['finite'] and metrics['relative_l2']<config['validation_relative_max'] and metrics['pointwise_q95']<config['validation_q95_max']
        if logged: acceptable=acceptable and metrics['sign_violations']==0 and sign*constant>0 and np.all(sign*validation>0)
        record=dict(coefficient=name,transform=transform,lambda_s=0.,**metrics,retained_condition=1.,rank=1,parameter_count=1,
                    kkt_normalized=float(abs(np.mean(mean-transformed))/max(1.,abs(mean))),eligible=metrics['finite'],
                    acceptable=bool(acceptable),exclusion_reason=None,parameter_index=len(parameters))
        records.append(record)
        parameters.append(dict(name=name,dependency=[],transform=transform,constant_value=constant,physical_training_rms=rms,
                               fixed_sign=sign,log_noise_floor=floor,geometric_mean_scale=float(np.exp(mean)) if logged else None))
    eligible=[r for r in records if r['acceptable']]
    selected=min(eligible,key=lambda r:(r['pointwise_q95'],r['relative_l2'],r['transform']!='IDENTITY')) if eligible else None
    return dict(candidates=records,selected=selected,specification=parameters[selected['parameter_index']] if selected else None,parameters=parameters)
