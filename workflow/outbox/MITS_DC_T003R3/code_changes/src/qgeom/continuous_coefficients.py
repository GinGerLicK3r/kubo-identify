"""Generic continuous coefficient functions, target transforms and support guards."""
import json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from .coefficient_table import SmoothCoefficientTableModel


class CoverageError(ValueError): pass


class CoverageGuard:
    def __init__(self,dependency,domains,training,scale=.18,constraints=()):
        self.dependency=list(dependency); self.domains=np.asarray(domains,dtype=float)
        self.training=np.asarray(training,dtype=float); self.scale=float(scale); self.constraints=list(constraints)
        if self.training.ndim!=2 or self.training.shape[1]!=len(dependency) or not np.isfinite(self.training).all():
            raise ValueError('Invalid training support')
        self.minimum=self.training.min(axis=0); self.maximum=self.training.max(axis=0)

    def coordinates(self,spectral):
        if set(self.dependency)-set(spectral): raise CoverageError('Required raw coordinate missing')
        x=np.column_stack([np.atleast_1d(spectral[n]) for n in self.dependency]).astype(float)
        if not len(x) or not np.isfinite(x).all(): raise CoverageError('Nonfinite/empty raw coordinates')
        if np.any(x<self.domains[:,0]) or np.any(x>self.domains[:,1]): raise CoverageError('Outside fixed raw domain')
        if np.any(x<self.minimum) or np.any(x>self.maximum): raise CoverageError('Outside actual training min/max')
        for constraint in self.constraints:
            weights=np.array([constraint['weights'].get(n,0.) for n in self.dependency])
            if np.any(x@weights<=constraint['lower_exclusive']): raise CoverageError('Outside admissible linear domain')
        return x

    def nearest(self,spectral):
        x=self.coordinates(spectral); bounds=np.arcsinh(self.domains/self.scale)
        normalize=lambda a:(np.arcsinh(a/self.scale)-bounds[:,0])/(bounds[:,1]-bounds[:,0])
        distances=cKDTree(normalize(self.training)).query(normalize(x),workers=1)[0]
        return dict(rows=len(x),median=float(np.median(distances)),q95=float(np.quantile(distances,.95,method='linear')),
                    maximum=float(np.max(distances)),units='normalized_warped_Euclidean',threshold=None)

    def to_dict(self):
        return dict(dependency=self.dependency,domains=self.domains.tolist(),training=self.training.tolist(),scale=self.scale,
                    constraints=self.constraints,actual_train_minimum=self.minimum.tolist(),actual_train_maximum=self.maximum.tolist())

    @classmethod
    def from_dict(cls,value):
        obj=cls(**{n:value[n] for n in ('dependency','domains','training','scale','constraints')})
        if not np.array_equal(obj.minimum,value['actual_train_minimum']) or not np.array_equal(obj.maximum,value['actual_train_maximum']):
            raise ValueError('Frozen support mismatch')
        return obj


def continuous_metrics(prediction,target,train_rms,tau=1e-6):
    p=np.asarray(prediction,dtype=float); c=np.asarray(target,dtype=float)
    if p.shape!=c.shape or p.ndim!=1 or not np.isfinite(c).all(): raise ValueError('Invalid coefficient metric arrays')
    finite=bool(np.isfinite(p).all())
    if not finite:
        return dict(finite=False,relative_l2=None,absolute_rms=None,pointwise_median=None,pointwise_q95=None,
                    pointwise_max=None,sign_violations=None,train_rms=float(train_rms),tau=tau)
    delta=np.abs(p-c); floor=tau*max(train_rms,1e-30)
    relative=delta/np.maximum(np.abs(c),floor)
    return dict(finite=True,relative_l2=float(np.linalg.norm(delta)/max(np.linalg.norm(c),1e-30)),
        absolute_rms=float(np.sqrt(np.mean(delta**2))),pointwise_median=float(np.median(relative)),
        pointwise_q95=float(np.quantile(relative,.95,method='linear')),pointwise_max=float(np.max(relative)),
        sign_violations=int(np.sum(((c>0)&(p<=0))|((c<0)&(p>=0)))),train_rms=float(train_rms),tau=tau)


class ContinuousCoefficientFunction:
    def __init__(self,specification):
        self.specification=specification; self.guard=CoverageGuard.from_dict(specification['coverage'])
        s=specification['spline']
        self.model=SmoothCoefficientTableModel(self.guard.dependency,[specification['name']],self.guard.domains,
            energy_scale=self.guard.scale,degree=s['degree'],n_basis=s['counts'])
        if any(not np.array_equal(k,saved) for k,saved in zip(self.model.knots,s['knots'])): raise ValueError('Frozen knots changed')
        self.model.theta=np.asarray(specification['theta'])[:,None]

    def predict(self,spectral):
        self.guard.coordinates(spectral)
        result=self.model.predict({n:np.atleast_1d(spectral[n]) for n in self.guard.dependency})[:,0]
        if self.specification['transform']=='LOG_POSITIVE':
            with np.errstate(over='ignore',under='ignore',invalid='ignore'): result=np.exp(self.specification['log_scale']+result)
        return result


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
    deps=list(dependency); domain=[spline_config['domains'][n] for n in deps]
    train=np.column_stack([raw_coordinates[n] for n in deps])
    guard=CoverageGuard(deps,domain,train,spline_config['warp_scale'],constraints)
    guard.coordinates(raw_coordinates); guard.coordinates(validation['spectral'])
    train_rms=float(np.sqrt(np.mean(c*c))); records=[]; parameter_sets=[]
    for transform in target_transforms:
        if transform not in ('IDENTITY','LOG_POSITIVE'): raise ValueError('Unknown target transform')
        if transform=='LOG_POSITIVE' and not np.all(c>0):
            records.append(dict(coefficient=name,transform=transform,lambda_s=None,eligible=False,acceptable=False,
                                exclusion_reason='nonpositive_training_coefficient',finite=True))
            continue
        log_scale=float(np.mean(np.log(c))) if transform=='LOG_POSITIVE' else 0.
        target=np.log(c)-log_scale if transform=='LOG_POSITIVE' else c
        # Validation targets do not set a transform parameter or training normalization.
        transformed_validation=np.log(vc)-log_scale if transform=='LOG_POSITIVE' and np.all(vc>0) else vc
        model=SmoothCoefficientTableModel(deps,[name],domain,energy_scale=spline_config['warp_scale'],
            degree=spline_config['degree'],n_basis=spline_config['counts'])
        fit=model.fit({n:raw_coordinates[n] for n in deps},target[:,None],
            dict(spectral={n:validation['spectral'][n] for n in deps},coefficients=transformed_validation[:,None]),spline_config['lambda_s'])
        for index,lam in enumerate(spline_config['lambda_s']):
            theta=fit['candidates'][index,:,0]
            spec=dict(name=name,dependency=deps,transform=transform,lambda_s=lam,log_scale=log_scale,
                geometric_mean_scale=float(np.exp(log_scale)) if transform=='LOG_POSITIVE' else None,
                physical_training_rms=train_rms,transformed_training_rms=float(model.train_rms[0]),theta=theta.tolist(),
                coverage=guard.to_dict(),nearest_training_support=guard.nearest(validation['spectral']),
                spline=dict(degree=spline_config['degree'],counts=spline_config['counts'],knots=[k.tolist() for k in model.knots]))
            function=ContinuousCoefficientFunction(spec); prediction=function.predict(validation['spectral'])
            metrics=continuous_metrics(prediction,vc,train_rms,spline_config['tau'])
            solver=fit['path'][index]
            numerical=metrics['finite'] and solver['retained_condition']<=spline_config['max_condition']
            if transform=='LOG_POSITIVE': numerical=numerical and bool(np.all(prediction>0)) and metrics['sign_violations']==0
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
