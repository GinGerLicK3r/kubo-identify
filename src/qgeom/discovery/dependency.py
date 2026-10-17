"""Generic raw-coordinate subset selection around the coefficient-table learner."""
import json
from pathlib import Path
import numpy as np
from dataclasses import dataclass
from qgeom.results.serialization import save_record,load_record
from qgeom.validation.splits import validate_split
from qgeom.validation.provenance import content_hash,jsonable
from qgeom.discovery.coefficient_table import SmoothCoefficientTableModel, coefficient_errors


def eligible(record,max_condition=1e4,kkt_tolerance=1e-10):
    fields=('relative_l2','absolute_rms','kkt_normalized','retained_condition')
    finite=all(record.get(k) is not None and np.isfinite(record[k]) for k in fields)
    if record.get('raw_coordinate_count')==0: return finite
    return finite and record['retained_condition']<=max_condition and record['kkt_normalized']<kkt_tolerance


def invariance_diagnostics(spectral,coefficients,coefficient_names):
    """Within-equal-coordinate dispersion on exposed rows; never a selector."""
    values=np.asarray(coefficients,dtype=float); rows=[]
    for coordinate,x in spectral.items():
        groups=[np.flatnonzero(np.asarray(x)==v) for v in np.unique(x)]
        repeated=[indices for indices in groups if len(indices)>=2]
        for j,name in enumerate(coefficient_names):
            rms=float(np.sqrt(np.mean(values[:,j]**2)))
            dispersion=float(np.sqrt(np.mean([np.var(values[ix,j]) for ix in repeated]))) if repeated else None
            rows.append(dict(coefficient=name,fixed_coordinate=coordinate,repeated_groups=len(repeated),
                max_within_group_range=max((float(np.ptp(values[ix,j])) for ix in repeated),default=None),
                rms_within_group_std=dispersion,global_coefficient_rms=rms,
                normalized_dispersion=dispersion/max(rms,1e-30) if dispersion is not None else None,
                population_std=True,group_weighting='equal',selection_input=False))
    return rows


class DependencyCoefficientModel:
    """Each output freezes its own raw-coordinate tuple and physical-unit spline."""
    def __init__(self,spectral_names,coefficient_names,components):
        self.spectral_names=list(spectral_names); self.coefficient_names=list(coefficient_names)
        self.components=components
        if set(components)!=set(coefficient_names): raise ValueError('Missing coefficient components')
        for comp in components.values():
            if not set(comp['dependency'])<=set(self.spectral_names): raise ValueError('Unknown dependency')

    def coefficient(self,name,**coordinates):
        if set(coordinates)-set(self.spectral_names): raise ValueError('Unknown raw coordinate')
        component=self.components[name]; deps=component['dependency']
        if set(deps)-set(coordinates): raise ValueError('Missing required raw coordinate')
        if not deps:
            size=len(np.atleast_1d(next(iter(coordinates.values())))) if coordinates else 1
            return np.full(size,component['theta'][0])
        cfg=component['spline']
        model=SmoothCoefficientTableModel(deps,[name],cfg['domains'],energy_scale=cfg['warp_scale'],
            degree=cfg['degree'],n_basis=cfg['n_basis'])
        for expected,actual in zip(cfg['knots'],model.knots):
            if not np.array_equal(expected,actual): raise ValueError('Frozen knot mismatch')
        model.theta=np.asarray(component['theta'])[:,None]
        # Only the frozen dependency tuple reaches basis/domain validation.
        return model.predict({n:np.atleast_1d(coordinates[n]) for n in deps})[:,0]

    def predict(self,spectral):
        return np.column_stack([self.coefficient(n,**spectral) for n in self.coefficient_names])

    def to_dict(self):
        return dict(spectral_names=self.spectral_names,coefficient_names=self.coefficient_names,components=self.components)

    def save(self,path):
        Path(path).write_text(json.dumps(self.to_dict(),indent=2,allow_nan=False)+'\n',encoding='utf-8')

    @classmethod
    def load(cls,path):
        return cls(**json.loads(Path(path).read_text(encoding='utf-8')))


def select_spectral_dependencies(spectral,coefficients,validation,candidate_dependencies,config,precomputed=None):
    """Fit identical candidate classes for all outputs; no coefficient-specific rules.

    precomputed entries are provenance-validated by the caller and contain a
    complete identical coefficient-table path and physical coefficient tensors.
    This enables reuse without refitting when only eligibility/selection changes.
    """
    if not candidate_dependencies or len(candidate_dependencies)!=len(config['class_names']):
        raise ValueError('Explicit candidate list must match class names')
    if len(candidate_dependencies)>config.get('max_candidates',16):
        raise ValueError('Dependency candidate cap exceeded')
    if len({tuple(d) for d in candidate_dependencies})!=len(candidate_dependencies) or len(set(config['class_names']))!=len(candidate_dependencies):
        raise ValueError('Duplicate dependency candidates or labels')
    names=config['coefficient_names']; raw_names=config['spectral_names']
    if set(spectral)!=set(raw_names): raise ValueError('Only declared raw coordinates allowed')
    values=np.asarray(coefficients,dtype=float); vvalues=np.asarray(validation['coefficients'],dtype=float)
    train_rms=np.sqrt(np.mean(values**2,axis=0)); epsilon=1e-8*np.maximum(train_rms,1e-30)
    if values.ndim!=2 or values.shape[1]!=len(names) or not np.isfinite(values).all(): raise ValueError('Invalid table')
    records=[]; parameters={}; components_by_class={}; class_best=[]
    for label,dependency in zip(config['class_names'],candidate_dependencies):
        deps=tuple(dependency)
        if len(deps)!=len(set(deps)) or not set(deps)<=set(raw_names): raise ValueError('Invalid dependency tuple')
        reused=precomputed is not None and deps in precomputed
        if not deps:
            means=values.mean(axis=0); pred=np.tile(means,(len(vvalues),1))
            errors=coefficient_errors(pred,vvalues,epsilon)
            training=coefficient_errors(np.tile(means,(len(values),1)),values,epsilon)
            normalized=values/np.maximum(train_rms,1e-30)
            theta=normalized.mean(axis=0)
            gradient=np.mean(theta-normalized,axis=0)
            kkt=np.abs(gradient)/np.maximum(np.abs(theta),1e-30)
            path=[dict(coefficient=n,lambda_s=None,**errors[j],training_relative_l2=training[j]['relative_l2'],
                training_absolute_rms=training[j]['absolute_rms'],kkt_normalized=float(kkt[j]),retained_condition=1.,
                rank=1,design_columns=1,design_rows=len(values)) for j,n in enumerate(names)]
            candidate_theta=means[None,None,:]; lambdas=[None]; spline=None
        else:
            counts=config['basis'].get('counts_by_dimension',{}).get(str(len(deps)))
            if counts is None:
                counts=([config['basis']['univariate_n_basis']] if len(deps)==1 else
                        list(config['basis']['full_2d_n_basis']))
            if len(counts)!=len(deps): raise ValueError('Supply one basis count per selected coordinate')
            model=SmoothCoefficientTableModel(deps,names,[config['domains'][n] for n in deps],
                energy_scale=config['warp']['scale'],degree=config['basis']['degree'],n_basis=counts)
            if reused:
                fit=precomputed[deps]; path=[dict(r) for r in fit['path']]
                candidate_theta=np.asarray(fit['candidates'],dtype=float)
                if candidate_theta.shape!=(len(config['lambda_s']),int(np.prod(counts)),len(names)):
                    raise ValueError('Cached candidate shape mismatch')
                if len(path)!=len(config['lambda_s'])*len(names): raise ValueError('Incomplete cached path')
                if not np.isfinite(candidate_theta).all(): raise ValueError('Nonfinite cached parameters')
                for record in path:
                    j=names.index(record['coefficient'])
                    if record['lambda_s'] not in config['lambda_s'] or record['epsilon_C']!=epsilon[j]:
                        raise ValueError('Cached path/scaling mismatch')
            else:
                fit=model.fit({n:spectral[n] for n in deps},values,
                    dict(spectral={n:validation['spectral'][n] for n in deps},coefficients=vvalues),config['lambda_s'])
                path=fit['path']; candidate_theta=fit['candidates']
            lambdas=config['lambda_s']
            spline=dict(domains=[config['domains'][n] for n in deps],warp='asinh',warp_scale=config['warp']['scale'],
                degree=config['basis']['degree'],n_basis=counts,knots=[k.tolist() for k in model.knots])
        parameters[label]=dict(dependency=list(deps),lambda_s=lambdas,theta=candidate_theta.tolist(),spline=spline,reused=reused)
        components_by_class[label]={}
        for original in path:
            record=dict(original,dependency_class=label,dependency=list(deps),raw_coordinate_count=len(deps),
                parameter_count=original['design_columns'],reused=reused)
            record['eligible']=bool(eligible(record,config['max_retained_condition'],config['solver']['tolerance']))
            record['exclusion_reason']=None if record['eligible'] else ('condition_above_limit' if record['retained_condition'] is not None and record['retained_condition']>config['max_retained_condition'] else 'nonfinite_or_kkt')
            records.append(record)
        for j,name in enumerate(names):
            candidates=[r for r in records if r['dependency_class']==label and r['coefficient']==name and r['eligible']]
            if not candidates: continue
            best=min(candidates,key=lambda r:(r['relative_l2'],-(r['lambda_s'] or 0.)))
            index=lambdas.index(best['lambda_s'])
            accepted=(best['absolute_rms']<config['near_zero_absolute_rms_max'] if best['near_zero']
                      else best['relative_l2']<config['validation_relative_l2_max'])
            class_best.append(dict(best,acceptable=bool(accepted)))
            components_by_class[label][name]=dict(dependency=list(deps),dependency_class=label,
                lambda_s=best['lambda_s'],theta=candidate_theta[index,:,j].tolist(),spline=spline,
                training_rms=float(train_rms[j]),epsilon_C=float(epsilon[j]),selection=dict(best))
    selected=[]; components={}
    for name in names:
        acceptable=[r for r in class_best if r['coefficient']==name and r['acceptable']]
        if not acceptable:
            selected.append(dict(coefficient=name,selected=False,reason='NO_ACCEPTABLE_DEPENDENCY_CLASS'))
            continue
        best=min(acceptable,key=lambda r:(r['raw_coordinate_count'],r['relative_l2'],r['parameter_count'],-(r['lambda_s'] or 0.)))
        selected.append(dict(best,selected=True))
        components[name]=components_by_class[best['dependency_class']][name]
    model=DependencyCoefficientModel(raw_names,names,components) if len(components)==len(names) else None
    return dict(model=model,candidates=records,class_best=class_best,selection=selected,candidate_parameters=parameters,
                training_rms=train_rms.tolist(),epsilon_C=epsilon.tolist())


@dataclass
class DependencyResult:
    model: DependencyCoefficientModel | None
    diagnostics: dict
    provenance: dict

    @property
    def dependencies(self):
        return {} if self.model is None else {n:list(c['dependency']) for n,c in self.model.components.items()}

    def to_dict(self):
        return jsonable(dict(model=None if self.model is None else self.model.to_dict(),
                             diagnostics=self.diagnostics,provenance=self.provenance))

    def save(self,path): save_record(path,'dependency',self.to_dict())

    @classmethod
    def load(cls,path):
        value=load_record(path,'dependency')
        if value['model'] is not None: value['model']=DependencyCoefficientModel(**value['model'])
        return cls(**value)


def select_dependencies(coordinates,coefficients,candidate_subsets,validation_split,config):
    """Bounded candidates and explicit row roles; final values are never passed to a fit."""
    names=list(coefficients)
    if names!=config['coefficient_names']: raise ValueError('Coefficient ordering differs from configuration')
    values=np.column_stack([coefficients[n] for n in names])
    split=validate_split(validation_split,len(values))
    take=lambda ids:{n:np.asarray(v)[ids] for n,v in coordinates.items()}
    result=select_spectral_dependencies(take(split['train']),values[split['train']],
        dict(spectral=take(split['validation']),coefficients=values[split['validation']]),candidate_subsets,config)
    model=result.pop('model')
    return DependencyResult(model,result,dict(split_ids=jsonable(validation_split),candidate_subsets=jsonable(candidate_subsets),
        configuration=config,training_table_hash=content_hash(values[split['train']]),
        validation_table_hash=content_hash(values[split['validation']]),final_targets_used=False))
