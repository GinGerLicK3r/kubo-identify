"""Application-independent numerical gates for proposed scalar expressions."""
import itertools
import numpy as np


def raw_domain_mesh(bounds,count=51):
    names=tuple(bounds)
    axes=[np.linspace(*bounds[n],count) for n in names]
    if count**len(names)>200000:raise ValueError('Explicit smaller mesh required above two dimensions')
    x=np.array(list(itertools.product(*axes)))
    return {n:x[:,i] for i,n in enumerate(names)}


def require_domain(coordinates,conditions):
    """Validate a serialized intersection of bounds and linear inequalities.

    Explicit probe coordinates may describe a nonrectangular connected domain;
    no executable predicate string or benchmark knowledge is needed here.
    """
    arrays={n:np.asarray(v,dtype=float) for n,v in coordinates.items()}
    if not arrays or any(not np.isfinite(v).all() for v in arrays.values()):
        raise ValueError('Finite domain coordinates required')
    if len({v.shape for v in arrays.values()})!=1:raise ValueError('Coordinate shapes differ')
    for name,(lo,hi) in conditions.get('bounds',{}).items():
        if np.any(arrays[name]<lo) or np.any(arrays[name]>hi):raise ValueError('Outside declared raw domain')
    for constraint in conditions.get('linear_constraints',[]):
        value=sum(float(c)*arrays[n] for n,c in constraint['coefficients'].items())
        if np.any(value<constraint['lower']) or np.any(value>constraint['upper']):
            raise ValueError('Outside declared linear domain')
    return arrays


def normalized_contribution(values,column_scales,label_scales):
    value,d,b=map(lambda a:np.asarray(a,dtype=float),(values,column_scales,label_scales))
    if value.shape!=d.shape or value.shape!=b.shape or np.any(d<=0) or np.any(b<=0):
        raise ValueError('Matched positive calibration scales required')
    result=np.abs(value)*d/b
    if not np.isfinite(result).all():raise ValueError('Nonfinite normalized contribution')
    return float(np.max(result))


def numerical_zero_proposal(values,subset_difference,column_scales,label_scales,*,
                            contribution_limit=1e-9,uncertainty_multiplier=20.,uncertainty_floor=1e-12):
    """TRAIN-only evidence for a zero candidate, never an exact-zero assertion."""
    rho=normalized_contribution(values,column_scales,label_scales)
    uncertainty=normalized_contribution(subset_difference,column_scales,label_scales)
    bound=max(uncertainty_multiplier*uncertainty,uncertainty_floor)
    return dict(rho=rho,u=uncertainty,contribution_limit=contribution_limit,uncertainty_bound=bound,
        contribution_passed=rho<=contribution_limit,uncertainty_passed=rho<=bound,
        eligible=rho<=contribution_limit and rho<=bound,fit_role='TRAIN',
        interpretation='numerically_zero_candidate_not_proven_identity')


def coefficient_metrics(prediction,reference,train_rms):
    p,y=np.asarray(prediction),np.asarray(reference)
    if p.shape!=y.shape or not np.isfinite(p).all():return {'finite':False,'relative_l2':None,'maximum_stabilized_relative':None}
    d=p-y;norm=float(np.linalg.norm(y));floor=max(1e-8*train_rms,np.finfo(float).tiny)
    return {'finite':True,'relative_l2':float(np.linalg.norm(d)/max(norm,np.finfo(float).tiny)),
            'absolute_rms':float(np.sqrt(np.mean(d*d))),
            'maximum_stabilized_relative':float(np.max(np.abs(d)/np.maximum(np.abs(y),floor))),
            'pointwise_floor':floor}


def pole_screen(denominator,absolute_term_sum,*,tolerance=1e-10):
    q=np.asarray(denominator);scale=np.maximum(1.,np.asarray(absolute_term_sum))
    finite=bool(np.isfinite(q).all() and np.isfinite(scale).all())
    margin=float(np.min(np.abs(q)/scale)) if finite else None
    sign_change=bool(np.min(q)<0<np.max(q)) if finite else True
    return {'passed':bool(finite and margin>tolerance and not sign_change),'finite':finite,
            'minimum_relative_denominator':margin,'sign_change':sign_change,
            'tolerance':tolerance,'kind':'numerical pole screen; not a nonvanishing proof'}


def absolute_term_scale(expression,coordinates):
    """Bound additive cancellation, including denominator sums inside products."""
    if expression.op in ('+','-'):
        return sum(absolute_term_scale(a,coordinates) for a in expression.args)
    if expression.op=='*':
        value=np.ones_like(np.asarray(next(iter(coordinates.values()))))
        for a in expression.args:value=value*absolute_term_scale(a,coordinates)
        return value
    return np.abs(expression.evaluate(coordinates))


def accepted(train,development,poles,response=None,coefficient_limit=1e-8,response_limit=1e-6):
    return bool(train['finite'] and development['finite'] and poles['passed']
                and train['relative_l2']<=coefficient_limit and development['relative_l2']<=coefficient_limit
                and (response is None or (response['finite'] and response['maximum']<=response_limit)))


def pareto_frontier(rows):
    """Four-objective frontier: operation count, constants, error, conditioning."""
    valid=[r for r in rows if r.get('development_relative_l2') is not None]
    def vector(r):return (r['operation_count'],r['fitted_constant_count'],r['development_relative_l2'],r.get('condition',1.))
    frontier=[]
    for r in sorted(valid,key=lambda r:(*vector(r),r['id'])):
        v=vector(r)
        if any(all(a<=b for a,b in zip(vector(f),v)) for f in frontier):continue
        frontier=[f for f in frontier if not all(a<=b for a,b in zip(v,vector(f)))];frontier.append(r)
    return frontier
