"""Validation orchestration for generic smooth varying-coefficient models."""
import numpy as np
from qgeom.discovery.group_sparse import refit


def response_error(prediction,target):
    residual=np.asarray(prediction)-target;norm=float(np.linalg.norm(target))
    if norm==0:raise ValueError('Zero reference response norm')
    return dict(relative_l2=float(np.linalg.norm(residual)/norm),
        absolute_rms=float(np.sqrt(np.mean(residual**2))),maximum_absolute=float(np.max(np.abs(residual))))


def score_fit(model,record,validation,limit):
    model.set_fit(record['theta'],record['lambda_s'],record.get('lambda_g',0.))
    errors={key:response_error(model.predict(block['spectral'],block['structures']),block['target']) for key,block in validation.items()}
    return dict(record,validation_errors=errors,validation_aggregate=float(np.sqrt(np.mean([v['relative_l2']**2 for v in errors.values()]))),
        acceptable=all(v['relative_l2']<limit for v in errors.values()))


def smoothness_path(model,problem,validation,lambdas,tie_tolerance,limit,progress=None):
    support=np.flatnonzero(problem['weights']>0).tolist();records=[]
    for lam in lambdas:
        record=refit(problem,lam,support,model.size)
        if not record['converged']:raise ArithmeticError('Smoothness quadratic KKT failure')
        records.append(score_fit(model,record,validation,limit))
        if progress:progress(records)
    best=min(r['validation_aggregate'] for r in records)
    selected=max((r for r in records if r['validation_aggregate']<=best+tie_tolerance),key=lambda r:r['lambda_s'])
    return records,selected


def lambda_group_max(problem,size):
    norms=np.linalg.norm(problem['rhs'].reshape(-1,size),axis=1);weights=problem['weights']
    return float(np.max(np.divide(norms,weights,out=np.zeros_like(norms),where=weights>0)))


def refit_and_select(model,problem,validation,group_records,lambda_s,limit,tie_tolerance,progress=None):
    seen={};records=[]
    for r in group_records:
        support=tuple(r['support'])
        if support and support not in seen:seen[support]=r['lambda_g']
    for support,first in seen.items():
        record=refit(problem,lambda_s,list(support),model.size)
        record['first_lambda_g']=first
        if not record['converged']:raise ArithmeticError('Post-group refit KKT failure')
        records.append(score_fit(model,record,validation,limit))
        if progress:progress(records)
    acceptable=[r for r in records if r['acceptable']]
    if not acceptable:return records,None
    count=min(len(r['support']) for r in acceptable);small=[r for r in acceptable if len(r['support'])==count]
    best=min(r['validation_aggregate'] for r in small)
    selected=max((r for r in small if r['validation_aggregate']<=best+tie_tolerance),key=lambda r:r['first_lambda_g'])
    return records,selected
