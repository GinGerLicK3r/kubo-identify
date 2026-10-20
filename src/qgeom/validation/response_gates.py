"""Grouped physical-response gates, with an independently frozen training floor.

No observable, geometry convention or coefficient formula belongs in this module.
Near-zero groups use an absolute norm gate. Their score for equal-group summaries
is absolute error divided by the fixed training floor, never by the tiny label.
"""
import numpy as np


def training_response_floor(labels, multiplier=1e-10):
    values=np.asarray(labels)
    if values.ndim!=2 or not len(values) or not np.isfinite(values).all():
        raise ValueError('Require finite grouped TRAIN reference labels')
    floor=float(multiplier*np.median(np.linalg.norm(values,axis=1)))
    if not np.isfinite(floor) or floor<=0: raise ValueError('TRAIN response floor must be positive')
    return floor


def grouped_response_metrics(y_reference,y_prediction,group_ids,train_reference_floor,
                             per_group_max,equal_group_rms_max=None):
    y,p=np.asarray(y_reference),np.asarray(y_prediction)
    if y.ndim!=2 or not len(y) or y.shape!=p.shape or len(group_ids)!=len(y) or len(set(group_ids))!=len(y):
        raise ValueError('Require one unique group ID per response vector')
    if not np.isfinite(y).all(): raise ValueError('Nonfinite reference labels')
    eps=float(train_reference_floor)
    if not np.isfinite(eps) or eps<=0 or per_group_max<=0: raise ValueError('Invalid frozen response gate')
    groups=[]
    for identity,ref,pred in zip(group_ids,y,p):
        norm=float(np.linalg.norm(ref));near=norm<eps
        finite=bool(np.isfinite(pred).all())
        absolute=float(np.linalg.norm(pred-ref)) if finite else None
        score=absolute/(eps if near else norm) if finite else None
        groups.append(dict(id=identity,finite=finite,reference_norm=norm,absolute_norm=absolute,
            absolute_rms=absolute/np.sqrt(ref.size) if finite else None,near_zero=near,
            relative_l2=None if near else score,gate_score=score,
            metric='absolute_norm' if near else 'relative_l2',
            threshold=per_group_max*eps if near else per_group_max,
            passed=bool(finite and (absolute<per_group_max*eps if near else score<per_group_max))))
    finite=all(r['finite'] for r in groups)
    scores=np.asarray([r['gate_score'] for r in groups]) if finite else None
    maximum=float(np.max(scores)) if finite else None
    rms=float(np.sqrt(np.mean(scores**2))) if finite else None
    passed=all(r['passed'] for r in groups) and (equal_group_rms_max is None or rms<equal_group_rms_max)
    return dict(acceptable=bool(passed),finite=finite,maximum=maximum,equal_group_rms=rms,
        train_reference_floor=eps,per_group_max=per_group_max,equal_group_rms_max=equal_group_rms_max,
        near_zero_aggregation='absolute norm / frozen TRAIN floor',groups=groups)


def coefficient_response_metrics(labels,structures,coefficients,group_ids,train_reference_floor,
                                 per_group_max,equal_group_rms_max=None):
    g,c=np.asarray(structures),np.asarray(coefficients)
    if g.ndim!=3 or c.shape!=(g.shape[0],g.shape[2]) or not np.isfinite(g).all():
        raise ValueError('Incompatible structural and coefficient arrays')
    prediction=np.einsum('nmc,nc->nm',g,c)
    return grouped_response_metrics(labels,prediction,group_ids,train_reference_floor,per_group_max,equal_group_rms_max)


def response_candidate_key(row):
    metric=row['response_validation']
    return (metric['maximum'],metric['equal_group_rms'],row['parameter_count'],-row['lambda_s'],row['transform'])
