"""Opt-in, real-valued weighted Arnoldi / stabilized SK rational approximation.

Method reference: Hokanson, arXiv:2009.10803v1, sections 1--2. No physics
features enter this module. Evaluation uses the saved recurrence, never a
conversion of fitted coefficients back to the monomial basis.
"""
import hashlib
import json
import time
from functools import lru_cache
import numpy as np
from scipy.linalg import svd
from .rational_reconstruction import monomials, RationalSolveRejected
from qgeom.validation.symbolic_validation import coefficient_metrics, require_domain


POLICY = dict(basis_breakdown_relative=1e-14, orthogonality_max=1e-10,
              rank_relative=1e-12, denominator_relative_min=1e-14,
              pole_tolerance=1e-10, maximum_steps=20)


def fingerprint(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


@lru_cache(maxsize=32)
def basis_layout(dimension,degree):
    powers=monomials(dimension,degree);parents=[-1];axes=[-1]
    for k in range(1,len(powers)):
        for j in range(k):
            diff=[a-b for a,b in zip(powers[k],powers[j])]
            if sum(v!=0 for v in diff)==1 and sum(diff)==1 and min(diff)>=0:
                parents.append(j);axes.append(diff.index(1));break
        else:raise ValueError('No preceding polynomial parent')
    return powers,parents,axes


def weighted_basis(x, degree, weight, *, breakdown_relative=1e-14):
    """Q = diag(weight) W; W is a polynomial basis stored by its recurrence.

    Each new column uses the earliest preceding parent multi-index. R has
    shape (N,N); both orthogonalization passes accumulate into R[:k,k].
    """
    x=np.asarray(x,dtype=float);weight=np.asarray(weight,dtype=float)
    powers,parents,axes=basis_layout(x.shape[1],degree);n=len(powers)
    if x.ndim!=2 or weight.shape!=(len(x),) or n>len(x):raise ValueError('Invalid basis dimensions')
    if not np.isfinite(x).all() or not np.isfinite(weight).all():raise ValueError('Nonfinite basis input')
    norm=float(np.linalg.norm(weight))
    if norm==0:raise ValueError('Zero weight')
    Q=np.zeros((len(x),n));R=np.zeros((n,n));Q[:,0]=weight/norm;R[0,0]=norm
    for k in range(1,n):
        parent,axis=parents[k],axes[k]
        v=x[:,axis]*Q[:,parent];initial=float(np.linalg.norm(v))
        for _ in range(2):
            h=Q[:,:k].T@v;R[:k,k]+=h;v-=Q[:,:k]@h
        R[k,k]=np.linalg.norm(v)
        if R[k,k]<=breakdown_relative*max(initial,np.finfo(float).tiny):
            raise ValueError('Requested polynomial space is numerically rank deficient')
        Q[:,k]=v/R[k,k]
    recurrence=dict(powers=powers,parents=parents,axes=axes,R=R.tolist(),degree=degree)
    return Q,recurrence


def evaluate_basis(recurrence,x):
    """Unweighted polynomial values, including at distinct off-sample points."""
    x=np.asarray(x,dtype=float);R=np.asarray(recurrence['R']);n=len(R)
    W=np.empty((len(x),n));W[:,0]=1/R[0,0]
    for k in range(1,n):
        W[:,k]=(x[:,recurrence['axes'][k]]*W[:,recurrence['parents'][k]]-W[:,:k]@R[:k,k])/R[k,k]
    return W


def predict_stabilized(model,coordinates):
    require_domain(coordinates,model.get('domain_conditions',{}))
    x=np.column_stack([coordinates[n] for n in model['variable_names']])
    u=(x-model['center'])/model['scale'];W=evaluate_basis(model['recurrence'],u)
    a=np.asarray(model['numerator']);b=np.asarray(model['denominator'])
    num=W[:,:len(a)]@a;den=W[:,:len(b)]@b
    with np.errstate(all='ignore'):pred=model['train_rms']*num/den
    return pred,den,np.abs(W[:,:len(b)])@np.abs(b)


def fit_stabilized(coordinates,values,p,q,*,max_steps=20,domain_conditions=None,policy=None):
    """Homogeneous norm gauge; retain earliest minimum true TRAIN error.

    A small singular value is expected for exactly representable samples.
    Multiple near-null directions are recorded, not mislabeled as failure of
    the intentional homogeneous constraint. No DEVELOPMENT input is accepted.
    """
    cfg=dict(POLICY if policy is None else policy)
    if not 1<=max_steps<=cfg['maximum_steps']:raise ValueError('Invalid iteration allowance')
    require_domain(coordinates,domain_conditions or {})
    names=tuple(coordinates);x=np.column_stack([coordinates[n] for n in names]);y=np.asarray(values,dtype=float)
    if y.shape!=(len(x),) or not np.isfinite(y).all():raise ValueError('Invalid scalar targets')
    center=(x.min(0)+x.max(0))/2;scale=(x.max(0)-x.min(0))/2
    rms=float(np.sqrt(np.mean(y*y)))
    if np.any(scale<=0) or rms<=0:raise ValueError('Constant coordinate or zero target')
    u=(x-center)/scale;z=y/rms;weight=np.ones(len(x));np_=len(monomials(x.shape[1],p));nq=len(monomials(x.shape[1],q))
    if np_+nq>len(x):raise ValueError('Underdetermined homogeneous sample system')
    history=[];best=None;best_error=float('inf');previous=[];clock=time.perf_counter()
    for iteration in range(max_steps):
        row=dict(iteration=iteration,weight_policy='neutral_ones' if iteration==0 else 'signed_inverse_previous_denominator')
        history.append(row)
        try:
            Q,recurrence=weighted_basis(u,max(p,q),weight,breakdown_relative=cfg['basis_breakdown_relative'])
            W=evaluate_basis(recurrence,u)
            orth=float(np.linalg.norm(Q.T@Q-np.eye(Q.shape[1]))/np.sqrt(Q.shape[1]))
            reconstruction=float(np.linalg.norm(weight[:,None]*W-Q)/np.linalg.norm(Q))
            row.update(basis_orthogonality=orth,recurrence_reconstruction=reconstruction)
            if max(orth,reconstruction)>cfg['orthogonality_max']:raise ValueError('Basis numerical invariant failed')
            matrix=np.column_stack((Q[:,:np_],-z[:,None]*Q[:,:nq]))
            _,singular,vh=svd(matrix,full_matrices=False,lapack_driver='gesvd',check_finite=True)
            vector=vh[-1];a=vector[:np_];b=vector[np_:]
            # A deterministic sign fixes only the homogeneous gauge.
            sign=1. if b[np.argmax(np.abs(b))]>=0 else -1.;a=a*sign;b=b*sign
            rank=int(np.count_nonzero(singular>cfg['rank_relative']*singular[0]))
            gap=float((singular[-2]**2-singular[-1]**2)/singular[0]**2)
            row.update(rank=rank,unknowns=matrix.shape[1],singular_values=singular.tolist(),
                       near_null_directions=int(len(singular)-rank),multiple_null_warning=rank<len(singular)-1,
                       null_direction_isolation=float(singular[-2]/max(singular[-1],np.finfo(float).tiny)),
                       normalized_squared_singular_gap=gap,
                       singular_vector_sensitivity=None if gap<=0 else float(1/gap),
                       denominator_norm=float(np.linalg.norm(b)))
            if np.linalg.norm(b)<=cfg['denominator_relative_min']:raise ValueError('Near-zero denominator coefficient vector')
            den=W[:,:nq]@b;num=W[:,:np_]@a;terms=np.abs(W[:,:nq])@np.abs(b)
            margin=float(np.min(np.abs(den)/np.maximum(terms,np.finfo(float).tiny)))
            row.update(minimum_relative_denominator=margin,
                       denominator_coefficient_sensitivity=float(np.max(terms/np.maximum(np.abs(den),np.finfo(float).tiny))))
            if not np.isfinite(den).all() or margin<=cfg['denominator_relative_min']:raise ValueError('Nonfinite or near-zero TRAIN denominator')
            pred=rms*num/den;metrics=coefficient_metrics(pred,y,rms)
            row.update(train_metrics=metrics,true_relative_l2=metrics['relative_l2'],
                       cross_multiplied_relative_residual=float(np.linalg.norm(num-z*den)/max(np.linalg.norm(z*den),np.finfo(float).tiny)),
                       weighted_homogeneous_residual=float(singular[-1]),
                       prediction_change_relative=None if not previous else float(np.linalg.norm(pred-previous[-1])/np.linalg.norm(y)),
                       two_step_cycle_distance=None if len(previous)<2 else float(np.linalg.norm(pred-previous[-2])/np.linalg.norm(y)))
            if not metrics['finite']:raise ValueError('Nonfinite TRAIN prediction')
            model=dict(backend='weighted_orthogonal_stabilized',variable_names=names,center=center.tolist(),scale=scale.tolist(),train_rms=rms,
                       p=p,q=q,fit_parameter_count=np_+nq-1,numerator=a.tolist(),denominator=b.tolist(),recurrence=recurrence,
                       selected_iteration=iteration,selection_role='TRAIN',domain_conditions=domain_conditions or {},policy=cfg)
            row['candidate_sha256']=fingerprint(model)
            if metrics['relative_l2']<best_error:best_error=metrics['relative_l2'];best=model
            previous.append(pred);previous=previous[-2:]
            # Q contains the current weight. Dividing it out is essential.
            weighted_den=Q[:,:nq]@b
            weight=weight/weighted_den;weight/=np.linalg.norm(weight)/np.sqrt(len(weight))
            if not np.isfinite(weight).all():raise ValueError('Nonfinite weight update')
        except (ValueError,np.linalg.LinAlgError,FloatingPointError) as exc:
            row['rejected_reason']=str(exc);row['elapsed_seconds']=time.perf_counter()-clock;break
        row['elapsed_seconds']=time.perf_counter()-clock
    if best is None:raise RationalSolveRejected('No finite stabilized TRAIN iterate',history)
    best['solver']=history
    best['termination']='iteration_cap' if len(history)==max_steps and 'rejected_reason' not in history[-1] else 'numerical_rejection'
    return best
