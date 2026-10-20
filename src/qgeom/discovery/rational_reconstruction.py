"""Generic total-degree P/Q identification from scalar tables.

Only affine internal conditioning is applied to raw coordinates. The fixed
interior TRAIN anchor has Q=1; output normalization uses TRAIN RMS alone.
"""
import itertools
import math
from fractions import Fraction
import numpy as np
from scipy.linalg import lstsq
from .expression_trees import Expression,combine


def monomials(dimension,degree):
    return sorted((x for x in itertools.product(range(degree+1),repeat=dimension) if sum(x)<=degree),key=lambda x:(sum(x),x))


def design(x,powers):
    return np.column_stack([np.prod(x**np.asarray(p),axis=1) for p in powers])


def degree_schedule(dimension=2,p_max=5,q_max=5,sum_max=9,parameter_max=55):
    rows=[(p,q) for p in range(p_max+1) for q in range(q_max+1)
          if p+q<=sum_max and len(monomials(dimension,p))+len(monomials(dimension,q))-1<=parameter_max]
    return sorted(rows,key=lambda pq:(sum(pq),len(monomials(dimension,pq[0]))+len(monomials(dimension,pq[1]))-1,pq))


class RationalSolveRejected(ValueError):
    def __init__(self,reason,diagnostics):super().__init__(reason);self.diagnostics=diagnostics


def fit_rational(coordinates,values,p,q,*,refinements=2,rank_relative=1e-12,condition_max=1e12,
                 retain_best=False):
    # Opt-in solver audit: the legacy last-iterate path and its safeguards stay unchanged.
    if retain_best:
        import time
        from qgeom.validation.symbolic_validation import coefficient_metrics
        if not 0 <= refinements < 20:raise ValueError('Audit allows 1..20 linear steps')
        clock=time.perf_counter();best=None;best_error=float('inf');previous=None
    names=tuple(coordinates);x=np.column_stack([coordinates[n] for n in names]);y=np.asarray(values,dtype=float)
    center=(x.min(axis=0)+x.max(axis=0))/2;scale=(x.max(axis=0)-x.min(axis=0))/2
    if np.any(scale<=0):raise RationalSolveRejected('Constant raw input',[])
    u=(x-center)/scale;rms=float(np.sqrt(np.mean(y*y)))
    if not np.isfinite(x).all() or not np.isfinite(y).all() or rms==0:raise RationalSolveRejected('Invalid table or zero target',[])
    z=y/rms;pp=monomials(len(names),p);qp=monomials(len(names),q)
    vp,vq=design(u,pp),design(u,qp);matrix=np.column_stack((vp,-z[:,None]*vq[:,1:]));rhs=z
    weight=np.ones(len(y));diagnostics=[];solution=None
    for iteration in range(refinements+1):
        a=matrix*weight[:,None];b=rhs*weight
        columns=np.linalg.norm(a,axis=0)
        if np.any(columns==0):
            if retain_best and best is not None:
                diagnostics.append({'iteration':iteration,'rejected_reason':'Zero design column'});break
            raise RationalSolveRejected('Zero design column',diagnostics)
        normalized=a/columns
        solved,residual,rank,singular=lstsq(normalized,b,cond=rank_relative,lapack_driver='gelsd')
        cond=float(singular[0]/singular[-1]) if singular[-1]>0 else float('inf')
        row={'iteration':iteration,'weight_policy':'uniform' if iteration==0 else 'inverse_previous_abs_denominator',
             'rank':int(rank),'unknowns':matrix.shape[1],'condition':cond if np.isfinite(cond) else None,
             'singular_values':singular.tolist(),'column_norms':columns.tolist()}
        diagnostics.append(row)
        if rank!=matrix.shape[1] or not np.isfinite(cond) or cond>condition_max:
            if retain_best and best is not None:
                row['rejected_reason']='Nonidentifiable or ill-conditioned scaled solve';break
            raise RationalSolveRejected('Nonidentifiable or ill-conditioned scaled solve',diagnostics)
        solution=solved/columns;aP=solution[:len(pp)];aQ=np.r_[1.,solution[len(pp):]]
        den=vq@aQ;num=vp@aP
        with np.errstate(all='ignore'):pred=rms*num/den
        row['cross_multiplied_relative_residual']=float(np.linalg.norm(matrix@solution-rhs)/np.linalg.norm(rhs))
        row['true_relative_l2']=float(np.linalg.norm(pred-y)/np.linalg.norm(y)) if np.isfinite(pred).all() else None
        if retain_best:
            row['train_metrics']=coefficient_metrics(pred,y,rms)
            gram_errors=[]
            for basis in (vp,vq):
                weighted=basis*weight[:,None];normalized_basis=weighted/np.linalg.norm(weighted,axis=0)
                gram_errors.append(float(np.linalg.norm(normalized_basis.T@normalized_basis-np.eye(basis.shape[1]))/np.sqrt(basis.shape[1])))
            row['basis_orthogonality']=max(gram_errors)
            row['basis_note']='Column-normalized weighted monomial Gram defect; orthogonality is not enforced'
            terms=np.abs(vq)@np.abs(aQ)
            row['minimum_relative_denominator']=float(np.min(np.abs(den)/np.maximum(terms,1.)))
            row['denominator_norm']=float(np.linalg.norm(aQ))
            row['denominator_coefficient_sensitivity']=float(np.max(terms/np.maximum(np.abs(den),np.finfo(float).tiny)))
            row['prediction_change_relative']=None if previous is None else float(np.linalg.norm(pred-previous)/np.linalg.norm(y))
            row['elapsed_seconds']=time.perf_counter()-clock
            row['numerator']=(rms*aP).tolist();row['denominator']=aQ.tolist()
            error=row['true_relative_l2']
            if error is not None and error<best_error:
                best_error=error;best=(aP.copy(),aQ.copy(),iteration)
            previous=pred.copy()
    
        weight=1/np.maximum(np.abs(den),1e-8);weight/=np.sqrt(np.mean(weight**2))
    if retain_best:
        if best is None:raise RationalSolveRejected('No finite TRAIN iterate',diagnostics)
        aP,aQ,selected=best
    model={'variable_names':names,'center':center.tolist(),'scale':scale.tolist(),'train_rms':rms,
            'numerator_powers':pp,'denominator_powers':qp,'numerator':(rms*aP).tolist(),'denominator':aQ.tolist(),
            'p':p,'q':q,'fit_parameter_count':matrix.shape[1],'anchor':center.tolist(),'anchor_denominator':1.,
            'solver':diagnostics,'condition':diagnostics[-1].get('condition')}
    if retain_best:
        model.update(selected_iteration=selected,selection_role='TRAIN',backend='monomial_longer_iteration_control',
                     condition=diagnostics[selected]['condition'])
    return model


def predict_rational(model,coordinates):
    x=np.column_stack([coordinates[n] for n in model['variable_names']]);u=(x-model['center'])/model['scale']
    vp,vq=design(u,model['numerator_powers']),design(u,model['denominator_powers'])
    num=vp@model['numerator'];den=vq@model['denominator']
    with np.errstate(all='ignore'):prediction=num/den
    return prediction,den,np.abs(vq)@np.abs(model['denominator'])


def raw_polynomial(powers,coefficients,center,scale):
    result={}
    for power,c in zip(powers,coefficients):
        for target in itertools.product(*(range(n+1) for n in power)):
            value=c
            for n,k,a,s in zip(power,target,center,scale):value*=math.comb(n,k)*(-a)**(n-k)/s**n
            result[target]=result.get(target,0.)+value
    return result


def polynomial_expression(coefficients,names):
    terms=[]
    for powers,value in sorted(coefficients.items(),key=lambda v:(sum(v[0]),v[0])):
        if value==0:continue
        term=Expression.constant(value)
        for n,p in zip(names,powers):
            for _ in range(p):term=combine('*',term,Expression.variable(n))
        terms.append(term)
    expression=Expression.constant(0)
    for term in terms:expression=combine('+',expression,term)
    return expression


def rational_expressions(model,*,noise_relative=1e-12,max_denominator=100000,recognize_constants=True):
    """Return original and recognized ASTs; caller MUST recheck both on both sets."""
    names=model['variable_names'];p=raw_polynomial(model['numerator_powers'],model['numerator'],model['center'],model['scale'])
    q=raw_polynomial(model['denominator_powers'],model['denominator'],model['center'],model['scale'])
    # A generic raw coefficient gauge, never an application-specific factor.
    key=max(q,key=lambda k:abs(q[k]));gauge=q[key]
    p={k:v/gauge for k,v in p.items()};q={k:v/gauge for k,v in q.items()}
    original=combine('/',polynomial_expression({k:Fraction(str(v)) for k,v in p.items()},names),
                     polynomial_expression({k:Fraction(str(v)) for k,v in q.items()},names))
    if not recognize_constants:
        return original,None,{'policy':'Original numeric AST only; constant recognition disabled',
            'raw_gauge_power':key,'raw_gauge_coefficient':gauge,'performed':False,'constants':[]}
    tolerance=min(1e-8,max(1e-12,noise_relative*model['condition']*10))
    changes=[]
    def recognize(poly):
        scale=max(abs(v) for v in poly.values());result={}
        for k,v in poly.items():
            trial=Fraction(v).limit_denominator(max_denominator)
            # Recognition is uncertainty-bounded, including numerical zero pruning.
            if abs(v)<=tolerance*max(1.,scale):trial=Fraction(0)
            recognized=abs(float(trial)-v)<=tolerance*max(1.,abs(v),scale)
            result[k]=trial if recognized else Fraction(str(v))
            changes.append({'power':k,'numeric':v,'recognized':str(result[k]),'accepted_proposal':recognized})
        return result
    rp,rq=recognize(p),recognize(q)
    recognized=combine('/',polynomial_expression(rp,names),polynomial_expression(rq,names))
    return original,recognized,{'policy':'bounded rational recognition; independent true-error retest required',
        'max_denominator':max_denominator,'relative_tolerance':tolerance,'training_noise_relative':noise_relative,
        'raw_gauge_power':key,'raw_gauge_coefficient':gauge,'constants':changes}


def canonicalize(expression):
    """Exact cancellation/factoring of a fitted AST, never a supplied formula.

    SymPy is optional. Arithmetic operation counts expand powers to repeated
    multiplication and count a negative coefficient as a signed constant leaf.
    """
    try:import sympy as sp
    except ImportError:return expression,expression.text,{'sympy':False,'common_factor_reduction':'unavailable'}
    def to_sym(e):
        if e.op=='constant':return sp.Rational(*e.args)
        if e.op=='variable':return sp.Symbol(e.args[0])
        args=[to_sym(a) for a in e.args]
        if e.op=='+':return sp.Add(*args)
        if e.op=='*':return sp.Mul(*args)
        if e.op=='-':return args[0]-args[1]
        return args[0]/args[1]
    def from_sym(e):
        if e.is_Rational:return Expression.constant(Fraction(int(e.p),int(e.q)))
        if e.is_Symbol:return Expression.variable(str(e))
        if e.is_Add or e.is_Mul:
            op='+' if e.is_Add else '*';args=[from_sym(a) for a in e.args];r=args[0]
            for a in args[1:]:r=combine(op,r,a)
            return r
        if e.is_Pow and e.exp.is_Integer:
            power=int(e.exp);r=Expression.constant(1);base=from_sym(e.base)
            for _ in range(abs(power)):r=combine('*',r,base)
            return combine('/',Expression.constant(1),r) if power<0 else r
        raise ValueError('Simplification escaped arithmetic grammar')
    raw=to_sym(expression);cancelled=sp.cancel(raw);factored=sp.factor(cancelled)
    alternatives=[(expression,raw),(from_sym(cancelled),cancelled),(from_sym(factored),factored)]
    chosen,symbolic=min(alternatives,key=lambda pair:(pair[0].operations,len(pair[0].text),pair[0].text))
    return chosen,sp.latex(symbolic),{'sympy':True,'common_factor_reduction':'exact rational polynomial cancellation',
             'before_operations':expression.operations,'after_operations':chosen.operations}
