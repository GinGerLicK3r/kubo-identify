"""Fixed-factor, true-function weighted least squares with direct Chebyshev bases.

No nonlinear denominator fit, physical channel names, normal equations or
constant recognition. Serialized coefficients retain their floating-point values.
"""
import numpy as np
from numpy.polynomial import Chebyshev, Polynomial
from qgeom.discovery.expression_trees import Expression, combine
from qgeom.validation.symbolic_validation import coefficient_metrics, require_domain


class FactoredSolveRejected(ValueError):
    def __init__(self, reason, diagnostics):
        super().__init__(reason)
        self.diagnostics = dict(diagnostics, reason=reason)


def powers(p):
    return [(i, degree-i) for degree in range(p+1) for i in range(degree+1)]


def coordinate_matrix(coordinates, names):
    x = np.column_stack([np.asarray(coordinates[n], dtype=float) for n in names])
    if len(names)!=2 or x.ndim!=2 or not np.isfinite(x).all() or not len(x):
        raise ValueError('This bounded implementation requires two finite coordinate vectors')
    return x


def factor_value(factor, coordinates):
    if factor['kind']=='squared_modulus':
        return (np.asarray(coordinates[factor['variable']])-factor['shift'])**2+factor['gamma']**2
    if factor['kind']=='linear':
        return factor.get('constant',0.)+sum(c*np.asarray(coordinates[n]) for n,c in factor['coefficients'].items())
    raise ValueError('Unsupported factor kind')


def denominator(factors, exponents, coordinates):
    if len(factors)!=len(exponents) or any(not isinstance(e,(int,np.integer)) or e<0 for e in exponents):
        raise ValueError('Nonnegative integer exponent required for every factor')
    result = np.ones_like(np.asarray(next(iter(coordinates.values())),dtype=float))
    for factor,e in zip(factors,exponents):
        result *= factor_value(factor, coordinates)**e
    if not np.isfinite(result).all() or np.any(result==0):
        raise FactoredSolveRejected('Nonfinite or zero denominator', {})
    return result


def basis(x, center, scale, p):
    u = (x-np.asarray(center))/np.asarray(scale)
    a = np.polynomial.chebyshev.chebvander(u[:,0],p)
    b = np.polynomial.chebyshev.chebvander(u[:,1],p)
    return np.column_stack([a[:,i]*b[:,j] for i,j in powers(p)])


def fit_factored(coordinates, values, factors, exponents, p, *, domain,
                 rank_relative=1e-12, condition_max=1e10):
    coordinates = require_domain(coordinates, domain)
    names = list(coordinates)
    x = coordinate_matrix(coordinates,names); y = np.asarray(values,dtype=float)
    if y.shape!=(len(x),) or not np.isfinite(y).all() or p<0:
        raise ValueError('One finite real target per row and nonnegative degree required')
    center = (x.min(0)+x.max(0))/2; scale = (x.max(0)-x.min(0))/2
    if np.any(scale<=0):
        raise FactoredSolveRejected('Degenerate TRAIN coordinate range', {})
    rms = float(np.sqrt(np.mean(y*y)))
    if rms<=0:
        raise FactoredSolveRejected('Use the explicit numerical-zero policy', {})
    d = denominator(factors,exponents,coordinates)
    normalization = float(np.exp(np.mean(np.log(np.abs(d)))))
    z = basis(x,center,scale,p)/(d/normalization)[:,None]
    # Normalize y and row floors by the same TRAIN RMS; the objective is identical.
    row_floor = np.maximum(np.abs(y)/rms,1e-6)
    weighted = z/row_floor[:,None]
    column_rms = np.sqrt(np.mean(weighted*weighted,axis=0))
    if np.any(column_rms==0) or not np.isfinite(column_rms).all():
        raise FactoredSolveRejected('Degenerate weighted design column', {})
    design = weighted/column_rms
    theta, _, rank, singular = np.linalg.lstsq(design,(y/rms)/row_floor,rcond=rank_relative)
    condition = float(singular[0]/singular[-1]) if singular[-1]>0 else None
    diagnostics = dict(rank=int(rank),parameter_count=len(theta),condition=condition,
                       singular_values=singular.tolist(),rank_relative=rank_relative)
    if rank!=len(theta) or condition is None or condition>condition_max:
        raise FactoredSolveRejected('Rank or condition rejected full parameterization',diagnostics)
    model = dict(representation='factored_chebyshev_v1',names=names,p=int(p),powers=powers(p),
        factors=factors,exponents=list(exponents),domain=domain,center=center.tolist(),scale=scale.tolist(),
        denominator_normalization=normalization,train_rms=rms,
        column_rms=column_rms.tolist(),scaled_solution=theta.tolist(),
        numerator_coefficients=(theta/column_rms*rms).tolist(),diagnostics=diagnostics)
    prediction = predict_factored(model,coordinates)
    model['weighted_objective'] = float(np.sum(((prediction-y)/np.maximum(np.abs(y),1e-6*rms))**2))
    model['train_metrics'] = coefficient_metrics(prediction,y,rms)
    return model


def predict_factored(model, coordinates):
    coordinates = require_domain(coordinates,model['domain'])
    x = coordinate_matrix(coordinates,model['names'])
    d = denominator(model['factors'],model['exponents'],coordinates)
    return (basis(x,model['center'],model['scale'],model['p']) @ np.asarray(model['numerator_coefficients']))/(d/model['denominator_normalization'])


def factor_screen(model, coordinates):
    require_domain(coordinates,model['domain'])
    records=[]
    for factor,e in zip(model['factors'],model['exponents']):
        if not e:
            continue
        values = factor_value(factor,coordinates)
        # Check factors separately: tiny products of nonzero factors are not poles.
        records.append(dict(id=factor['id'],exponent=e,minimum_absolute=float(np.min(np.abs(values))),
            finite=bool(np.isfinite(values).all()),sign_change=bool(np.min(values)<0<np.max(values)),
            algebraic_statement=factor.get('nonvanishing','No algebraic certificate supplied')))
    d=denominator(model['factors'],model['exponents'],coordinates)
    return dict(passed=all(r['finite'] and r['minimum_absolute']>0 and not r['sign_change'] for r in records),
                factors=records,minimum_absolute_product=float(np.min(np.abs(d))),
                interpretation='Finite screen; algebraic nonvanishing is separately recorded')


def raw_expression(model):
    """Convert only the fitted numerator to raw monomials; keep denominator factors.

    The result must be retested against stable evaluation by the caller. No
    constant snapping, cancellation, recognition or replacement of the model.
    """
    polynomials=[]
    for center,scale in zip(model['center'],model['scale']):
        affine=Polynomial([-center/scale,1/scale])
        polynomials.append([Chebyshev.basis(i).convert(kind=Polynomial)(affine) for i in range(model['p']+1)])
    raw={}
    for (i,j),value in zip(powers(model['p']),model['numerator_coefficients']):
        for a,c in enumerate(polynomials[0][i].coef):
            for b,d in enumerate(polynomials[1][j].coef):
                raw[(a,b)]=raw.get((a,b),0.)+value*c*d*model['denominator_normalization']
    def power(expression,n):
        result=Expression.constant(1)
        for _ in range(n):result=combine('*',result,expression)
        return result
    numerator=Expression.constant(0)
    for exponent,value in sorted(raw.items()):
        term=Expression.constant(float(value))
        for name,e in zip(model['names'],exponent):
            term=combine('*',term,power(Expression.variable(name),e))
        numerator=combine('+',numerator,term)
    denom=Expression.constant(1)
    for factor,e in zip(model['factors'],model['exponents']):
        if not e:continue
        if factor['kind']=='squared_modulus':
            shifted=combine('-',Expression.variable(factor['variable']),Expression.constant(factor['shift']))
            term=combine('+',power(shifted,2),Expression.constant(factor['gamma']**2))
        else:
            term=Expression.constant(factor.get('constant',0.))
            for name,c in factor['coefficients'].items():term=combine('+',term,combine('*',Expression.constant(c),Expression.variable(name)))
        denom=combine('*',denom,power(term,e))
    return combine('/',numerator,denom)


def fail_fast(controls, physical_entry):
    """No later callback runs after a required control raises or returns false."""
    for control in controls:
        if not control():
            raise RuntimeError('Required implementation control failed')
    return physical_entry()
