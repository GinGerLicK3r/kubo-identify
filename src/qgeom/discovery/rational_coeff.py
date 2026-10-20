"""Generic pole-free rational and positive-weight coefficient approximators.

Regression sees raw coordinates, an invertible chart, and scalar TRAIN samples.
There is no response, Hamiltonian, geometric structure or benchmark dependency.
"""
from math import comb
import numpy as np
from scipy.optimize import lsq_linear
from qgeom.discovery.coordinate_charts import AffineMonotoneChart
from qgeom.results.serialization import save_record,load_record
from qgeom.validation.provenance import content_hash


class TransformIneligible(ValueError): pass


def bernstein_tensor(t,degrees):
    t=np.asarray(t,dtype=float)
    if t.ndim!=2 or t.shape[1]!=2 or not np.isfinite(t).all() or np.any(t<0) or np.any(t>1):
        raise ValueError('Bernstein coordinates must be in [0,1]^2')
    axes=[np.column_stack([comb(n,i)*t[:,axis]**i*(1-t[:,axis])**(n-i) for i in range(n+1)]) for axis,n in enumerate(degrees)]
    return np.einsum('ni,nj->nij',*axes).reshape(len(t),-1)


def transform_training(values,kind,noise_floor):
    c=np.asarray(values,dtype=float)
    if c.ndim!=1 or not len(c) or not np.isfinite(c).all():raise ValueError('Require finite scalar TRAIN values')
    if not np.isfinite(noise_floor) or noise_floor<0:raise ValueError('Invalid TRAIN noise floor')
    rms=float(np.sqrt(np.mean(c*c)))
    if not np.isfinite(rms) or rms<=0:raise ValueError('Require positive finite TRAIN RMS')
    spec=dict(kind=kind,training_rms=rms,noise_floor=float(noise_floor),sign=None,log_scale=None)
    if kind=='IDENTITY':return c/rms,spec
    if kind!='LOG_FIXED_SIGN':raise ValueError('Unknown target transform')
    sign=float(np.sign(c[0]))
    if not np.all(np.abs(c)>noise_floor) or not np.all(sign*c>0):
        raise TransformIneligible('TRAIN values do not have one sign above the frozen noise floor')
    log_scale=float(np.mean(np.log(np.abs(c))))
    spec.update(sign=sign,log_scale=log_scale,geometric_mean_abs=float(np.exp(log_scale)))
    return np.log(np.abs(c))-log_scale,spec


class _ChartCoefficient:
    def __init__(self,specification):
        self.specification=specification
        self.chart=AffineMonotoneChart.from_dict(specification['chart'])
        if len(self.chart.raw_names)!=2:raise ValueError('This tensor estimator requires two coordinates')
        self.box=self.chart.image_domains()
        if not np.array_equal(self.box,np.asarray(specification['chart_box'])):raise ValueError('Frozen chart box changed')
        self.target=specification['target_transform']

    def normalized_coordinates(self,raw):
        charted=self.chart.forward(raw)
        u=np.column_stack([charted[n] for n in self.chart.output_names])
        # Bounds are fixed from the declared raw rectangle, never from sample extrema.
        t=(u-self.box[:,0])/(self.box[:,1]-self.box[:,0])
        if not np.isfinite(t).all() or np.any(t<0) or np.any(t>1):raise ValueError('Outside chart image bounding box')
        return t

    def restore(self,z):
        if self.target['kind']=='IDENTITY':return self.target['training_rms']*z
        with np.errstate(over='ignore',under='ignore',invalid='ignore'):
            return self.target['sign']*np.exp(self.target['log_scale']+z)

    def predict(self,coordinates):
        numerator,denominator=self.components(coordinates)
        return self.restore(numerator/denominator)

    def to_spec(self):return self.specification
    def to_dict(self):return self.to_spec()
    def save(self,path):save_record(path,'rational_coefficient',self.to_spec())
    @classmethod
    def load(cls,path):
        model=coefficient_from_spec(load_record(path,'rational_coefficient'))
        if not isinstance(model,cls):raise ValueError('Saved estimator type mismatch')
        return model
    @classmethod
    def from_spec(cls,spec):
        model=coefficient_from_spec(spec)
        if not isinstance(model,cls):raise ValueError('Estimator type mismatch')
        return model


def _initial_spec(coordinates,values,config,kind):
    chart=AffineMonotoneChart.from_dict(config['chart'])
    if len(chart.raw_names)!=2:raise ValueError('Require two raw coordinates')
    charted=chart.forward(coordinates);u=np.column_stack([charted[n] for n in chart.output_names])
    box=chart.image_domains();t=(u-box[:,0])/(box[:,1]-box[:,0])
    z,target=transform_training(values,config['transform'],config.get('noise_floor',0.))
    if len(z)!=len(t):raise ValueError('TRAIN coordinate/target count mismatch')
    spec=dict(schema_version=1,method=kind,chart=chart.to_dict(),chart_box=box.tolist(),target_transform=target,
              training_count=len(z),training_hash=content_hash(dict(raw=coordinates,values=np.asarray(values))))
    return t,z,spec


class PositiveBernsteinRationalCoefficient(_ChartCoefficient):
    def __init__(self,specification):
        super().__init__(specification)
        self.a=np.asarray(specification['numerator_coefficients'],dtype=float)
        self.b=np.asarray(specification['denominator_coefficients'],dtype=float)
        self.p=specification['numerator_degrees'];self.q=specification['denominator_degrees']
        bounds=specification['denominator_bounds']
        if (self.a.shape!=(int(np.prod(np.array(self.p)+1)),) or self.b.shape!=(int(np.prod(np.array(self.q)+1)),) or
            not np.isfinite(self.a).all() or not np.isfinite(self.b).all() or self.b[0]!=1. or
            np.any(self.b<bounds[0]) or np.any(self.b>bounds[1]) or bounds[0]<=0):
            raise ValueError('Invalid pole-free rational specification')

    @classmethod
    def fit(cls,coordinates,values,*,config):
        t,z,spec=_initial_spec(coordinates,values,config,'positive_bernstein_rational')
        p=list(config['numerator_degrees']);q=list(config['denominator_degrees'])
        if len(p)!=2 or len(q)!=2 or any(not isinstance(x,int) or x<0 for x in p+q):raise ValueError('Invalid tensor degrees')
        bounds=list(config['denominator_bounds']);lam=float(config['ridge'])
        if not (0<bounds[0]<=1<=bounds[1]) or not np.isfinite(lam) or lam<0:raise ValueError('Invalid denominator/ridge config')
        x=2*t-1.;v=np.polynomial.chebyshev.chebvander2d(x[:,0],x[:,1],p).reshape(len(t),-1)
        b=bernstein_tensor(t,q);n=v.shape[1];count=n+b.shape[1]-1
        base=np.column_stack((v,-z[:,None]*b[:,1:]));rhs=z*b[:,0]
        center=np.r_[np.zeros(n),np.ones(b.shape[1]-1)]
        lower=np.r_[np.full(n,-np.inf),np.full(b.shape[1]-1,bounds[0])]
        upper=np.r_[np.full(n,np.inf),np.full(b.shape[1]-1,bounds[1])]
        weights=np.ones(len(t));diagnostics=[]
        # Exactly initial fit plus one fixed 1/Q_initial weighted refit.
        for pass_index in range(2):
            design=np.vstack((weights[:,None]*base/np.sqrt(len(t)),np.sqrt(lam)*np.eye(count)))
            response=np.r_[weights*rhs/np.sqrt(len(t)),np.sqrt(lam)*center]
            fitted=lsq_linear(design,response,bounds=(lower,upper),method='bvls',tol=config.get('solver_tolerance',1e-10),
                              max_iter=config.get('solver_max_iterations',200))
            denominator=np.r_[1.,fitted.x[n:]];Q=b@denominator;P=v@fitted.x[:n]
            singular=np.linalg.svd(design,compute_uv=False)
            diagnostics.append(dict(pass_index=pass_index,weighting='uniform' if pass_index==0 else '1/Q_initial',
                solver='scipy.optimize.lsq_linear:bvls',status=int(fitted.status),success=bool(fitted.success),
                message=fitted.message,iterations=int(fitted.nit),optimality=float(fitted.optimality),cost=float(fitted.cost),
                augmented_condition=float(singular[0]/singular[-1]),rank=int(np.linalg.matrix_rank(design)),
                linearized_RMS=float(np.sqrt(np.mean((P-z*Q)**2))),transformed_ratio_RMS=float(np.sqrt(np.mean((P/Q-z)**2))),
                train_denominator_min=float(Q.min()),train_denominator_max=float(Q.max()),
                active_mask=fitted.active_mask.tolist(),numerator_coefficients=fitted.x[:n].tolist(),denominator_coefficients=denominator.tolist()))
            weights=1./Q
        spec.update(numerator_degrees=p,denominator_degrees=q,ridge=lam,denominator_bounds=bounds,
            fixed_denominator_coefficient=dict(index=[0,0],value=1.),numerator_coefficients=fitted.x[:n].tolist(),
            denominator_coefficients=denominator.tolist(),fit_passes=2,solver_diagnostics=diagnostics,
            parameter_count=count,denominator_certificate=dict(kind='Bernstein convex hull',lower=float(denominator.min()),upper=float(denominator.max()),
                prescribed_lower=bounds[0],prescribed_upper=bounds[1],global_on_chart_rectangle=True),
            global_function_continuous_and_finite=bool(np.isfinite(fitted.x).all() and denominator.min()>0))
        return cls(spec)

    def components(self,coordinates):
        t=self.normalized_coordinates(coordinates);x=2*t-1.
        v=np.polynomial.chebyshev.chebvander2d(x[:,0],x[:,1],self.p).reshape(len(t),-1)
        return v@self.a,bernstein_tensor(t,self.q)@self.b


class PositiveShepardCoefficient(_ChartCoefficient):
    def __init__(self,specification):
        super().__init__(specification)
        self.centers=np.asarray(specification['centers'],dtype=float);self.z=np.asarray(specification['targets'],dtype=float)
        self.rho=float(specification['rho'])
        if (self.centers.ndim!=2 or self.centers.shape[1]!=2 or self.z.shape!=(len(self.centers),) or not len(self.z) or
            not np.isfinite(self.centers).all() or not np.isfinite(self.z).all() or np.any(self.centers<0) or np.any(self.centers>1) or
            not np.isfinite(self.rho) or self.rho<=0):raise ValueError('Invalid positive Shepard specification')

    @classmethod
    def fit(cls,coordinates,values,*,config):
        t,z,spec=_initial_spec(coordinates,values,config,'positive_shepard')
        rho=float(config['rho'])
        if not np.isfinite(rho) or rho<=0:raise ValueError('Require finite positive rho')
        spec.update(centers=t.tolist(),targets=z.tolist(),rho=rho,power=2,parameter_count=len(t),
            parameter_count_definition='stored TRAIN centers',stored_center_target_scalars=3*len(t),
            denominator_certificate=dict(kind='sum of positive weights',lower=float(len(t)/(2+rho*rho)**2),upper=float(len(t)/rho**4),
                global_on_chart_rectangle=True),global_function_continuous_and_finite=True,fit_passes=0)
        return cls(spec)

    def components(self,coordinates):
        t=self.normalized_coordinates(coordinates);numerators=[];denominators=[]
        for start in range(0,len(t),128):
            distance=np.sum((t[start:start+128,None,:]-self.centers[None,:,:])**2,axis=-1)
            weights=(distance+self.rho*self.rho)**-2
            numerators.append(weights@self.z);denominators.append(weights.sum(axis=1))
        return np.concatenate(numerators),np.concatenate(denominators)


def coefficient_from_spec(spec):
    classes={'positive_bernstein_rational':PositiveBernsteinRationalCoefficient,'positive_shepard':PositiveShepardCoefficient}
    if spec.get('schema_version')!=1 or spec.get('method') not in classes:raise ValueError('Unknown rational coefficient schema')
    return classes[spec['method']](spec)
