"""Deterministic raw-coordinate sampling with a generic monotone warp."""
import numpy as np
from scipy.stats import qmc


def warped_interval(domain,count,scale):
    raw=scale*np.sinh(np.linspace(*np.arcsinh(np.asarray(domain)/scale),count))
    raw[0],raw[-1]=domain
    return raw


def interlaced_line(domain,train_count=49,scale=.18):
    lower,upper=np.arcsinh(np.asarray(domain)/scale); intervals=train_count-1
    index=np.arange(intervals); fractions=np.where(index%2==0,.25,.75)
    return dict(train=warped_interval(domain,train_count,scale),
        validation=scale*np.sinh(lower+(upper-lower)*(index+.5)/intervals),
        spectral_final=scale*np.sinh(lower+(upper-lower)*(index+fractions)/intervals))


def admissible(points,weights,lower_exclusive):
    return np.asarray(points)@np.asarray(weights)>lower_exclusive


def sobol_rectangle(domains,counts,seed,weights,lower_exclusive,scale=.18,draw_power=12):
    bounds=np.arcsinh(np.asarray(domains)/scale)
    unit=qmc.Sobol(d=len(domains),scramble=True,seed=seed).random_base2(draw_power)
    raw=scale*np.sinh(bounds[:,0]+unit*(bounds[:,1]-bounds[:,0]))
    mask=admissible(raw,weights,lower_exclusive)
    accepted=raw[mask]; needed=sum(counts.values())
    if len(accepted)<needed: raise ValueError('Fixed Sobol draw has insufficient admissible points')
    result={}; offset=0
    for role,count in counts.items(): result[role]=accepted[offset:offset+count]; offset+=count
    return result,dict(draws=len(raw),rejected=int((~mask).sum()),accepted_available=len(accepted),
                       selected=needed,selected_stream_indices=np.flatnonzero(mask)[:needed].tolist())


def rectangle_boundary_anchors(domains,weights,lower_exclusive,scale=.18,margin=1e-6):
    """Six unique anchors per edge; linear constraint defines valid edge segments."""
    bounds=np.asarray(domains,dtype=float); weights=np.asarray(weights,dtype=float)
    if bounds.shape!=(2,2) or weights.shape!=(2,): raise ValueError('Two-dimensional boundary sampler required')
    rows=[]
    for fixed,side,count,cut in [(0,0,6,'none'),(1,1,6,'none'),(0,1,7,'last'),(1,0,8,'ends')]:
        free=1-fixed; fixed_value=bounds[fixed,side]; low,high=bounds[free]
        if weights[free]>0: low=max(low,(lower_exclusive-weights[fixed]*fixed_value+margin)/weights[free])
        elif weights[free]<0: high=min(high,(lower_exclusive-weights[fixed]*fixed_value+margin)/weights[free])
        elif weights[fixed]*fixed_value<=lower_exclusive: raise ValueError('No admissible edge')
        if low>=high: raise ValueError('Empty admissible edge interval')
        values=warped_interval([low,high],count,scale)
        if cut=='last': values=values[:-1]
        if cut=='ends': values=values[1:-1]
        points=np.empty((len(values),2)); points[:,fixed]=fixed_value; points[:,free]=values; rows.extend(points)
    result=np.asarray(rows)
    if len(result)!=24 or len(np.unique(result,axis=0))!=24 or not np.all(admissible(result,weights,lower_exclusive)):
        raise ValueError('Invalid boundary-anchor design')
    return result
