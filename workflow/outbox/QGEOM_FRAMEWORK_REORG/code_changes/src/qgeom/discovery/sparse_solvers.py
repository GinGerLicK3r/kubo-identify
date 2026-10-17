"""Source-agnostic 12-column regression; no Hamiltonian or geometry imports."""
import numpy as np


def kkt(g,v,b,lam):
    grad=g@b-v;active=b!=0
    residual=np.where(active,np.abs(grad+lam*np.sign(b)),np.maximum(np.abs(grad)-lam,0))
    return float(residual.max())


def lasso(g,v,lam,start,tol,max_sweeps,polish_every):
    """Cyclic Gram coordinate descent with same-orthant active-set acceleration.

    Each acceleration solves the current fixed-sign quadratic, accepts only
    objective decrease, and crosses at most to the first zero. Global KKT is
    required; the active set never uses feature names or source information.
    """
    b=start.copy();denom=max(float(np.max(np.abs(v))),lam,1e-30);polishes=0
    objective=lambda q:float(0.5*q@g@q-v@q+lam*np.abs(q).sum())
    for sweep in range(max_sweeps+1):
        residual=kkt(g,v,b,lam)
        if residual/denom<=tol:
            return dict(scaled_coefficients=b.tolist(),support=np.flatnonzero(b!=0).tolist(),
                sweeps=sweep,active_set_solves=polishes,kkt_absolute=residual,kkt_denominator=denom,
                kkt_normalized=residual/denom,converged=True)
        if sweep==max_sweeps:break
        for j in range(len(b)):
            rho=v[j]-g[j]@b+g[j,j]*b[j]
            b[j]=np.sign(rho)*max(abs(rho)-lam,0)/g[j,j]
        if (sweep+1)%polish_every==0:
            ids=np.flatnonzero(b!=0)
            if len(ids):
                candidate=np.zeros_like(b)
                candidate[ids]=np.linalg.solve(g[np.ix_(ids,ids)],v[ids]-lam*np.sign(b[ids]));polishes+=1
                crossing=ids[candidate[ids]*b[ids]<=0]
                if len(crossing):
                    ratios=b[crossing]/(b[crossing]-candidate[crossing]);t=float(ratios.min())
                    candidate=b+t*(candidate-b)
                    candidate[crossing[np.abs(ratios-t)<=1e-14]]=0
                if objective(candidate)<=objective(b)+1e-15*max(1,abs(objective(b))):b=candidate
    return dict(scaled_coefficients=b.tolist(),support=np.flatnonzero(b!=0).tolist(),sweeps=max_sweeps,
        active_set_solves=polishes,kkt_absolute=residual,kkt_denominator=denom,kkt_normalized=residual/denom,converged=False)


def regress(z,y,columns):
    design=z[:,columns];b,residual,rank,sv=np.linalg.lstsq(design,y,rcond=1e-12)
    full=np.zeros(z.shape[1]);full[columns]=b;pred=design@b
    denom=float(np.linalg.norm(design,'fro')*(np.linalg.norm(pred)+np.linalg.norm(y)))
    return dict(scaled_coefficients=full.tolist(),support=list(columns),rank=int(rank),singular_values=sv.tolist(),
        condition_number=float(sv[0]/sv[-1]) if sv[-1]>0 else None,
        stationarity=float(np.linalg.norm(design.T@(pred-y))/max(denom,1e-30)),stationarity_denominator=denom,
        residual_sums=residual.tolist(),rcond=1e-12)


def select(refits,tie_tolerance):
    acceptable=[r for r in refits if r['acceptable']]
    if not acceptable:return None
    size=min(len(r['support']) for r in acceptable);candidates=[r for r in acceptable if len(r['support'])==size]
    best=min(r['validation_aggregate'] for r in candidates)
    tied=[r for r in candidates if r['validation_aggregate']<=best+tie_tolerance]
    return max(tied,key=lambda r:r['first_lambda'])
