"""Generic continuous-domain validation."""
import numpy as np
def continuous_metrics(prediction,target,train_rms,tau=1e-6):
    p=np.asarray(prediction,dtype=float); c=np.asarray(target,dtype=float)
    if p.shape!=c.shape or p.ndim!=1 or not np.isfinite(c).all(): raise ValueError('Invalid coefficient metric arrays')
    finite=bool(np.isfinite(p).all())
    if not finite:
        return dict(finite=False,relative_l2=None,absolute_rms=None,pointwise_median=None,pointwise_q95=None,
                    pointwise_max=None,sign_violations=None,train_rms=float(train_rms),tau=tau)
    delta=np.abs(p-c); floor=tau*max(train_rms,1e-30)
    relative=delta/np.maximum(np.abs(c),floor)
    return dict(finite=True,relative_l2=float(np.linalg.norm(delta)/max(np.linalg.norm(c),1e-30)),
        absolute_rms=float(np.sqrt(np.mean(delta**2))),pointwise_median=float(np.median(relative)),
        pointwise_q95=float(np.quantile(relative,.95,method='linear')),pointwise_max=float(np.max(relative)),
        sign_violations=int(np.sum(((c>0)&(p<=0))|((c<0)&(p>=0)))),train_rms=float(train_rms),tau=tau)
