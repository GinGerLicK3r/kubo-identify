"""DC relaxation-time anomalous-velocity sector, dimensionless directional tests."""
import os
import json
from pathlib import Path
import numpy as np
from qpair_stencil import quadratic_coefficients

assert os.environ['QGEOM_TASK_ID']=='DC_QPAIR_AV'
rng=np.random.default_rng(721)
# Signed pair amplitudes A,B include Berry curvature, f' and field/velocity contractions.
# u,w are the projections of the band velocity along the two wavevector directions.
a,b,u,w=rng.uniform(-1,1,(4,480))
tau=rng.uniform(.45,1.5,480)
def label(s,t):
    return a/(1+1j*tau*s*u)+b/(1+1j*tau*t*w)
def stencil(h):
    return np.stack(quadratic_coefficients(label,h),axis=1).real
target=(4*stencil(.005)-stencil(.01))/3
columns=[]; names=[]
for amp,name in [(a,'A'),(b,'B'),(a+b,'A+B')]:
    for power in range(4):
        for i in range(3):
            columns.append(amp*tau**power*u**i*w**(2-i))
            names.append(f'{name} tau^{power} u^{i} w^{2-i}')
X=np.stack(columns,axis=1)
keep=[]
for j in range(X.shape[1]):
    if np.linalg.matrix_rank(X[:320,keep+[j]])>len(keep):keep.append(j)
D=X[:,keep]
scale=np.sqrt(np.mean(D[:320]**2,axis=0))
Z=D/scale
fits=[]
for i in range(3):
    weights=np.linalg.lstsq(Z[:320],target[:320,i],rcond=None)[0]
    ids=np.where(np.abs(weights)>max(1e-8,1e-7*max(abs(weights))))[0]
    coef=np.linalg.lstsq(D[:320,ids],target[:320,i],rcond=None)[0]
    err=D[320:,ids]@coef-target[320:,i]
    fits.append(dict(terms=[names[keep[j]] for j in ids],weights=coef.tolist(),test_max_abs=float(max(abs(err)))))
result=dict(listed=len(names),rank=len(keep),fits=fits)
print(result)
Path(os.environ['QGEOM_OUTPUT_DIR'],'fits.json').write_text(json.dumps(result,indent=2))
