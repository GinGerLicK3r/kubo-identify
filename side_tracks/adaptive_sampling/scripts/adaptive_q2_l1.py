"""Fresh acquisition using minimum-L1 for both final and committee fits."""
import numpy as np
import adaptive_q2_sampling as pilot
from refit_q2_sampling_l1 import solve
original_pool=pilot.make_pool
def fresh_pool(seed,regime,n=pilot.NPOOL,test=False):
    return original_pool(seed+50000,regime,n,test)
def l1fit(A,y):
    w,status=solve(A,y)
    if w is None:raise RuntimeError('L1 acquisition solve failed: '+status)
    return w,float(np.linalg.norm(A@w-y)/max(np.linalg.norm(y),1e-15))
pilot.make_pool=fresh_pool
pilot.fit=l1fit
pilot.BUDGETS=[32,64,96,128,160,192,224,256]
if __name__=='__main__':pilot.main()
