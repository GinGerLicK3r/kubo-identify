"""Independent integrated frozen-fit check, with independent h and mesh refinement."""
import json
from pathlib import Path
import numpy as np
from run_dc_kubo_qpair import evaluate,out
frozen=json.loads(Path('workflow/work/DC_KUBO_QPAIR/fit-01/frozen.json').read_text())
results={}
for n,h in [(24,.012),(48,.012),(48,.006),(72,.006),(72,.003)]:
    mesh=2*np.pi*(np.arange(n)+.31)/n
    k=np.stack(np.meshgrid(mesh,mesh,indexing='ij'),-1).reshape(-1,2)
    total=np.zeros((2,3),complex)
    for block in np.array_split(k,int(np.ceil(len(k)/40))):
        dirs=[np.tile(d,(len(block),1)) for d in ([1.,0.],[.6,.8],[0.,1.])]
        y,x=evaluate(813,block,*dirs,h)
        pred=x[:,:,frozen['ids']]@frozen['weights']
        total+=np.stack([y.sum(axis=0),pred.sum(axis=0)])
    total/=len(k)
    results[f'{n},{h}']=dict(label_real=total[0].real.tolist(),imag=total[0].imag.tolist(),max_model_difference=float(np.max(abs(total[0]-total[1]))))
    (out/'integrals.json').write_text(json.dumps(results,indent=2))
    print(n,h,total[0],flush=True)
