"""Regularized retarded scalar-potential Kubo response. Positive charge, hbar=1.
All orbitals at a common position. Straight-bond Peierls current vertex.
Pointwise tests are for one Bloch-loop routing. Input fields longitudinal.
"""
import os
import json
from pathlib import Path
import numpy as np

assert os.environ['QGEOM_TASK_ID'] in ('DC_KUBO_QPAIR','DC_QPAIR_BZ')
out=Path(os.environ['QGEOM_OUTPUT_DIR'])
eye=np.eye(3)
hops=np.array([[1,0],[0,1],[1,1],[2,-1]])
axis=np.arange(-2,3)
nodes=np.array(np.meshgrid(axis,axis,indexing='ij')).reshape(2,-1).T
weights=np.linalg.inv(np.vander(axis,5,increasing=True).T)
extract=np.stack([np.outer(weights[:,i],weights[:,j]).ravel() for i,j in [(3,1),(2,2),(1,3)]])
eta=.35
def model(seed):
    rng=np.random.default_rng(seed)
    h=.16*(rng.normal(size=(4,3,3))+1j*rng.normal(size=(4,3,3)))
    return h,np.diag([-1.,.1,1.2])

def evaluate(seed,k,u,v,a,h):
    hop,onsite=model(seed)
    ns=len(k)
    def flatten(x):return x.reshape(-1,2)
    k0=flatten(np.broadcast_to(k[:,None,:],(ns,25,2)))
    s=flatten(h*nodes[None,:,0,None]*u[:,None,:])
    t=flatten(h*nodes[None,:,1,None]*v[:,None,:])
    def bands(k):
        phase=np.exp(1j*k@hops.T)
        fwd=np.einsum('pr,rij->pij',phase,hop)
        H=onsite+fwd+fwd.conj().swapaxes(-1,-2)
        e,V=np.linalg.eigh(H)
        f=1/(1+np.exp(e/.4))
        rho=(V*f[:,None,:])@V.conj().swapaxes(-1,-2)
        return H,e,V,f,rho
    start=bands(k0); end=bands(k0+s+t)
    Q=s+t
    phase=np.exp(1j*(k0+Q/2)@hops.T)*np.sinc((Q@hops.T)/(2*np.pi))
    proj=np.repeat(a,25,axis=0)@hops.T
    fwd=np.einsum('pr,rij->pij',1j*phase*proj,hop)
    J=fwd+fwd.conj().swapaxes(-1,-2)
    def resolvent(L,R,z,b):
        # Row-major vectorization of z M - H_L M + M H_R.
        op=(z*np.eye(9)-np.einsum('pij,ab->piajb',L[0],eye).reshape(-1,9,9)
            +np.einsum('ij,pba->piajb',eye,R[0]).reshape(-1,9,9))
        return np.linalg.solve(op,b.reshape(-1,9,1)).reshape(-1,3,3)
    def adj(V):return V.conj().swapaxes(-1,-2)
    rhs=np.zeros_like(J)
    features=[]
    for shift in (s,t):
        mid=bands(k0+shift)
        rhs+=resolvent(mid,start,1j*eta,start[4]-mid[4])-resolvent(end,mid,1j*eta,mid[4]-end[4])
        # Each ordered path contains two first-order coherences. Pool both photon
        # orderings later. Orbital label above never uses the overlap products.
        cycle=(adj(start[2])@J@end[2]).transpose(0,2,1)[:, :,None,:]*(adj(end[2])@mid[2])[:,:,:,None]*(adj(mid[2])@start[2])[:,None,:,:]
        eA,eB,eC=end[1][:,:,None,None],mid[1][:,None,:,None],start[1][:,None,None,:]
        fA,fB,fC=end[3][:,:,None,None],mid[3][:,None,:,None],start[3][:,None,None,:]
        outer=2j*eta-eA+eC
        blocks=[]
        for numer,inner in [(fC-fB,1j*eta-eB+eC),(fB-fA,1j*eta-eA+eB)]:
            for power in (1,0,2): # standard and distractor propagator powers
                term=cycle*numer/(outer*inner**power)
                blocks.append(np.sum(term,axis=(1,2,3)))
        features.append(np.stack(blocks,axis=-1))
    M=resolvent(end,start,2j*eta,rhs)
    label=np.einsum('pij,pji->p',J,M)
    cols=sum(features)
    # Additional candidate shapes with smooth energy prefactors; duplicates
    # include the input sum. All use the same real scalar coefficients.
    gap=(end[1][:,-1]-start[1][:,0])[:,None]
    cols=np.column_stack([cols,cols*gap,cols*gap**2,cols[:,:3]+cols[:,3:]])
    def jets(vals):
        return -np.einsum('ij,njk->nik',extract,vals.reshape(ns,25,-1))/h**4
    return jets(label)[:,:,0],jets(cols)

def batch(seeds,n,h):
    X=[];Y=[]
    for seed in seeds:
        rng=np.random.default_rng(seed+331)
        k=rng.uniform(-np.pi,np.pi,(n,2))
        directions=rng.uniform(0,2*np.pi,(3,n))
        u,v,a=np.stack((np.cos(directions),np.sin(directions)),axis=-1)
        y,x=evaluate(seed,k,u,v,a,h)
        Y.append(y);X.append(x)
    return np.concatenate(X),np.concatenate(Y)

def real(x):return np.concatenate([x.real,x.imag])
if __name__=='__main__':
    X,Y=batch(range(501,505),12,.025)
    x=real(X.reshape(-1,X.shape[-1]));y=real(Y.ravel())
    scale=np.linalg.norm(x,axis=0);z=x/scale
    keep=[]
    for j in range(z.shape[1]):
        if np.linalg.matrix_rank(z[:,keep+[j]],tol=1e-7)>len(keep):keep.append(j)
    c=np.linalg.lstsq(z[:,keep],y,rcond=1e-9)[0]
    ids=np.array(keep)[abs(c)>max(abs(c))*1e-6]
    w=np.linalg.lstsq(x[:,ids],y,rcond=None)[0]
    (out/'frozen.json').write_text(json.dumps(dict(columns=21,rank=len(keep),ids=ids.tolist(),weights=w.tolist())))
    X,Y=batch(range(610,613),10,.025)
    X2,Y2=batch(range(610,613),10,.0125)
    pred=X[:,:,ids]@w
    def rel(a,b):return (np.linalg.norm(a-b,axis=0)/np.linalg.norm(b,axis=0)).tolist()
    result=dict(sectors=['q1^2','q1*q2','q2^2'],relative_fit_error=rel(pred,Y),relative_step_change=rel(Y,Y2),heldout_norm=np.linalg.norm(Y,axis=0).tolist())
    np.savez(out/'heldout.npz',labels=Y,fine_labels=Y2,prediction=pred)
    (out/'test.json').write_text(json.dumps(result,indent=2))
    print(keep,ids,w,result)
