"""Check reduced chart CSVs against independently solved orbital Liouville response."""
import os,json,csv
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from math import factorial
from pathlib import Path
import numpy as np
from reduce_dc_chart import ROOT,SECTORS
assert os.environ['QGEOM_TASK_ID']in ('DC_CHART_CHECK','DC_CHART_CURVED')
rows={}
for name in SECTORS:
    with (ROOT/(name+'_reduced.csv')).open() as f:
        rows[name]=[(r[0],*map(int,r[1:5]),r[5],int(r[6]),1j if r[7]=='i' else 1,r[8].split('*') if r[8] else [],float(Fraction(r[9]))) for r in list(csv.reader(f))[1:]]
def trial(seed,radius):
    rng=np.random.default_rng(seed)
    e=np.array([-1.1,.2,1.4])
    slopes=rng.normal(size=(2,3))*.4
    dirs={k:d for k,d in zip('uva',rng.normal(size=(3,2)))}
    mats=[]
    for _ in range(2):
        m=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));m=(m+m.conj().T)*.3
        mats.append(m)
    R,S=mats
    def expfun(M):
        val,V=np.linalg.eigh(M)
        return lambda x:(V*np.exp(-1j*x[...,None]*val)[...,None,:])@V.conj().T
    ex,ey=map(expfun,mats)
    phase=np.exp(2j*np.pi*np.arange(12)/12)
    ss,tt=np.meshgrid(radius*phase,radius*phase,indexing='ij');s=ss.ravel();t=tt.ravel()
    du=s[:,None]*dirs['u'];dv=t[:,None]*dirs['v'];Q=du+dv
    def jet(vals,i,j):
        return np.mean(vals/(s**i*t**j).reshape((-1,)+(1,)*(vals.ndim-1)),axis=0)
    curved=os.environ['QGEOM_TASK_ID']=='DC_CHART_CURVED'
    ang=np.array([.8,-.6])
    amps=np.array([.21,-.13,.29])*curved
    def energy_at(d):return e+d@slopes+np.expm1(d@ang)[:,None]*amps
    def system(d):
        x,y=d.T;U=ex(x)@ey(y);V=ey(-y)@ex(-x);E=energy_at(d)
        f=1/(1+np.exp(E/.4))
        return (U*E[:,None])@V,(U*f[:,None])@V,E,f
    start=system(Q*0);end=system(Q)
    J=0
    for x,w in zip(*np.polynomial.legendre.leggauss(5)):
        d=(1+x)/2*Q;k,l=d.T
        U=ex(k)@ey(l);V=ey(-l)@ex(-k)
        conn=dirs['a'][0]*ey(-l)@R@ey(l)+dirs['a'][1]*S
        E=energy_at(d)
        J+=w/2*U@(np.diag(dirs['a']@slopes)+np.exp(d@ang)[:,None,None]*np.diag(amps*(dirs['a']@ang))-1j*conn*(E[:,None,:]-E[:,:,None]))@V
    def solve(L,B,z,Y):
        I=np.eye(3)
        op=z*np.eye(9)-np.einsum('pij,ab->piajb',L,I).reshape(-1,9,9)+np.einsum('ij,pba->piajb',I,B).reshape(-1,9,9)
        return np.linalg.solve(op,Y.reshape(-1,9,1)).reshape(-1,3,3)
    rhs=0;weights={}
    for order,d in [('u',du),('v',dv)]:
        mid=system(d)
        rhs+=solve(mid[0],start[0],.35j,start[1]-mid[1])-solve(end[0],mid[0],.35j,mid[1]-end[1])
        A=end[2][:,:,None,None];B=mid[2][:,None,:,None];C=e[None,None,None,:]
        fa=end[3][:,:,None,None];fb=mid[3][:,None,:,None];fc=start[3][:,None,None,:]
        weight=((fc-fb)/(.35j-B+C)-(fb-fa)/(.35j-A+B))/(.7j-A+C)
        for i in range(4):
            for j in range(4-i+1):
                weights[order,i,j]=jet(weight,i,j)
    obs=np.einsum('pij,pji->p',J,solve(end[0],start[0],.7j,rhs))
    # Independent local geometric inputs, differentiated along y analytically.
    Ajet=[R]
    for n in range(1,6):Ajet.append(1j*(S@Ajet[-1]-Ajet[-1]@S)/n)
    def conn(d):
        T=np.array(Ajet)*dirs[d][0];T[0]+=dirs[d][1]*S;return T
    @lru_cache(None)
    def geom(token,idx):
        i,j=idx[int(token[1])],idx[int(token[2])]
        anc=conn('u')[0]
        if token[0]=='g':return abs(anc[i,j])**2
        if token[0]=='J':
            k=idx[int(token[3])];return anc[i,j]*anc[j,k]*anc[k,i]
        word=token.split(':')[1];z=conn(word[-1])[:,i,j]
        ds=word.split(' ')[0][2:] if word.startswith('D_') else ''
        if curved:
            anchor=conn('u')[:,i,j]
            def divide(a,b):
                v=np.zeros(len(a),complex)
                for n in range(len(a)):v[n]=(a[n]-sum(b[k]*v[n-k] for k in range(1,n+1)))/b[0]
                return v
            metric=np.convolve(anchor,anchor.conj())[:len(anchor)]
            pair=np.convolve(z,anchor.conj())[:len(anchor)]
            value=divide(pair,metric)
            for axis in reversed(ds):
                cc=conn(axis)
                da=dirs[axis][1]*np.arange(1,len(anchor))*anchor[1:]
                da-=1j*np.convolve(cc[:,i,i]-cc[:,j,j],anchor)[:len(da)]
                connection=divide(np.convolve(da,anchor.conj())[:len(da)],metric)
                value=dirs[axis][1]*np.arange(1,len(value))*value[1:]+np.convolve(connection,value)[:len(value)-1]
            return value[0]
        for axis in reversed(ds):
            cc=conn(axis); diff=cc[:,i,i]-cc[:,j,j]
            z=dirs[axis][1]*np.arange(1,len(z))*z[1:]-1j*np.convolve(diff,z)[:len(z)-1]
        return z[0]/anc[i,j]
    @lru_cache(None)
    def energy_factor(directions):
        return float(np.prod([dirs[d]@ang for d in directions]))
    results=[]
    for name,(m,n) in zip(SECTORS,[(3,1),(2,2),(1,3)]):
        pred=0j
        for first,i,j,al,be,en,N,ph,gg,coef in rows[name]:
            index,der=en.split(':')
            if not curved and len(der)>3:continue
            for idx in permutations(range(3),N):
                band=idx[int(index)]
                energy=e[band]
                if der:
                    directions=der[2:]
                    energy=(dirs[directions[0]]@slopes)[band] if len(directions)==1 else 0.
                    energy+=amps[band]*energy_factor(directions)
                val=coef*ph*energy*weights[first,i,j][idx[al],idx[be],idx[0]]
                for token in gg:val*=geom(token,idx)
                pred+=val
        ref=-jet(obs,m,n)
        results.append(dict(oracle=[ref.real,ref.imag],chart=[pred.real,pred.imag],relative=float(abs(pred-ref)/abs(ref))))
    return results
out=Path(os.environ['QGEOM_OUTPUT_DIR'])
result={str((seed,h)):trial(seed,h) for seed,h in [(713,.026),(713,.018),(814,.026),(915,.026)]}
(out/'verified.json').write_text(json.dumps(result,indent=2))
print({k:[r['relative'] for r in v] for k,v in result.items()})
