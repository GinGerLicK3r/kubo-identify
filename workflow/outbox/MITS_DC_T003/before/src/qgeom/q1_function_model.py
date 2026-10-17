"""Free spectral functions: convex tensor splines and a bounded spline MultKAN.

No geometric identity, source coefficients or inverse-gap feature is present.
The local MultKAN has 8 summed edge-function subnodes, tanh bounds, 4 direct
nodes and 2 products, then a spline-edge readout to four coefficients.
"""
import numpy as np
from scipy.interpolate import BSpline
from scipy import linalg
import torch
from torch import nn


def knots(count,degree=3):
    return np.r_[np.full(degree+1,-1.),np.linspace(-1.,1.,count-degree+1)[1:-1],np.full(degree+1,1.)]

def numpy_basis(z,counts=(8,4,4)):
    parts=[BSpline(knots(c),np.eye(c),3,extrapolate=True)(z[:,j]) for j,c in enumerate(counts)]
    return np.einsum('ni,nj,nk->nijk',*parts).reshape(len(z),-1)

def torch_basis(x,k,degree=3):
    # Endpoints are approached from inside; the residual linear edge remains
    # defined outside. Domain-clipping fractions are always reported.
    xx=x.clamp(-1.,1.-1e-12).unsqueeze(-1)
    b=((xx>=k[:-1]) & (xx<k[1:])).to(x.dtype)
    for d in range(1,degree+1):
        n=len(k)-d-1
        da=k[d:d+n]-k[:n];db=k[d+1:d+1+n]-k[1:1+n]
        left=(xx-k[:n])/torch.where(da==0,torch.ones_like(da),da)
        right=(k[d+1:d+1+n]-xx)/torch.where(db==0,torch.ones_like(db),db)
        b=left*b[...,:n]*(da!=0)+right*b[...,1:n+1]*(db!=0)
    return b

class EdgeLayer(nn.Module):
    def __init__(self,inputs,outputs,count=8):
        super().__init__();self.register_buffer('knots',torch.tensor(knots(count),dtype=torch.float64))
        self.spline=nn.Parameter(torch.randn(inputs,outputs,count,dtype=torch.float64)*.025/np.sqrt(inputs))
        self.linear=nn.Parameter(torch.randn(inputs,outputs,dtype=torch.float64)*.3/np.sqrt(inputs))
        self.bias=nn.Parameter(torch.zeros(outputs,dtype=torch.float64))
    def forward(self,x):
        b=torch_basis(x,self.knots)
        return torch.einsum('nik,iok->no',b,self.spline)+x@self.linear+self.bias

class MultKAN(nn.Module):
    def __init__(self):
        super().__init__();self.first=EdgeLayer(3,8);self.last=EdgeLayer(6,4)
    def forward(self,z):
        h=torch.tanh(self.first(z))
        nodes=torch.cat((h[:,:4],h[:,4:5]*h[:,5:6],h[:,6:7]*h[:,7:8]),dim=1)
        return self.last(nodes)
    def regularization(self):
        rough=sum(torch.mean(torch.diff(layer.spline,n=2,dim=-1)**2) for layer in (self.first,self.last))
        size=sum(torch.mean(p*p) for p in self.parameters())
        return 1e-6*rough+1e-8*size

def fit_scales(samples,cases,n):
    arr={key:np.concatenate([samples[c['case_id']][key][:n] for c in cases]) for key in ('raw','geometry','label')}
    lo=arr['raw'].min(axis=0);hi=arr['raw'].max(axis=0)
    return dict(center=((hi+lo)/2).tolist(),radius=((hi-lo)*.55).tolist(),
        geometry_rms=np.sqrt(np.mean(arr['geometry']**2,axis=0)).tolist(),
        target_rms=float(np.sqrt(np.mean(arr['label'].real**2))),training_cases=[c['case_id'] for c in cases],rows=len(arr['raw']))

def normalized(arr,scales,n=None):
    raw=arr['raw'][:n];geom=arr['geometry'][:n];label=arr['label'][:n].real
    return ((raw-np.asarray(scales['center']))/scales['radius'],geom/np.asarray(scales['geometry_rms']),label/scales['target_rms'])

def pairs_for(cases,pair_names):
    groups={}
    for c in cases:
        if 'tilt' in c:groups.setdefault((c['family_id'],c['scale_index']),{})[c['tilt']]=c['case_id']
    return [(g[p],g[m]) for g in groups.values() for p,m in pair_names if p in g and m in g]

def make_training(samples,cases,scales,n,pairs):
    zs=[];gs=[];ys=[];rms=[];offset={}
    for c in cases:
        cid=c['case_id'];offset[cid]=len(zs)*n
        z,g,y=normalized(samples[cid],scales,n);zs.append(z);gs.append(g);ys.append(y)
        rms.append(np.full(n,np.sqrt(np.mean(y*y))))
    z=np.concatenate(zs);g=np.concatenate(gs);y=np.concatenate(ys);r=np.concatenate(rms)
    pi=[];mi=[];pr=[]
    for plus,minus in pairs:
        assert np.array_equal(samples[plus]['indices'][:n],samples[minus]['indices'][:n])
        ip=offset[plus]+np.arange(n);im=offset[minus]+np.arange(n)
        d=y[ip]-y[im];scale=float(np.sqrt(np.mean(d*d)));assert scale>1e-12
        pi.append(ip);mi.append(im);pr.append(np.full(n,scale))
    return dict(z=z,g=g,y=y,rms=r,plus=np.concatenate(pi),minus=np.concatenate(mi),pair_rms=np.concatenate(pr),offset=offset)

def smoothness_matrix(counts):
    q=int(np.prod(counts));p=np.zeros((q,q))
    for axis,count in enumerate(counts):
        d=np.diff(np.eye(count),n=2,axis=0);operator=np.ones((1,1))
        for j,c in enumerate(counts):operator=np.kron(operator,d if j==axis else np.eye(c))
        p+=operator.T@operator
    return linalg.block_diag(p,p,p,p)

def fit_splines(train,cfg):
    counts=cfg['basis_counts'];b=numpy_basis(train['z'],counts)
    x=np.einsum('ia,im->iam',train['g'],b).reshape(len(b),-1)
    xm=x/train['rms'][:,None];ym=train['y']/train['rms']
    xp=(x[train['plus']]-x[train['minus']])/train['pair_rms'][:,None]
    yp=(train['y'][train['plus']]-train['y'][train['minus']])/train['pair_rms']
    gram=xm.T@xm/len(xm)+xp.T@xp/len(xp);rhs=xm.T@ym/len(xm)+xp.T@yp/len(xp)
    eig=linalg.eigvalsh(gram);top=float(eig[-1]);threshold=top*1e-10
    rank=int(np.sum(eig>threshold));condition=float(top/eig[0]) if eig[0]>0 else None
    penalty=smoothness_matrix(counts);scale=float(np.trace(gram)/np.trace(penalty));floor=cfg['ridge_floor']*float(np.trace(gram)/len(gram))
    models=[]
    for lam in cfg['smoothness_candidates']:
        system=gram+lam*scale*penalty+floor*np.eye(len(gram))
        beta=linalg.solve(system,rhs,assume_a='pos')
        stationarity=float(np.linalg.norm(system@beta-rhs)/max(np.linalg.norm(rhs),1e-30))
        models.append(dict(smoothness=lam,weights=beta.reshape(4,-1),stationarity=stationarity,
            training_main_mse=float(np.mean((xm@beta-ym)**2)),training_pair_mse=float(np.mean((xp@beta-yp)**2))))
    return models,dict(parameters=len(gram),unregularized_rank=rank,rank_relative_tolerance=1e-10,
        unregularized_condition=condition,eigenvalue_minimum=float(eig[0]),eigenvalue_maximum=top,
        note='Conditioning of the finite spline representation; regularization does not prove unique physical functions')

def coefficients(model,kind,raw,scales,counts=(8,4,4),chunk=4096):
    pieces=[];conversion=scales['target_rms']/np.asarray(scales['geometry_rms'])
    for start in range(0,len(raw),chunk):
        z=(raw[start:start+chunk]-np.asarray(scales['center']))/scales['radius']
        if kind=='spline': c=numpy_basis(z,counts)@model.T
        else:
            with torch.no_grad():c=model(torch.from_numpy(np.ascontiguousarray(z))).numpy()
        pieces.append(c*conversion)
    return np.concatenate(pieces)

def save_network(path,model):
    np.savez_compressed(path,**{k:v.detach().cpu().numpy() for k,v in model.state_dict().items()})

def load_network(path):
    model=MultKAN()
    with np.load(path,allow_pickle=False) as f:model.load_state_dict({k:torch.from_numpy(f[k].copy()) for k in f.files})
    return model.eval()
