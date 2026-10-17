"""NN002 controlled Hamiltonians; labels use only the existing matrix Kubo path.

Eigenvectors are reused under scalar-I shifts and positive constant scaling.
Every case checks the eigenvalue equation for its actual Hamiltonian. No target
geometric identity is used to produce a label. Geometry is computed once per
family from numerical projectors, and validated against retained geometry where
available. Full labels and base eigenvectors are retained for replay.
"""
import json
import numpy as np
from qgeom.core.two_band import matrix
from qgeom.benchmarks.q1_two_band.q1_neural_data import analytic_geometry
import qgeom.benchmarks.q1_two_band.q1_kernel as kernel; import qgeom.benchmarks.q1_two_band.q1_geometry as geometry
from qgeom.core.domain import periodic_grid


def matrices(x,y,p):
    s,tx,ty,u,v,m,zx,zy,zm,a,b,c=(p[k] for k in ('s','tx','ty','u','v','m','zx','zy','zm','a','b','c'))
    sx,sy,sp,sm=np.sin(x),np.sin(y),np.sin(x+y),np.sin(x-y)
    cx,cy,cp,cm=np.cos(x),np.cos(y),np.cos(x+y),np.cos(x-y)
    return dict(H=matrix(a*sx+b*sy+c*sp,s*(tx*sx+u*sp),s*(ty*sy+v*sm),s*(m+zx*cx+zy*cy+zm*cp)),
        Jx=matrix(a*cx+c*cp,s*(tx*cx+u*cp),s*v*cm,s*(-zx*sx-zm*sp)),
        Jy=matrix(b*cy+c*cp,s*u*cp,s*(ty*cy-v*cm),s*(-zy*sy-zm*sp)),
        Hxx=matrix(-a*sx-c*sp,s*(-tx*sx-u*sp),-s*v*sm,s*(-zx*cx-zm*cp)),
        Hxy=matrix(-c*sp,-s*u*sp,s*v*sm,-s*zm*cp))


class Data:
    def __init__(self,owner):
        self.o=owner;self.cfg=owner.cfg;self.bases={};self.samples={};self.indices={}
        self.cache=owner.work/'cache';self.cache.mkdir(exist_ok=True)

    def compare(self,name,a,b,limit=1e-10):
        scale=max(1.,float(np.max(np.abs(a))),float(np.max(np.abs(b))))
        self.o.check(name,float(np.max(np.abs(a-b)))/scale,limit)

    def base(self,fam,n):
        key=(fam['family_id'],n)
        if key in self.bases:return self.bases[key]
        self.o.context=dict(family_id=fam['family_id'],N=n)
        x,y=periodic_grid(n);p=dict(**fam['parameters'],s=1.,a=0.,b=0.,c=0.)
        mat=matrices(x,y,p);e,u=np.linalg.eigh(mat['H']);self.o.m['eigensolves']+=1
        self.compare('base_eigenpair',mat['H']@u,u*e[...,None,:])
        self.compare('base_orthonormality',kernel.dagger(u)@u,np.eye(2))
        fd=geometry.evaluate(u,2*np.pi/n);fd['dygxx']=geometry.difference(fd['gxx'],2*np.pi/n,1)
        diag=analytic_geometry(x,y,p);errors={}
        for name in ('gxy','gxx','dgxy','dygxx'):
            self.compare(name+'_imaginary',fd[name],fd[name].real)
            norm=float(np.linalg.norm(diag[name]));rms=norm/n
            err=float(np.linalg.norm(fd[name]-diag[name])/norm) if norm else None
            errors[name]=err
            if rms>1e-12:self.o.check(name+'_relative',err,.0075*(256/n)**2)
            else:self.o.check(name+'_absolute',float(np.max(np.abs(fd[name]-diag[name]))),1e-10)
        basis=np.stack([fd[k].real for k in ('gxy','gxx','dgxy','dygxx')],axis=-1).reshape(-1,4)
        if n==256 and fam.get('historical_geometry'):
            old=self.o.root/f"workflow/work/Q1_2B_NN001/cache/{fam['historical_geometry']}/arrays.npz"
            with np.load(old,allow_pickle=False) as f:cached=f['geometry']
            self.compare('geometry_matches_valid_cache',basis,cached)
            basis=cached
            self.o.m['geometry_cache_reuses']+=1
        b=dict(x=x,y=y,energies=e,vectors=u,geometry=basis,errors=errors)
        self.bases[key]=b
        if n==256:
            np.savez_compressed(self.cache/f"{fam['family_id']}_base.npz",energies=e,vectors=u,geometry=basis)
            self.o.m['families'][fam['family_id']]=dict(geometry_errors=errors,role=fam['role'])
        return b

    def refine(self,fam):
        fine=self.base(fam,256);coarse=self.base(fam,128)
        self.o.context=dict(family_id=fam['family_id'],diagnostic='N128_to_N256')
        for name in fine['errors']:
            ratio=fine['errors'][name]/coarse['errors'][name]
            self.o.check(name+'_refinement_ratio',ratio,self.cfg['tolerances']['refinement_ratio_max'])
        # Phase invariance uses projectors and direct matrix contractions.
        rng=np.random.default_rng(9123)
        phase=np.exp(1j*rng.uniform(-np.pi,np.pi,size=coarse['energies'].shape))
        rotated=coarse['vectors']*phase[...,None,:]
        self.compare('gauge_projector',kernel.projector(rotated[..., :,0]),kernel.projector(coarse['vectors'][..., :,0]))
        p=dict(**fam['parameters'],s=1.,a=.16,b=-.14,c=.08)
        mat=matrices(coarse['x'],coarse['y'],p)
        shift=p['a']*np.sin(coarse['x'])+p['b']*np.sin(coarse['y'])+p['c']*np.sin(coarse['x']+coarse['y'])
        mat.update(energies=coarse['energies']+shift[...,None],vectors=coarse['vectors'])
        a=kernel.direct_derivative(mat)['Y_K'];mat['vectors']=rotated
        self.compare('gauge_label',a,kernel.direct_derivative(mat)['Y_K'])
        self.o.m['gauge_diagnostics']+=1

    def retain(self,c,arrays):
        group=c.get('family_id',c['case_id'])
        if group not in self.indices:
            rng=np.random.default_rng(self.cfg['sample_seed']+sum(ord(x) for x in group))
            self.indices[group]=rng.permutation(65536)[:1024]
        idx=self.indices[group]
        self.samples[c['case_id']]={k:v[idx].copy() for k,v in arrays.items()}
        self.samples[c['case_id']]['indices']=idx.copy()
        np.savez_compressed(self.cache/(c['case_id']+'_samples.npz'),**self.samples[c['case_id']])
        return arrays

    def reused(self,c):
        self.o.context=dict(case_id=c['case_id'],role=c['role'])
        path=self.o.root/c['cache'];meta=json.loads(path.with_name('metadata.json').read_text())
        assert meta['provenance']['parameters']==c['parameters'] and meta['provenance']['N']==256
        for path0,h in meta['provenance']['producing_sha256'].items():assert self.o.sha(self.o.root/path0)==h
        assert all(q['status']=='PASS' for q in meta['checks'])
        with np.load(path,allow_pickle=False) as f:arrays={k:f[k] for k in ('raw','geometry','label')}
        assert all(np.all(np.isfinite(a)) for a in arrays.values())
        self.o.m['cache_reuses']+=1
        self.o.m['data_cases'][c['case_id']]=dict(role=c['role'],reused=True,rows=65536,cache=c['cache'],sha256=self.o.sha(path))
        return self.retain(c,arrays)

    def new(self,c,fam):
        b=self.base(fam,256);self.o.context=dict(case_id=c['case_id'],role=c['role'])
        p=c['parameters'];x,y=b['x'],b['y'];mat=matrices(x,y,p)
        scalar=p['a']*np.sin(x)+p['b']*np.sin(y)+p['c']*np.sin(x+y)
        e=p['s']*b['energies']+scalar[...,None];u=b['vectors'];mat.update(energies=e,vectors=u)
        self.compare('case_eigenpair',mat['H']@u,u*e[...,None,:])
        gap=e[...,1]-e[...,0]
        self.o.check('safe_gap',.5-float(gap.min()),0)
        self.o.check('occupied_below_mu',float(e[...,0].max()),0,strict=True)
        self.o.check('empty_above_mu',-float(e[...,1].min()),0,strict=True)
        direct=kernel.direct_derivative(mat);ss=kernel.spectral_sums(mat)
        self.o.m['kubo_case_evaluations']+=1
        self.compare('Fxy_trace',direct['Fxy'],direct['Txy']);self.compare('Fyx_trace',direct['Fyx'],direct['Tyx'])
        self.compare('F_conjugate',direct['Fxy'],direct['Fyx'].conj())
        self.compare('label_imaginary',direct['Y_K'],direct['Y_K'].real)
        self.compare('scalar_velocity_x',ss['Sx'],2*(p['a']*np.cos(x)+p['c']*np.cos(x+y)))
        self.compare('scalar_velocity_y',ss['Sy'],2*(p['b']*np.cos(y)+p['c']*np.cos(x+y)))
        raw=np.stack((gap,ss['Sx'].real,ss['Sy'].real),axis=-1).reshape(-1,3)
        arrays=dict(raw=raw,geometry=b['geometry'],label=direct['Y_K'].reshape(-1))
        for name,a in arrays.items():self.o.check(name+'_finite',int(not np.all(np.isfinite(a))),0)
        label_path=self.cache/(c['case_id']+'_label.npz')
        np.savez_compressed(label_path,label=arrays['label'])
        self.o.m['data_cases'][c['case_id']]=dict(role=c['role'],reused=False,rows=65536,min_gap=float(gap.min()),
            occupied_max=float(e[...,0].max()),empty_min=float(e[...,1].min()),label_path=str(label_path.relative_to(self.o.root)))
        return self.retain(c,arrays)

    def full(self,c):
        """Replay retained arrays without another diagonalization or label solve."""
        if 'cache' in c:
            with np.load(self.o.root/c['cache'],allow_pickle=False) as f:return {k:f[k] for k in ('raw','geometry','label')}
        b=self.bases[(c['family_id'],256)];p=c['parameters'];x,y=b['x'],b['y']
        # These independently checked spectral derivatives are exact for d0 I.
        raw=np.stack((p['s']*(b['energies'][...,1]-b['energies'][...,0]),
            2*(p['a']*np.cos(x)+p['c']*np.cos(x+y)),2*(p['b']*np.cos(y)+p['c']*np.cos(x+y))),axis=-1).reshape(-1,3)
        with np.load(self.cache/(c['case_id']+'_label.npz'),allow_pickle=False) as f:label=f['label']
        return dict(raw=raw,geometry=b['geometry'],label=label)
