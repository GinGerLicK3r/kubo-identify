"""One accounted, frozen isospectral identifiability experiment."""
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import time
import traceback
import numpy as np
import qgeom.benchmarks.q1_two_band.q1_isospectral_model as model; import qgeom.benchmarks.q1_two_band.q1_kernel as kernel; import qgeom.benchmarks.q1_two_band.q1_geometry as geometry
from qgeom.core.domain import periodic_grid

ROOT=Path(__file__).resolve().parents[4]
TASK='Q1_2B_ID001'
WORK=ROOT/'workflow/work'/TASK

def read(p): return json.loads(p.read_text(encoding='utf-8'))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    os.replace(tmp,p)

def error(a,b):
    den=float(np.linalg.norm(b)); d=a-b
    return dict(relative_l2=float(np.linalg.norm(d)/den) if den else None,
        absolute_rms=float(np.sqrt(np.mean(np.abs(d)**2))),maximum_absolute=float(np.max(np.abs(d))))

def quantiles(v):
    return {k:float(x) for k,x in zip(['min','p01','p05','median','p95','p99','max'],
        np.quantile(v,[0,.01,.05,.5,.95,.99,1]))}

class Stop(RuntimeError): pass

class Evaluation:
    def __init__(self,output):
        self.output=Path(output);self.plan=read(WORK/'prepared_plan.json');self.cfg=self.plan['config']
        self.cache=WORK/'cache';self.cache.mkdir(exist_ok=True)
        self.started=time.perf_counter();self.context={};self.bases={}
        self.params={p['id']:p for p in self.cfg['textures']}
        self.m=dict(task_id=TASK,complete=False,stop_reason=None,checks=[],required_failures=[],
            geometry={},conditioning={},spectra={},fresh_cases={},main_eigensolves=0,
            implementation_eigensolves=0,kubo_case_evaluations=0,diagnostic_kubo_evaluations=0,
            formula_used_for_recovery=False,analytic_geometry_used_for_recovery=False,
            versions=dict(python=platform.python_version(),numpy=np.__version__),limits=self.cfg['limits'])

    def event(self,name,**extra):
        record=dict(utc=datetime.now(timezone.utc).isoformat(),event=name,
            seconds=time.perf_counter()-self.started,**extra)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(record)+'\n');f.flush();os.fsync(f.fileno())
        print(name,extra,flush=True)

    def check(self,name,value,limit):
        ok=bool(np.isfinite(value) and value<=limit)
        rec=dict(**self.context,name=name,value=float(value) if np.isfinite(value) else None,
            limit=float(limit),status='PASS' if ok else 'FAIL')
        self.m['checks'].append(rec)
        if not ok:
            self.m['required_failures'].append(rec)
            raise Stop('NUMERICAL_QUALITY_STOP: '+name)

    def compare(self,name,a,b,limit=1e-10):
        scale=max(1.,float(np.max(np.abs(a))),float(np.max(np.abs(b))))
        self.check(name,float(np.max(np.abs(a-b)))/scale,limit)

    def budget(self):
        if time.perf_counter()-self.started>=self.cfg['limits']['science_soft_seconds']:
            raise Stop('BUDGET_STOP')

    def integrity(self):
        assert os.environ.get('QGEOM_ACCOUNTED_RUN') and os.environ.get('QGEOM_TASK_ID')==TASK
        assert not (WORK/'events.jsonl').exists(), 'Existing scientific evidence; inspect instead of repeating'
        assert sha(ROOT/f'configs/{TASK}.json')==self.plan['config_sha256']
        for rel,h in self.plan['protected_sha256'].items(): assert sha(ROOT/rel)==h,rel
        for key in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
            assert os.environ[key]=='2',key
        sources=list((ROOT/'src/qgeom').glob('*.py'))+[ROOT/'tests/test_q1_identifiability.py',
            ROOT/'scripts/run_task.py',ROOT/'scripts/run_support.py',ROOT/'scripts/prepare_q1_identifiability.py',
            ROOT/f'configs/{TASK}.json',ROOT/f'workflow/inbox/{TASK}.md']
        manifest={p.relative_to(ROOT).as_posix():sha(p) for p in sources}
        for p in sources:
            dst=self.output/'executed_source'/p.relative_to(ROOT);dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(p,dst)
        write(self.output/'source_manifest.json',manifest)
        write(WORK/'evaluation_plan.json',dict(**self.plan,source_sha256=manifest))
        self.event('PLAN_FROZEN_BEFORE_DATA',sha256=sha(WORK/'evaluation_plan.json'))

    def primitives(self):
        self.context=dict(stage='matrix_implementation')
        x=np.linspace(-2.3,2.4,16);y=np.linspace(1.9,-1.7,16)
        p=self.params['I01'];s=self.cfg['spectra'][3];rc=self.cfg['r_coefficients']
        mat=lambda a,b:model.matrices(a,b,p,s,rc)
        b=mat(x,y);eps=1e-5
        xp,xm,yp,ym=mat(x+eps,y),mat(x-eps,y),mat(x,y+eps),mat(x,y-eps)
        for name,a,ref in [('Jx',(xp['H']-xm['H'])/(2*eps),b['Jx']),
            ('Jy',(yp['H']-ym['H'])/(2*eps),b['Jy']),
            ('Hxx',(xp['Jx']-xm['Jx'])/(2*eps),b['Hxx']),
            ('Hxy',(yp['Jx']-ym['Jx'])/(2*eps),b['Hxy'])]:
            self.compare(name+'_finite_difference',a,ref,self.cfg['tolerances']['derivative'])
        self.compare('periodic_H_x',mat(x+2*np.pi,y)['H'],b['H'])
        self.compare('periodic_H_y',mat(x,y+2*np.pi)['H'],b['H'])
        b['energies'],b['vectors']=np.linalg.eigh(b['H']);self.m['implementation_eigensolves']+=1
        direct=kernel.direct_derivative(b)['Y_K'];self.m['diagnostic_kubo_evaluations']+=1
        errors=[]
        for q in self.cfg['finite_q_steps']:
            values=[]
            for dq in (q,-q):
                shifted=mat(x+dq,y);e,u=np.linalg.eigh(shifted['H']);self.m['implementation_eigensolves']+=1
                midpoint=mat(x+dq/2,y)
                f=kernel.contractions(b['vectors'],u,midpoint['Jx'],midpoint['Jy'])
                den=(b['energies'][...,0]-e[...,1])**2
                values.append(dict(Gxy=f['Fxy']/den,Gyx=f['Fyx']/den))
            finite=kernel.kernel(*values)['KS']/(1j*q)
            err=error(finite,direct)['relative_l2'];errors.append(err)
            self.check('finite_q_'+str(q),err,self.cfg['tolerances']['finite_q'])
        self.m['finite_q_relative_errors']=errors

    def base(self,gid,n):
        key=(gid,n)
        if key in self.bases:return self.bases[key]
        self.budget();self.context=dict(geometry_id=gid,N=n)
        x,y=periodic_grid(n);p=self.params[gid];jets=model.texture(x,y,p)
        v=jets['n'];h=model.matrix(np.zeros_like(x),v[...,0],v[...,1],v[...,2])
        e,u=np.linalg.eigh(h);self.m['main_eigensolves']+=1
        self.compare('eigenpair',h@u,u*e[...,None,:]);self.compare('orthonormal',kernel.dagger(u)@u,np.eye(2))
        self.compare('unit_n',np.sum(v*v,axis=-1),np.ones_like(x))
        self.compare('base_spectrum',e,np.broadcast_to([-1.,1.],e.shape))
        g=geometry.evaluate(u,2*np.pi/n)
        dy=geometry.difference(g['gxx'],2*np.pi/n,1)
        rawg=np.stack([g['gxy'],g['gxx'],g['dgxy'],dy],axis=-1)
        self.compare('geometry_imaginary',rawg,rawg.real)
        num=rawg.real.reshape(-1,4);ana=model.analytic_geometry(jets).reshape(-1,4)
        errors=[]
        for i,name in enumerate(self.cfg['geometry']):
            er=error(num[:,i],ana[:,i])['relative_l2'];errors.append(er)
            self.check(name+'_FD_relative',er,self.cfg['tolerances']['geometry_relative']*(256/n)**2)
        b=dict(x=x,y=y,jets=jets,vectors=u,geometry=num,analytic=ana,errors=errors)
        self.bases[key]=b
        self.m['geometry'][gid+'_N'+str(n)]=dict(role=p['role'],relative_errors=errors)
        return b

    def refinement(self,gid):
        fine=self.base(gid,256);coarse=self.base(gid,128)
        self.context=dict(geometry_id=gid,stage='refinement')
        for i,name in enumerate(self.cfg['geometry']):
            self.check(name+'_refinement_ratio',fine['errors'][i]/coarse['errors'][i],self.cfg['tolerances']['refinement_ratio_max'])

    def label(self,gid,s,diagnostic=False):
        b=self.base(gid,256);self.context=dict(geometry_id=gid,spectrum_id=s['id'],stage='Kubo')
        p=self.params[gid];x,y=b['x'],b['y'];sp=model.spectral(x,y,s,self.cfg['r_coefficients'])
        mat=model.matrices(x,y,p,s,self.cfg['r_coefficients'],jets=b['jets'])
        e=np.stack((sp['d0']-sp['r'],sp['d0']+sp['r']),axis=-1)
        mat.update(energies=e,vectors=b['vectors'])
        self.compare('actual_eigenpair',mat['H']@b['vectors'],b['vectors']*e[...,None,:])
        self.check('gap',self.cfg['tolerances']['gap_minimum']-float(np.min(2*sp['r'])),0)
        self.check('occupied_below_mu',float(np.max(e[...,0])),0)
        self.check('empty_above_mu',float(-np.min(e[...,1])),0)
        label=kernel.direct_derivative(mat);self.m['kubo_case_evaluations']+=1
        ss=kernel.spectral_sums(mat)
        raw=np.stack((label['gap'],ss['Sx'].real,ss['Sy'].real),axis=-1).reshape(-1,3)
        expected=np.stack((2*sp['r'],2*sp['d0x'],2*sp['d0y']),axis=-1).reshape(-1,3)
        self.compare('isospectral_inputs',raw,expected)
        self.compare('Fxy_trace',label['Fxy'],label['Txy']);self.compare('Fyx_trace',label['Fyx'],label['Tyx'])
        self.compare('real_label',label['Y_K'],label['Y_K'].real)
        y=label['Y_K'].real.reshape(-1)
        self.check('finite_label',int(not np.all(np.isfinite(y))),0)
        return raw,y

    def gauge(self,gid):
        b=self.base(gid,128);s=self.cfg['spectra'][3]
        x,y=b['x'],b['y'];sp=model.spectral(x,y,s,self.cfg['r_coefficients'])
        mat=model.matrices(x,y,self.params[gid],s,self.cfg['r_coefficients'],jets=b['jets'])
        mat.update(energies=np.stack((sp['d0']-sp['r'],sp['d0']+sp['r']),axis=-1),vectors=b['vectors'])
        a=kernel.direct_derivative(mat)['Y_K']
        rng=np.random.default_rng(9881)
        v=b['vectors']*np.exp(1j*rng.uniform(-np.pi,np.pi,mat['energies'].shape))[...,None,:]
        mat['vectors']=v;other=kernel.direct_derivative(mat)['Y_K'];self.m['diagnostic_kubo_evaluations']+=2
        self.context=dict(geometry_id=gid,stage='gauge')
        self.compare('Kubo_phase_invariance',a,other)
        fd=geometry.evaluate(v,2*np.pi/128);dy=geometry.difference(fd['gxx'],2*np.pi/128,1)
        gb=np.stack((fd['gxy'],fd['gxx'],fd['dgxy'],dy),axis=-1).reshape(-1,4)
        self.compare('projector_geometry_phase_invariance',gb,b['geometry'])

    def design(self,g,scale,name,required=False):
        b=g/scale
        u,s,vh=np.linalg.svd(b,full_matrices=False)
        rank=np.sum(s>s[:,:1]*self.cfg['tolerances']['rank_relative'],axis=1)
        condition=s[:,0]/np.maximum(s[:,-1],np.finfo(float).tiny)
        self.m['conditioning'][name]=dict(points=len(g),rank_counts={str(int(k)):int(v) for k,v in zip(*np.unique(rank,return_counts=True))},
            condition=quantiles(condition),smallest_singular=quantiles(s[:,-1]),
            maximum_singular=quantiles(s[:,0]),fraction_condition_below_100=float(np.mean(condition<100)),
            fraction_rank_four=float(np.mean(rank==4)))
        if required:
            self.context=dict(stage='identifiability',design=name)
            self.check('rank_four_every_point',int(np.sum(rank!=4)),0)
            self.check('maximum_condition',float(np.max(condition)),self.cfg['tolerances']['condition_max'])
        inverse=np.swapaxes(vh,-1,-2)@(np.swapaxes(u,-1,-2)/s[...,None])
        return inverse,condition,s

    def identify(self):
        ids=self.cfg['identification_ids'];control=self.cfg['narrow_ids']
        self.event('GEOMETRY_DESIGN_BEGIN')
        g=np.stack([self.base(i,256)['geometry'] for i in ids],axis=1)
        narrow=np.stack([self.base(i,256)['geometry'] for i in control],axis=1)
        scale=np.sqrt(np.mean(g*g,axis=(0,1)))
        inv,cond,sv=self.design(g,scale,'diverse',required=True)
        _,cc,cs=self.design(narrow,scale,'narrow')
        self.m['conditioning']['median_condition_improvement']=float(np.median(cc)/np.median(cond))
        for i in ids:self.refinement(i)
        gc=np.stack([self.base(i,128)['geometry'] for i in ids],axis=1)
        cinv,_,_=self.design(gc,scale,'diverse_N128',required=True)
        self.gauge('I01')
        np.savez_compressed(self.cache/'design.npz',diverse=g,narrow=narrow,scale=scale,
            diverse_condition=cond,narrow_condition=cc,diverse_singular_values=sv,narrow_singular_values=cs,coarse=gc)
        self.event('DESIGN_FROZEN_BEFORE_LABELS',scale=scale.tolist(),ids=ids)
        self.coefficients=[];self.coarse_coefficients=[];self.raw=[];self.identification_labels=[]
        nested=np.arange(256**2).reshape(256,256)[::2,::2].reshape(-1)
        for s in self.cfg['spectra']:
            self.budget();self.event('IDENTIFICATION_LABELS_BEGIN',spectrum=s['id'])
            values=[self.label(i,s) for i in ids]
            raw=values[0][0]
            for i,(z,_) in enumerate(values):self.compare('matched_raw_'+ids[i],z,raw)
            y=np.stack([v[1] for v in values],axis=1)
            c=np.einsum('pij,pj->pi',inv,y)/scale
            coarse=np.einsum('pij,pj->pi',cinv,y[nested])/scale
            pred=np.einsum('pja,pa->pj',g,c)
            residual=pred-y
            normal=np.einsum('pja,pj->pa',g/scale,residual)
            stationarity=float(np.linalg.norm(normal)/(np.linalg.norm(g/scale)*max(np.linalg.norm(y),1e-30)))
            self.check('normal_equation_stationarity',stationarity,1e-10)
            self.coefficients.append(c);self.coarse_coefficients.append(coarse)
            self.raw.append(raw);self.identification_labels.append(y)
            self.m['spectra'][s['id']]=dict(identification_response=error(pred,y),stationarity=stationarity,
                raw_min=raw.min(axis=0).tolist(),raw_max=raw.max(axis=0).tolist())
        self.coefficients=np.array(self.coefficients);self.coarse_coefficients=np.array(self.coarse_coefficients)
        self.raw=np.array(self.raw);self.identification_labels=np.array(self.identification_labels)
        np.savez_compressed(self.cache/'recovery.npz',raw=self.raw,coefficients=self.coefficients,
            coarse_coefficients=self.coarse_coefficients,labels=self.identification_labels,nested_indices=nested)
        freeze=dict(task_id=TASK,config_sha256=self.plan['config_sha256'],
            design_sha256=sha(self.cache/'design.npz'),recovery_sha256=sha(self.cache/'recovery.npz'),
            identification_ids=ids,fresh_ids=self.cfg['fresh_ids'],source_coefficients_used=False,
            analytic_geometry_used=False,spectral_interpolation=False,all_points_retained=True,
            solver='Unregularized column-scaled batched SVD least squares',scale=scale.tolist())
        write(self.output/'COEFFICIENT_FREEZE.json',freeze)
        self.event('ALL_COEFFICIENTS_FROZEN',sha256=sha(self.output/'COEFFICIENT_FREEZE.json'))

    def transfer(self):
        self.test_g=[];self.test_y=[];self.test_pred=[]
        for gid in self.cfg['fresh_ids']:
            self.budget();self.event('FRESH_TEST_EXPOSURE_START',geometry_id=gid)
            b=self.base(gid,256);self.test_g.append(b['geometry'])
            if gid=='I09':self.refinement(gid);self.gauge(gid)
            labels=[];predictions=[]
            for j,s in enumerate(self.cfg['spectra']):
                self.budget();raw,y=self.label(gid,s)
                self.compare('fresh_inputs_match_frozen',raw,self.raw[j])
                pred=np.einsum('pa,pa->p',b['geometry'],self.coefficients[j])
                er=error(pred,y)
                self.m['fresh_cases'][gid+'_'+s['id']]=dict(geometry_id=gid,spectrum_id=s['id'],rows=len(y),
                    response=er,response_goal_met=bool(er['relative_l2']<self.cfg['tolerances']['response_goal']))
                labels.append(y);predictions.append(pred)
            self.test_y.append(labels);self.test_pred.append(predictions)
        self.test_g=np.array(self.test_g);self.test_y=np.array(self.test_y);self.test_pred=np.array(self.test_pred)
        np.savez_compressed(self.cache/'transfer.npz',geometry=self.test_g,labels=self.test_y,predictions=self.test_pred)
        self.m['fresh_summary']=dict(equal_case_response_R=float(np.sqrt(np.mean([
            v['response']['relative_l2']**2 for v in self.m['fresh_cases'].values()]))),
            maximum_case_response_R=max(v['response']['relative_l2'] for v in self.m['fresh_cases'].values()),
            all_response_goals_met=all(v['response_goal_met'] for v in self.m['fresh_cases'].values()),
            independent_geometry_families=4,spectral_cases=6,evaluations=24,full_grid_points_per_case=65536)
        self.event('FRESH_TEST_COMPLETE')

    def finish(self):
        import qgeom.benchmarks.q1_two_band.q1_identifiability_post as post
        self.event('SOURCE_DIAGNOSTICS_ENABLED_AFTER_FREEZE')
        post.diagnostics(self)
        idx=np.random.default_rng(self.cfg['seed']).permutation(65536)[:self.cfg['sample_rows']]
        with np.load(self.cache/'design.npz',allow_pickle=False) as d:
            np.savez_compressed(self.output/'sample_data.npz',indices=idx,raw=self.raw[:,idx],
                identification_geometry=d['diverse'][idx],narrow_geometry=d['narrow'][idx],
                identification_labels=self.identification_labels[:,idx],coefficients=self.coefficients[:,idx],
                test_geometry=self.test_g[:,idx],test_labels=self.test_y[:,:,idx],test_predictions=self.test_pred[:,:,idx])
        post.plots(self)
        manifest={p.name:dict(path=p.relative_to(ROOT).as_posix(),sha256=sha(p),bytes=p.stat().st_size)
            for p in self.cache.glob('*.npz')}
        for p in self.cache.glob('*.npz'):
            with np.load(p,allow_pickle=False) as f:
                manifest[p.name]['arrays']={k:dict(shape=list(f[k].shape),dtype=str(f[k].dtype)) for k in f.files}
        write(self.output/'cache_manifest.json',manifest)
        self.m['cache_manifest']=manifest
        self.m['all_accuracy_goals_met']=bool(self.m['fresh_summary']['all_response_goals_met'] and self.m['coefficient_summary']['all_goals_met'])
        self.m['complete']=True
        self.event('PILOT_COMPLETE',accuracy_goals_met=self.m['all_accuracy_goals_met'])

def evaluate(output):
    e=Evaluation(output)
    try:
        e.integrity();e.primitives();e.identify();e.transfer();e.finish()
    except Exception as exc:
        e.m['stop_reason']=str(exc);e.m['traceback']=traceback.format_exc()
        print(e.m['traceback'],flush=True)
    finally:
        e.m['evaluation_seconds']=time.perf_counter()-e.started
        write(e.output/'metrics.json',e.m)
    return e.m
