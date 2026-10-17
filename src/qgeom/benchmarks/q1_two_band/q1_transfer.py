"""One bounded frozen-model transfer batch; no fitting or old evaluator imports."""
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
from datetime import datetime, timezone
import traceback

import numpy as np
import qgeom.benchmarks.q1_two_band.q1_kernel as kernel; import qgeom.benchmarks.q1_two_band.q1_geometry as geometry
import qgeom.benchmarks.q1_two_band.q1_transfer_model as model; import qgeom.benchmarks.q1_two_band.q1_transfer_diagnostic as diagnostic
from qgeom.core.domain import periodic_grid

ROOT=Path(__file__).resolve().parents[4]
WORK=ROOT/'workflow/work/Q1_2B_T003'
PACKET=ROOT/'workflow/outbox/Q1_2B_T003'


def read(p): return json.loads(Path(p).read_text(encoding='utf-8'))
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,obj):
    p=Path(p); tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8');os.replace(tmp,p)


def metadata(arrays):
    return {k:dict(shape=list(a.shape),dtype=str(a.dtype),sha256=hashlib.sha256(a.tobytes(order='C')).hexdigest()) for k,a in arrays.items()}


def error(pred,y):
    diff=pred-y; norm=float(np.linalg.norm(y.ravel())); mean=np.mean(diff)
    mse=float(np.mean(np.abs(diff)**2))
    return dict(relative_l2=float(np.linalg.norm(diff.ravel())/norm) if norm else None,
        mse=mse,absolute_rms=float(np.sqrt(mse)),max_abs=float(np.max(np.abs(diff))),
        label_l2=norm,label_rms=float(np.sqrt(np.mean(np.abs(y)**2))),
        mean_residual=[float(mean.real),float(mean.imag)],integrated_residual=[float(mean.real),float(mean.imag)],
        absolute_integrated_residual=float(abs(mean)))


class Stop(RuntimeError):
    def __init__(self,reason,name): super().__init__(name); self.reason=reason


class Evaluation:
    def __init__(self,output):
        self.output=Path(output); self.plan=read(WORK/'evaluation_plan.json');self.cfg=self.plan['config']
        self.context={}; self.pending=None;self.current_path=None; self.rng=np.random.default_rng(self.cfg['gauge_seed'])
        self.m=dict(task_id='Q1_2B_T003',complete=False,stop_reason=None,required_failures=[],checks=[],blocks=[],
            solver_calls=0,matrix_samples=0,fits=0,svds=0,gauge_tests=0,numerical_quality=False,
            frozen_prediction_success=None,arrays=[],witnesses=[],exposed_cases=[],
            versions=dict(python=platform.python_version(),numpy=np.__version__,platform=platform.platform()),
            normalizations=dict(algebra='max(abs(a-b))/max(1,max(abs(a)),max(abs(b))); explicit denominator per check',
                imaginary='max(abs(Im a))/max(1,max(abs(a)))',relative_l2='norm(pred-reference)/norm(reference), all grid points',
                mse='mean(abs(pred-complex Y_K)**2)',integration='arithmetic mean, dkx*dky/(2*pi)^2; absolute diagnostic only'),
            prediction_mapping=self.cfg['prediction_mapping'],grid_schema=self.cfg['grid_schema'],
            evaluation_plan_sha256=sha(WORK/'evaluation_plan.json'))

    def event(self,event,**extra):
        with (WORK/'exposure_events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),event=event,**self.context,**extra))+'\n')
            f.flush();os.fsync(f.fileno())

    def flush(self): write(self.output/'metrics.json',self.m)

    def check(self,name,value,limit=1e-10,details=None,strict=False,reason='NUMERICAL_QUALITY_STOP'):
        ok=bool(np.isfinite(value) and (value<limit if strict else value<=limit))
        rec=dict(**self.context,name=name,value=float(value),limit=float(limit),strict=strict,status='PASS' if ok else 'FAIL',details=details)
        self.m['checks'].append(rec)
        if not ok:
            self.m['required_failures'].append(rec);raise Stop(reason,name)

    def compare(self,name,a,b,relative=False,limit=1e-10):
        a,b=np.asarray(a),np.asarray(b);r=error(a,b)
        scale=max(1.,float(np.max(np.abs(a))),float(np.max(np.abs(b))))
        r.update(denominator=scale,normalized_max=r['max_abs']/scale)
        if relative and r['relative_l2'] is None: raise Stop('ZERO_REFERENCE_STOP',name)
        self.check(name,r['relative_l2'] if relative else r['normalized_max'],limit,r)
        return r

    def imaginary(self,name,a):
        denom=max(1.,float(np.max(np.abs(a))));mx=float(np.max(np.abs(np.imag(a))))
        self.check(name+'_imaginary',mx/denom,details=dict(max_abs_imaginary=mx,denominator=denom))

    def integrity(self):
        assert os.environ.get('QGEOM_TASK_ID')=='Q1_2B_T003' and os.environ.get('QGEOM_ACCOUNTED_RUN')
        assert sha(WORK/'evaluation_plan.json')==(WORK/'evaluation_plan.sha256').read_text().strip()
        for k,v in self.plan['thread_environment'].items(): assert os.environ.get(k)==v
        for group in ('code_sha256','input_sha256','protected_scientific_code_sha256'):
            for rel,h in self.plan[group].items():
                if sha(ROOT/rel)!=h: raise Stop('INPUT_INTEGRITY_STOP',rel)
        if self.plan['prior_outcomes_found'] or (WORK/'exposure_events.jsonl').exists(): raise Stop('EXPOSURE_STOP','prior exposure')
        freeze=read(ROOT/self.cfg['freeze_path'])
        primary=next(f for f in freeze['fits'] if f['fit_id']=='FULL_N128')
        assert primary['beta']==self.plan['primary_beta'] and freeze['primary_fit_id']=='FULL_N128'
        self.beta=np.asarray(primary['beta'],dtype=np.float64);self.m['primary_beta']=primary['beta']
        self.m['primary_freeze_sha256']=sha(ROOT/self.cfg['freeze_path'])
        PACKET.mkdir(exist_ok=False);(PACKET/'arrays').mkdir()
        self.event('PLAN_FROZEN_BEFORE_OUTCOME_ACCESS',plan_sha256=sha(WORK/'evaluation_plan.json'))

    def spectrum(self,base,x,y,p):
        h,u,e=base['H'],base['vectors'],base['energies']
        r=np.sqrt((p['tx']*np.sin(x))**2+(p['ty']*np.sin(y))**2+(p['m']+p['tz']*np.cos(x)+p['tz']*np.cos(y))**2)
        d0=p['a']*np.sin(x)+p['b']*np.sin(y)+p['c']*np.sin(x+y)
        gap=e[...,1]-e[...,0];mu_distance=min(float(-e[...,0].max()),float(e[...,1].min()))
        gap_bound=2*(p['m']-2*p['tz']);mu_bound=p['m']-2*p['tz']-sum(abs(p[k]) for k in ('a','b','c'))
        s=dict(min_gap=float(gap.min()),min_distance_mu=mu_distance,occupied_max=float(e[...,0].max()),
               empty_min=float(e[...,1].min()),analytic_gap_bound=gap_bound,analytic_mu_bound=mu_bound)
        self.check('safe_gap',0.5-s['min_gap'],0,details=s,reason='UNSAFE_SPECTRUM_STOP')
        self.check('safe_mu',0.5-mu_distance,0,reason='UNSAFE_SPECTRUM_STOP')
        self.check('analytic_gap_bound',gap_bound-s['min_gap'],1e-12,reason='UNSAFE_SPECTRUM_STOP')
        self.check('analytic_mu_bound',mu_bound-mu_distance,1e-12,reason='UNSAFE_SPECTRUM_STOP')
        self.compare('eigenvalues',e,np.stack((d0-r,d0+r),axis=-1))
        self.compare('gap_scalar_independent',gap,2*r)
        self.compare('eigenpair',h@u,u*e[...,None,:]);self.compare('orthonormal',kernel.dagger(u)@u,np.eye(2))
        self.compare('reconstructed_H',(u*e[...,None,:])@kernel.dagger(u),h)
        for name in ('H','Jx','Jy','Hxx','Hxy'): self.compare(name+'_hermitian',base[name],kernel.dagger(base[name]))
        pp,qq=(kernel.projector(u[..., :,b]) for b in (0,1))
        for name,v in (('P',pp),('Q',qq)):
            self.compare(name+'_idempotent',v@v,v);self.compare(name+'_trace',kernel.trace(v),1)
            self.compare(name+'_hermitian',v,kernel.dagger(v))
        self.compare('completeness',pp+qq,np.eye(2));self.compare('orthogonal_projectors',pp@qq,0)
        return s

    def solve(self,x,y,p,q):
        self.event('EIGHSOLVE_START',qx=q,samples=int(x.size))
        base=model.matrices(x,y,p)
        base['energies'],base['vectors']=np.linalg.eigh(base['H'])
        self.m['solver_calls']+=1;self.m['matrix_samples']+=int(x.size)
        spectrum=self.spectrum(base,x,y,p)
        self.event('EIGHSOLVE_COMPLETE',qx=q,spectrum=spectrum)
        return base,spectrum

    def save_arrays(self):
        if self.pending is None: return
        assert not self.current_path.exists(),'Never overwrite completed outcome arrays'
        np.savez_compressed(self.current_path,**self.pending)
        self.m['arrays'].append(dict(**self.context,path=self.current_path.relative_to(ROOT).as_posix(),
            bytes=self.current_path.stat().st_size,sha256=sha(self.current_path),fields=metadata(self.pending)))
        self.pending=None

    def finite_q(self,base,x,y,p,direct):
        records=[]
        for dq in self.cfg['q_steps_N64']:
            gs={}
            for sign in self.cfg['q_sign_order']:
                q=sign*dq;shift,_=self.solve(x+q,y,p,q)
                midpoint=model.matrices(x+q/2,y,p)
                f=kernel.contractions(base['vectors'],shift['vectors'],midpoint['Jx'],midpoint['Jy'])
                self.compare('shifted_Fxy_trace_'+str(q),f['Fxy'],f['Txy'])
                self.compare('shifted_Fyx_trace_'+str(q),f['Fyx'],f['Tyx'])
                self.compare('shifted_F_conjugacy_'+str(q),f['Fyx'],f['Fxy'].conj())
                delta=shift['energies'][...,1]-base['energies'][...,0]
                self.check('shifted_denominator_safe_'+str(q),1.0-float(delta.min()),0,reason='UNSAFE_SPECTRUM_STOP')
                gs[sign]=dict(Gxy=f['Fxy']/delta**2,Gyx=f['Fyx']/delta**2)
            kp,km=kernel.kernel(gs[1],gs[-1]),kernel.kernel(gs[-1],gs[1])
            self.compare('KA_even_'+str(dq),kp['KA'],km['KA']);self.compare('KS_odd_'+str(dq),kp['KS'],-km['KS'])
            self.compare('K_index_q_symmetry_'+str(dq),kp['Kxy'],-km['Kyx'])
            self.imaginary('KA_'+str(dq),kp['KA']);self.imaginary('KS_div_i_'+str(dq),kp['KS']/1j)
            yd=(kp['KS']-km['KS'])/(2j*dq)
            self.pending['Y_dq_'+str(dq)]=yd
            r=error(yd,direct['Y_K']);records.append(dict(dq=dq,**r))
        self.check('q_refinement_decreases',records[1]['relative_l2']-records[0]['relative_l2'],0,strict=True,reason='CONVERGENCE_STOP',details=records)
        self.check('q_fine_error',records[1]['relative_l2'],5e-4,strict=True,reason='CONVERGENCE_STOP')
        return records

    def block(self,p,n,coarse):
        self.context=dict(case_id=p['case_id'],N=n)
        self.event('FIRST_BLOCK_OUTCOME_EVALUATION',status='EXPOSED',primary_beta=self.beta.tolist())
        if p['case_id'] not in self.m['exposed_cases']:self.m['exposed_cases'].append(p['case_id'])
        self.current_path=PACKET/'arrays'/f"{p['case_id']}_N{n}.npz"
        x,y=periodic_grid(n);base,spectrum=self.solve(x,y,p,0.0)
        direct=kernel.direct_derivative(base);ss=kernel.spectral_sums(base)
        self.pending=dict(Y_K=direct['Y_K'],gap=direct['gap'],Sx=ss['Sx'],Sy=ss['Sy'])
        self.imaginary('Y_K',direct['Y_K'])
        for name in ('Sx','Sy'):self.imaginary(name,ss[name])
        self.compare('Sx_formula',ss['Sx'],2*(p['a']*np.cos(x)+p['c']*np.cos(x+y)))
        self.compare('Sy_formula',ss['Sy'],2*(p['b']*np.cos(y)+p['c']*np.cos(x+y)))
        self.pending.update(Sx=ss['Sx'].real.copy(),Sy=ss['Sy'].real.copy())
        for ij in ('xy','yx'):self.compare('F'+ij+'_trace',direct['F'+ij],direct['T'+ij])
        self.compare('F_conjugacy',direct['Fyx'],direct['Fxy'].conj())
        fd=geometry.evaluate(base['vectors'],2*np.pi/n)
        for name in ('gxx','gxy','dgxy','Omega'):self.imaginary('FD_'+name,fd[name])
        phi=geometry.features(fd,direct['gap'],ss['Sx'].real,ss['Sy'].real)
        diag=diagnostic.evaluate(x,y,p)
        phid=geometry.features(diag,direct['gap'],ss['Sx'].real,ss['Sy'].real)
        self.pending.update(Phi_FD=phi,Phi_diag=phid)
        norms=dict(label=float(np.linalg.norm(direct['Y_K'].ravel())),features=[float(np.linalg.norm(phi[...,j].ravel())) for j in range(3)])
        self.check('nonzero_label_features',-min([norms['label']]+norms['features']),0,strict=True,details=norms,reason='ZERO_REFERENCE_STOP')
        g0=dict(Gxy=direct['Fxy']/direct['gap']**2,Gyx=direct['Fyx']/direct['gap']**2)
        k0=kernel.kernel(g0,g0)
        self.compare('q0_curvature',k0['KA'],-diag['Omega']);self.compare('q0_symmetric_zero',k0['KS'],0)
        self.compare('q1_antisymmetric_zero',(direct['Kpxy']-direct['Kpyx'])/2,0)
        source=np.array([1.,-1.,-1.])
        # Labels exist before either geometry path; these are diagnostic predictions only.
        predictions={}
        for role,feat,beta in [('primary_FD',phi,self.beta),('primary_diag',phid,self.beta),('source_FD',phi,source),('source_diag',phid,source)]:
            predictions[role]=error(np.sum(feat*beta,axis=-1),direct['Y_K'])
        self.check('source_analytic_relative',predictions['source_diag']['relative_l2'],1e-10,details=predictions['source_diag'],reason='SOURCE_STOP')
        block=dict(**self.context,role=p['role'],spectrum=spectrum,norms=norms,predictions=predictions,
            geometry_errors={k:error(fd[k],diag[k]) for k in ('gxx','gxy','dgxy')},q_differences=[],numerical_quality=False)
        self.m['blocks'].append(block)
        if n==64:
            ids=tuple(np.array(self.cfg['witness_indices_N64']).T)
            witnesses={k:base[k][ids] for k in ('H','Jx','Jy','Hxx','Hxy','energies','vectors')}
            witnesses.update(Y_K=direct['Y_K'][ids],indices=np.asarray(self.cfg['witness_indices_N64'],dtype=np.int64))
            wp=PACKET/'arrays'/f"{p['case_id']}_witnesses.npz";np.savez_compressed(wp,**witnesses)
            self.m['witnesses'].append(dict(case_id=p['case_id'],path=wp.relative_to(ROOT).as_posix(),sha256=sha(wp),fields=metadata(witnesses)))
            block['q_differences']=self.finite_q(base,x,y,p,direct)
        else:
            phase=np.exp(1j*self.rng.uniform(0,2*np.pi,size=(n,n,2)))
            rotated=dict(base,vectors=base['vectors']*phase[...,None,:])
            gauge_d=kernel.direct_derivative(rotated);gauge_g=geometry.evaluate(rotated['vectors'],2*np.pi/n)
            gauge_s=kernel.spectral_sums(rotated)
            self.compare('gauge_projector',gauge_g['P'],fd['P'])
            self.compare('gauge_label',gauge_d['Y_K'],direct['Y_K'])
            for k in ('Sx','Sy'):self.compare('gauge_'+k,gauge_s[k],ss[k])
            self.compare('gauge_features',geometry.features(gauge_g,gauge_d['gap'],gauge_s['Sx'].real,gauge_s['Sy'].real),phi)
            for k in ('Fxy','Fyx','Fpxy','Fpyx','Kpxy','Kpyx'):self.compare('gauge_'+k,gauge_d[k],direct[k])
            self.m['gauge_tests']+=1
            self.compare('nested_labels',direct['Y_K'][::2,::2],coarse['Y_K'])
            self.compare('nested_analytic_features',phid[::2,::2],coarse['Phi_diag'])
            self.check('source_FD_N128',predictions['source_FD']['relative_l2'],0.02,strict=True,reason='CONVERGENCE_STOP')
            self.check('source_FD_refines',predictions['source_FD']['relative_l2']-coarse['source_error'],0,strict=True,reason='CONVERGENCE_STOP')
            block['frozen_prediction_success']=predictions['primary_FD']['relative_l2']<0.02
        block['numerical_quality']=True
        self.save_arrays();self.flush();self.event('BLOCK_COMPLETE',numerical_quality=True,
            frozen_prediction_success=block.get('frozen_prediction_success'))
        return dict(Y_K=direct['Y_K'],Phi_diag=phid,source_error=predictions['source_FD']['relative_l2'])

    def run(self):
        try:
            self.integrity()
            for p in self.cfg['cases']:
                coarse=None
                for n in self.cfg['grids']:coarse=self.block(p,n,coarse)
            self.check('exact_solver_calls',abs(self.m['solver_calls']-18),0)
            self.check('exact_matrix_samples',abs(self.m['matrix_samples']-110592),0)
            self.check('exact_gauge_tests',abs(self.m['gauge_tests']-3),0)
            for rel,h in self.plan['protected_scientific_code_sha256'].items():
                if sha(ROOT/rel)!=h: raise Stop('INPUT_INTEGRITY_STOP',rel)
            self.m.update(complete=True,numerical_quality=True,
                frozen_prediction_success=all(b['frozen_prediction_success'] for b in self.m['blocks'] if b['N']==128))
            self.event('BATCH_COMPLETE',numerical_quality=True,frozen_prediction_success=self.m['frozen_prediction_success'])
        except BaseException as exc:
            self.m.update(stop_reason=getattr(exc,'reason','IMPLEMENTATION_ERROR'),exception=repr(exc),traceback=traceback.format_exc())
            if self.pending is not None:self.save_arrays()
            self.flush();raise
        finally:self.flush()
        return self.m
