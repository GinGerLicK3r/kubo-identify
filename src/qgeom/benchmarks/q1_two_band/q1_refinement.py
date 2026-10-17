"""N256-only refinement: accepted physics, one calibration OLS, compact evidence."""
import hashlib
import json
import os
from pathlib import Path
import platform
import traceback
from datetime import datetime,timezone
import numpy as np
import qgeom.benchmarks.q1_two_band.q1_kernel as kernel; import qgeom.benchmarks.q1_two_band.q1_geometry as geometry; import qgeom.benchmarks.q1_two_band.q1_diagnostic as diag_cal
import qgeom.benchmarks.q1_two_band.q1_transfer_model as transfer_model; import qgeom.benchmarks.q1_two_band.q1_transfer_diagnostic as diag_transfer
from qgeom.benchmarks.q1_two_band.q1_transfer import Evaluation as TransferQA, Stop, error, metadata, read, sha, write
from qgeom.benchmarks.q1_two_band.q1_fit import solve_scaled
from qgeom.core.domain import periodic_grid

ROOT=Path(__file__).resolve().parents[4];WORK=ROOT/'workflow/work/Q1_2B_T004'
OUT=ROOT/'workflow/outbox/Q1_2B_T004'


def sufficient(x,y):
    """Real-label OLS statistics, plus complex-label energy and mean for audits."""
    x=x.reshape(-1,3);y=y.ravel();gram=x.T@x;xy=x.T@y.real
    return dict(rows=len(y),XtX=gram.tolist(),Xty=xy.tolist(),yty=float(y.real@y.real),
        label_imaginary_energy=float(y.imag@y.imag),label_complex_energy=float(np.vdot(y,y).real),
        feature_norms=np.sqrt(np.diag(gram)).tolist(),label_norm=float(np.linalg.norm(y.real)),
        label_complex_norm=float(np.linalg.norm(y)),sum_X=x.sum(axis=0).tolist(),
        sum_y=[float(y.real.sum()),float(y.imag.sum())])


def order(a,b):
    if a==0 or b==0:return None
    ratio=abs(a/b)
    return float(np.log2(ratio)) if np.isfinite(ratio) and ratio>0 else None


class Evaluation:
    # Reuse accepted QA definitions; no old task evaluation or old suite is run.
    check=TransferQA.check
    compare=TransferQA.compare
    imaginary=TransferQA.imaginary
    spectrum=TransferQA.spectrum

    def __init__(self,output):
        self.output=Path(output);self.plan=read(WORK/'evaluation_plan.json');self.cfg=self.plan['config'];self.context={}
        self.m=dict(task_id='Q1_2B_T004',complete=False,stop_reason=None,required_failures=[],checks=[],blocks=[],
            solver_calls=0,matrix_samples=0,fit_calls=0,raw_svd_calls=0,shifted_solves=0,
            numerical_quality=False,refinement_quality_success=None,recovery_success=None,exposed_transfer_success=None,
            versions=dict(python=platform.python_version(),numpy=np.__version__,platform=platform.platform()),
            evaluation_plan_sha256=sha(WORK/'evaluation_plan.json'),arrays=[],witnesses=[],exposed_cases=[],
            normalizations=dict(algebra='max(abs(a-b))/max(1,max(abs(a)),max(abs(b))); denominators in each check',
                errors='Original complex label; relative L2 over full grid; MSE=mean(abs(residual)**2)',
                integral='Signed complex arithmetic mean, measure dkx*dky/(2*pi)^2; no relative integrated errors'),
            storage='All full N256 arrays transient in RAM, not cached; only hashes/shapes/dtypes, witnesses and sufficient statistics persist.')
        self.stats=dict(task_id='Q1_2B_T004',definition='X=Phi_FD in original units, y=real(Y_K) after imaginary QA; imaginary-label energy saved separately',calibration={})
        self.diagstats={}

    def event(self,name,**kw):
        with (WORK/'evaluation_events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),event=name,**self.context,**kw))+'\n');f.flush();os.fsync(f.fileno())

    def flush(self):
        write(self.output/'metrics.json',self.m)
        write(OUT/'fit_sufficient_stats.json',self.stats)
        write(OUT/'diagnostic_sufficient_stats.json',self.diagstats)

    def initialize(self):
        assert os.environ.get('QGEOM_TASK_ID')=='Q1_2B_T004' and os.environ.get('QGEOM_ACCOUNTED_RUN')
        assert sha(WORK/'evaluation_plan.json')==(WORK/'evaluation_plan.sha256').read_text().strip()
        assert not (WORK/'evaluation_events.jsonl').exists() and not OUT.exists()
        for k,v in self.plan['thread_environment'].items():assert os.environ.get(k)==v
        for group in ('code_sha256','input_sha256','protected_scientific_files'):
            for rel,h in self.plan[group].items():
                if sha(ROOT/rel)!=h:raise Stop('INPUT_INTEGRITY_STOP',rel)
        OUT.mkdir();(OUT/'witnesses').mkdir()
        oldfreeze=read(ROOT/self.cfg['historical_freeze'])
        self.beta64=np.asarray(next(f['beta'] for f in oldfreeze['fits'] if f['fit_id']=='FULL_N64'))
        self.beta128=np.asarray(next(f['beta'] for f in oldfreeze['fits'] if f['fit_id']=='FULL_N128'))
        self.event('PLAN_FROZEN',plan_sha256=sha(WORK/'evaluation_plan.json'),previous_transfer_status='EXPOSED')

    def compute(self,p,calibration):
        n=self.cfg['N'];assert n==256
        self.context=dict(case_id=p['case_id'],N=n)
        self.event('FIRST_N256_EVALUATION',role='calibration' if calibration else 'already-exposed transfer diagnostic')
        self.m['exposed_cases'].append(p['case_id']);x,y=periodic_grid(n)
        base=kernel.matrices(x,y,p['a'],p['b']) if calibration else transfer_model.matrices(x,y,p)
        self.event('EIGHSOLVE_START',shape=list(base['H'].shape),qx=0)
        base['energies'],base['vectors']=np.linalg.eigh(base['H'])
        self.m['solver_calls']+=1;self.m['matrix_samples']+=n*n
        spectrum=self.spectrum(base,x,y,p);d=kernel.direct_derivative(base);ss=kernel.spectral_sums(base)
        self.imaginary('Y_K',d['Y_K'])
        for k in ('Sx','Sy'):self.imaginary(k,ss[k])
        self.compare('Sx_formula',ss['Sx'],2*(p['a']*np.cos(x)+p['c']*np.cos(x+y)))
        self.compare('Sy_formula',ss['Sy'],2*(p['b']*np.cos(y)+p['c']*np.cos(x+y)))
        self.compare('Fxy_trace',d['Fxy'],d['Txy']);self.compare('Fyx_trace',d['Fyx'],d['Tyx'])
        self.compare('F_conjugacy',d['Fyx'],d['Fxy'].conj())
        fd=geometry.evaluate(base['vectors'],2*np.pi/n)
        for k in ('gxx','gxy','dgxy','Omega'):self.imaginary('FD_'+k,fd[k])
        dg=diag_cal.evaluate(x,y) if calibration else diag_transfer.evaluate(x,y,p)
        phi=geometry.features(fd,d['gap'],ss['Sx'].real,ss['Sy'].real)
        phid=geometry.features(dg,d['gap'],ss['Sx'].real,ss['Sy'].real)
        self.check('nonzero_label',-float(np.linalg.norm(d['Y_K'].ravel())),0,strict=True,reason='ZERO_REFERENCE_STOP')
        hist=next(h for h in self.plan['historical_inputs'] if h['case_id']==p['case_id'])
        with np.load(ROOT/hist['path'],allow_pickle=False) as z:
            self.compare('nested_N128_labels',d['Y_K'][::2,::2],z['Y_K'])
            self.compare('nested_N128_analytic_features',phid[::2,::2],z['Phi_diag'])
        arrays=dict(Y_K=d['Y_K'],Phi_FD=phi,Phi_diag=phid,gap=d['gap'],Sx=ss['Sx'].real,Sy=ss['Sy'].real)
        self.m['arrays'].append(dict(**self.context,storage='transient RAM only; no persistent path',fields=metadata(arrays)))
        ids=tuple(np.asarray(self.cfg['witness_indices']).T)
        witness={k:a[ids] for k,a in arrays.items()};witness.update(kx=x[ids],ky=y[ids])
        for k in ('H','Jx','Jy','Hxx','Hxy','energies','vectors'):witness[k]=base[k][ids]
        wp=OUT/'witnesses'/f"{p['case_id']}_N256.npz";np.savez_compressed(wp,**witness)
        self.m['witnesses'].append(dict(case_id=p['case_id'],path=wp.relative_to(ROOT).as_posix(),sha256=sha(wp),fields=metadata(witness)))
        stat=sufficient(phi,d['Y_K']);self.diagstats[p['case_id']]={'Phi_FD':stat,'Phi_diag':sufficient(phid,d['Y_K'])}
        if calibration:self.stats['calibration'][p['case_id']]=stat
        block=dict(**self.context,calibration=calibration,role='calibration' if calibration else 'EXPOSED transfer diagnostic',
            spectrum=spectrum,geometry_errors={k:error(fd[k],dg[k]) for k in ('gxx','gxy','dgxy')},
            historical_source_fd_errors=hist['source_fd_errors'],predictions={},numerical_quality=False)
        self.m['blocks'].append(block);self.event('BASE_EVALUATION_COMPLETE');self.flush()
        return dict(Y_K=d['Y_K'],Phi_FD=phi,Phi_diag=phid,block=block)

    def fit_and_freeze(self,cal):
        self.context={}
        x=np.concatenate([b['Phi_FD'].reshape(-1,3) for b in cal]);yc=np.concatenate([b['Y_K'].ravel() for b in cal]);y=yc.real
        self.stats['global']=sufficient(x,yc);write(OUT/'fit_sufficient_stats.json',self.stats)
        summed=np.sum([np.asarray(s['XtX']) for s in self.stats['calibration'].values()],axis=0)
        self.compare('global_gram_equals_sum',np.asarray(self.stats['global']['XtX']),summed)
        scales=np.sqrt(np.mean(x*x,axis=0));self.check('nonzero_scales',-float(scales.min()),0,strict=True,reason='SCALING_STOP')
        z=x/scales
        self.event('OLS_START',rows=len(y),case_ids=['C0','CX','CY'],method='lstsq',rcond=1e-12)
        fit=solve_scaled(z,y,(0,1,2));self.m['fit_calls']+=1
        self.check('fit_rank',abs(fit['rank']-3),0,reason='RANK_STOP')
        self.check('stationarity',fit['stationarity'],details={'denominator':fit['stationarity_denominator']})
        self.beta=np.asarray(fit['scaled_coefficients'])/scales
        self.compare('scaled_restoration',z@np.asarray(fit['scaled_coefficients']),x@self.beta)
        self.event('RAW_SVD_DIAGNOSTIC_START',rows=len(y))
        singular=np.linalg.svd(x,compute_uv=False);self.m['raw_svd_calls']+=1
        raw_rank=int(np.count_nonzero(singular>singular[0]*1e-12))
        self.check('raw_rank',abs(raw_rank-3),0,reason='RANK_STOP')
        fit.update(fit_id='FULL_N256',beta=self.beta.tolist(),scales=scales.tolist(),rows=len(y),columns=[0,1,2],
            raw_singular_values=singular.tolist(),raw_condition_number=float(singular[0]/singular[-1]),raw_rank=raw_rank,
            calibration_case_order=['C0','CX','CY'],source_comparisons_performed=False,
            sufficient_stats_sha256=sha(OUT/'fit_sufficient_stats.json'),plan_sha256=sha(WORK/'evaluation_plan.json'))
        freeze=OUT/'FIT_FREEZE_N256.json';assert not freeze.exists();write(freeze,fit)
        self.m['fit']=fit;self.m['fit_freeze_sha256']=sha(freeze)
        self.event('FIT_FROZEN',sha256=sha(freeze),beta=self.beta.tolist())
        rich=[]
        for j in range(3):
            d1=float(self.beta64[j]-self.beta128[j]);d2=float(self.beta128[j]-self.beta[j]);p=order(d1,d2)
            ratio=abs(d1/d2) if d2 and np.isfinite(d1/d2) else None
            denom=ratio-1 if ratio is not None else None
            safe=p is not None and denom is not None and abs(denom)>self.cfg['richardson_denominator_safety']*max(1,abs(ratio))
            inf=float(self.beta[j]+(self.beta[j]-self.beta128[j])/denom) if safe else None
            rich.append(dict(coefficient=['A','B','C'][j],beta64=float(self.beta64[j]),beta128=float(self.beta128[j]),beta256=float(self.beta[j]),
                difference64_128=d1,difference128_256=d2,observed_p=p,ratio=ratio,denominator=denom,
                denominator_safe=bool(safe),beta_infinity_diagnostic=inf,
                undefined_reason=None if safe else 'zero/nonfinite ratio or unsafe Richardson denominator'))
        rp=OUT/'RICHARDSON_FREEZE.json';assert not rp.exists()
        write(rp,dict(components=rich,not_a_prediction_model=True,source_compared=False,fit_freeze_sha256=sha(freeze),denominator_relative_tolerance=1e-12))
        self.m['richardson_freeze_sha256']=sha(rp);self.m['coefficient_convergence']=rich
        self.event('RICHARDSON_FROZEN',sha256=sha(rp))
        # Source coefficients may be compared only now, after both freezes.
        source=np.array([1.,-1.,-1.]);deviation=np.abs(self.beta-source)
        self.m['coefficient_source_comparison']=dict(source_beta=source.tolist(),absolute_deviation=deviation.tolist(),
            historical_N128_deviation=np.abs(self.beta128-source).tolist(),
            diagnostic_infinity_deviation=[abs(r['beta_infinity_diagnostic']-source[j]) if r['beta_infinity_diagnostic'] is not None else None for j,r in enumerate(rich)],
            each_improves_over_N128=bool(np.all(deviation<np.abs(self.beta128-source))),maximum_deviation=float(deviation.max()),maximum_below_0_003=bool(deviation.max()<0.003))
        self.event('SOURCE_COEFFICIENT_COMPARISON_AFTER_BOTH_FREEZES');self.flush()

    def predict(self,data):
        b=data['block'];self.context=dict(case_id=b['case_id'],N=256)
        assert sha(OUT/'FIT_FREEZE_N256.json')==self.m['fit_freeze_sha256']
        assert sha(OUT/'RICHARDSON_FREEZE.json')==self.m['richardson_freeze_sha256']
        self.event('POST_FREEZE_PREDICTIONS')
        source=np.array([1.,-1.,-1.])
        for role,field,beta in [('beta256_FD','Phi_FD',self.beta),('beta128_FD','Phi_FD',self.beta128),
                               ('source_FD','Phi_FD',source),('beta256_diag','Phi_diag',self.beta),('source_diag','Phi_diag',source)]:
            b['predictions'][role]=error(np.sum(data[field]*beta,axis=-1),data['Y_K'])
        self.check('source_analytic',b['predictions']['source_diag']['relative_l2'],1e-10,details=b['predictions']['source_diag'],reason='SOURCE_STOP')
        b['numerical_quality']=True;b['source_fd_improves']=b['predictions']['source_FD']['relative_l2']<b['historical_source_fd_errors']['128']
        b['descriptive_prediction_success']=b['predictions']['beta256_FD']['relative_l2']<0.005
        e64,e128,e256=b['historical_source_fd_errors']['64'],b['historical_source_fd_errors']['128'],b['predictions']['source_FD']['relative_l2']
        b['source_fd_convergence']=dict(E64=e64,E128=e128,E256=e256,order64_128=order(e64,e128),order128_256=order(e128,e256),
            three_grid_difference_order=order(e64-e128,e128-e256),formula='pairwise p=log2(Ecoarse/Efine); three-grid diagnostic p=log2(abs((E64-E128)/(E128-E256)))')
        self.flush()

    def run(self):
        try:
            self.initialize();cal=[]
            for p in self.cfg['calibration']:cal.append(self.compute(p,True))
            self.fit_and_freeze(cal)
            for data in cal:self.predict(data)
            del cal
            for p in self.plan['transfer_cases']:
                data=self.compute(p,False);self.predict(data);del data
            self.context={}
            self.check('exact_base_solves',abs(self.m['solver_calls']-6),0)
            self.check('exact_matrix_samples',abs(self.m['matrix_samples']-393216),0)
            self.check('exact_fits',abs(self.m['fit_calls']-1),0)
            self.check('exact_raw_SVD',abs(self.m['raw_svd_calls']-1),0)
            c=self.m['coefficient_source_comparison']
            self.m.update(complete=True,numerical_quality=True,
                refinement_quality_success=all(b['source_fd_improves'] for b in self.m['blocks']),
                recovery_success=c['each_improves_over_N128'] and c['maximum_below_0_003'] and all(b['descriptive_prediction_success'] for b in self.m['blocks'] if b['calibration']),
                exposed_transfer_success=all(b['descriptive_prediction_success'] for b in self.m['blocks'] if not b['calibration']))
            self.event('BATCH_COMPLETE',numerical_quality=True,refinement_quality_success=self.m['refinement_quality_success'],recovery_success=self.m['recovery_success'],exposed_transfer_success=self.m['exposed_transfer_success'])
        except BaseException as exc:
            self.m.update(stop_reason=getattr(exc,'reason','IMPLEMENTATION_ERROR'),exception=repr(exc),traceback=traceback.format_exc())
            if OUT.exists():self.flush()
            else:write(self.output/'metrics.json',self.m)
            raise
        self.flush();return self.m
