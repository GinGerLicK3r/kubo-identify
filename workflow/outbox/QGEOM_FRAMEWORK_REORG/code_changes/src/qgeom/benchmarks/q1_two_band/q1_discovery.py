"""One bounded feature-identification batch; H7/H8 never enter numerical paths."""
import json
import os
from pathlib import Path
import platform
import sys
import traceback
from datetime import datetime,timezone
import numpy as np
import qgeom.benchmarks.q1_two_band.q1_kernel as kernel; import qgeom.benchmarks.q1_two_band.q1_geometry as geometry
import qgeom.benchmarks.q1_two_band.q1_discovery_model as model; import qgeom.benchmarks.q1_two_band.q1_discovery_geometry as expanded; import qgeom.discovery.sparse_solvers as fitting
from qgeom.benchmarks.q1_two_band.q1_transfer import Evaluation as QA, Stop, error, metadata, read, write, sha
from qgeom.core.domain import periodic_grid

ROOT=Path(__file__).resolve().parents[4];WORK=ROOT/'workflow/work/Q1_2B_T005';OUT=ROOT/'workflow/outbox/Q1_2B_T005'


def sufficient(x,y):
    x=x.reshape(-1,12);y=y.ravel();g=x.T@x
    return dict(rows=len(y),G=g.tolist(),v=(x.T@y.real).tolist(),t=float(y.real@y.real),
        imaginary_label_energy=float(y.imag@y.imag),feature_norms=np.sqrt(np.diag(g)).tolist(),feature_means=x.mean(axis=0).tolist(),
        label_l2=float(np.linalg.norm(y)),label_mean=[float(y.real.mean()),float(y.imag.mean())])


class Evaluation:
    check=QA.check;compare=QA.compare;imaginary=QA.imaginary

    def __init__(self,output):
        self.output=Path(output);self.plan=read(WORK/'evaluation_plan.json');self.cfg=self.plan['config'];self.context={};self.data={}
        self.stats=dict(per_model={},training=None)
        self.m=dict(task_id='Q1_2B_T005',complete=False,stop_reason=None,required_failures=[],checks=[],blocks=[],
            solver_calls=0,matrix_samples=0,full_ols_calls=0,ridge_calls=0,lasso_problems=0,support_ols_calls=0,
            lasso=[],refits=[],ridge=[],source_diagnostics=[],source_module_imported_before_freeze=False,
            arrays=[],witnesses=[],reserved_evaluations=0,exposed_ids=[],selection_status=None,
            versions=dict(python=platform.python_version(),numpy=np.__version__,platform=platform.platform()),
            numerical_quality=False,validation_success=None,source_support_matches=None,
            plan_sha256=sha(WORK/'evaluation_plan.json'),reserved_manifest_sha256=self.plan['reserved_manifest_sha256'])

    def event(self,name,**kw):
        with (WORK/'evaluation_events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),event=name,**self.context,**kw))+'\n');f.flush();os.fsync(f.fileno())

    def flush(self):
        write(self.output/'metrics.json',self.m)
        if OUT.exists():write(OUT/'sufficient_statistics.json',self.stats)

    def initialize(self):
        assert os.environ.get('QGEOM_TASK_ID')=='Q1_2B_T005' and os.environ.get('QGEOM_ACCOUNTED_RUN')
        assert not OUT.exists() and not (WORK/'evaluation_events.jsonl').exists()
        assert sha(WORK/'evaluation_plan.json')==(WORK/'evaluation_plan.sha256').read_text().strip()
        assert sha(WORK/'reserved_test_manifest.json')==self.plan['reserved_manifest_sha256']
        for k,v in self.plan['thread_environment'].items():assert os.environ.get(k)==v
        for group in ('code_sha256','input_sha256','protected_scientific_files'):
            for rel,h in self.plan[group].items():
                if sha(ROOT/rel)!=h:raise Stop('INPUT_INTEGRITY_STOP',rel)
        assert tuple(p['case_id'] for p in self.cfg['models'])==model.ALLOWED
        assert 'qgeom.q1_discovery_post' not in sys.modules
        OUT.mkdir();(OUT/'witnesses').mkdir()
        self.event('PLAN_AND_RESERVED_MANIFEST_FROZEN',plan_sha256=self.m['plan_sha256'],reserved_manifest_sha256=self.plan['reserved_manifest_sha256'])

    def compute(self,p):
        cid=p['case_id'];assert cid in model.ALLOWED;self.context=dict(case_id=cid,N=256)
        self.event('FIRST_CASE_EVALUATION',role='training' if cid in self.cfg['splits']['training'] else 'validation')
        self.m['exposed_ids'].append(cid);x,y=periodic_grid(256)
        base=model.matrices(x,y,p);self.event('EIGHSOLVE_START')
        base['energies'],base['vectors']=np.linalg.eigh(base['H']);self.m['solver_calls']+=1;self.m['matrix_samples']+=256**2
        e,u=base['energies'],base['vectors'];gap=e[...,1]-e[...,0]
        rmin=p['s']*(p['m']-abs(p['zx'])-abs(p['zy'])-abs(p['zm']));d0max=sum(abs(p[k]) for k in ('a','b','c'))
        sp=dict(min_gap=float(gap.min()),occupied_min=float(e[...,0].min()),occupied_max=float(e[...,0].max()),
            empty_min=float(e[...,1].min()),empty_max=float(e[...,1].max()),
            min_mu_margin=min(float(-e[...,0].max()),float(e[...,1].min())),analytic_gap_bound=2*rmin,analytic_mu_margin=rmin-d0max)
        self.check('safe_gap',0.5-sp['min_gap'],0,details=sp,reason='UNSAFE_SPECTRUM_STOP')
        self.check('safe_filling',-sp['min_mu_margin'],0,strict=True,reason='UNSAFE_SPECTRUM_STOP')
        self.check('gap_bound',sp['analytic_gap_bound']-sp['min_gap'],1e-12,reason='UNSAFE_SPECTRUM_STOP')
        self.check('mu_bound',sp['analytic_mu_margin']-sp['min_mu_margin'],1e-12,reason='UNSAFE_SPECTRUM_STOP')
        for k in ('H','Jx','Jy','Hxx','Hxy'):self.compare(k+'_hermitian',base[k],kernel.dagger(base[k]))
        self.compare('eigenpair',base['H']@u,u*e[...,None,:]);self.compare('orthonormal',kernel.dagger(u)@u,np.eye(2))
        pp,qq=(kernel.projector(u[..., :,b]) for b in (0,1))
        for name,mat in (('P',pp),('Q',qq)):
            self.compare(name+'_idempotent',mat@mat,mat);self.compare(name+'_trace',kernel.trace(mat),1);self.compare(name+'_hermitian',mat,kernel.dagger(mat))
        self.compare('completeness',pp+qq,np.eye(2));self.compare('orthogonal_projectors',pp@qq,0)
        direct=kernel.direct_derivative(base);ss=kernel.spectral_sums(base)
        self.imaginary('Y_K',direct['Y_K'])
        for k in ('Sx','Sy'):self.imaginary(k,ss[k])
        self.compare('Sx_formula',ss['Sx'],2*(p['a']*np.cos(x)+p['c']*np.cos(x+y)))
        self.compare('Sy_formula',ss['Sy'],2*(p['b']*np.cos(y)+p['c']*np.cos(x+y)))
        self.compare('Fxy_trace',direct['Fxy'],direct['Txy']);self.compare('Fyx_trace',direct['Fyx'],direct['Tyx'])
        self.compare('F_conjugacy',direct['Fyx'],direct['Fxy'].conj())
        fd=expanded.add_dy(geometry.evaluate(u,2*np.pi/256),2*np.pi/256,cid)
        for k in ('gxx','gxy','dgxy','dygxx','Omega'):self.imaginary(k,fd[k])
        diagnostic=expanded.analytic(x,y,p)
        scalar=p['a']*np.sin(x)+p['b']*np.sin(y)+p['c']*np.sin(x+y)
        self.compare('eigenvalues_analytic',e,np.stack((scalar-diagnostic['radius'],scalar+diagnostic['radius']),axis=-1))
        self.compare('gap_scalar_independent',gap,2*diagnostic['radius'])
        ge={}
        for k in ('gxx','gxy','dgxy','dygxx'):
            err=error(fd[k],diagnostic[k]);near=err['label_rms']<=self.cfg['tolerances']['geometry_near_zero_analytic_rms']
            ge[k]=dict(**err,criterion='absolute RMS and max' if near else 'relative L2',near_zero=near)
            if near:
                self.check(k+'_absolute_rms',err['absolute_rms'],1e-10,details=ge[k]);self.check(k+'_absolute_max',err['max_abs'],1e-10)
            else:self.check(k+'_relative',err['relative_l2'],0.0075,strict=True,details=ge[k])
        design=expanded.features(fd,gap,ss['Sx'].real,ss['Sy'].real,cid)
        adiag=expanded.features(diagnostic,gap,ss['Sx'].real,ss['Sy'].real,cid)
        label=direct['Y_K'];self.check('label_nonzero',-float(np.linalg.norm(label.ravel())),0,strict=True,reason='ZERO_REFERENCE_STOP')
        arrays=dict(Y_K=label,X_FD=design,X_analytic=adiag,gap=gap,Sx=ss['Sx'].real,Sy=ss['Sy'].real)
        self.m['arrays'].append(dict(case_id=cid,storage='transient RAM only',fields=metadata(arrays)))
        ids=tuple(np.asarray(self.cfg['witness_indices']).T);wit={k:v[ids] for k,v in arrays.items()};wit.update(kx=x[ids],ky=y[ids])
        wp=OUT/'witnesses'/f'{cid}.npz';np.savez_compressed(wp,**wit)
        self.m['witnesses'].append(dict(case_id=cid,path=wp.relative_to(ROOT).as_posix(),sha256=sha(wp),fields=metadata(wit)))
        self.data[cid]=dict(X=design.reshape(-1,12),Y=label.ravel(),A=adiag.reshape(-1,12))
        self.stats['per_model'][cid]=sufficient(design,label)
        self.m['blocks'].append(dict(case_id=cid,N=256,spectrum=sp,geometry_errors=ge,numerical_quality=True))
        self.event('CASE_COMPLETE',numerical_quality=True);self.flush()

    def evaluations(self,beta):
        return {cid:error(d['X']@beta,d['Y']) for cid,d in self.data.items()}

    def augment_fit(self,fit):
        beta=np.asarray(fit['scaled_coefficients'])/self.scales;fit['beta']=beta.tolist()
        fit['errors']=self.evaluations(beta)
        fit['validation_aggregate']=float(np.sqrt(np.mean([fit['errors'][c]['relative_l2']**2 for c in ('H5','H6')])))
        fit['acceptable']=all(fit['errors'][c]['relative_l2']<0.01 for c in ('H5','H6'))
        return fit

    def learn(self):
        self.context={};training=self.cfg['splits']['training']
        x=np.concatenate([self.data[c]['X'] for c in training]);ycomplex=np.concatenate([self.data[c]['Y'] for c in training]);y=ycomplex.real
        st=sufficient(x,ycomplex);self.stats['training']=st;self.scales=np.sqrt(np.mean(x*x,axis=0))
        self.check('scales_nonzero',-float(self.scales.min()),0,strict=True,reason='SCALING_STOP')
        self.stats['training_scaling']=dict(scales=self.scales.tolist(),method=self.cfg['scaling'],rows=len(y),case_ids=training)
        z=x/self.scales;g=z.T@z/len(y);v=z.T@y/len(y);t=float(y@y/len(y))
        self.stats['scaled_training']=dict(G_over_M=g.tolist(),v_over_M=v.tolist(),t_over_M=t)
        self.event('FULL_OLS_START',rows=len(y));full=fitting.regress(z,y,list(range(12)));self.m['full_ols_calls']+=1
        self.check('training_rank',abs(full['rank']-12),0,reason='RANK_STOP')
        self.check('training_condition',full['condition_number'],1e6,reason='CONDITIONING_STOP')
        self.check('OLS_stationarity',full['stationarity'],1e-10)
        self.m['full_ols']=self.augment_fit(full)
        rawgram=np.asarray(st['G']);means=np.asarray(st['feature_means']);cov=rawgram/len(y)-np.outer(means,means)
        pearson=cov/np.sqrt(np.outer(np.diag(cov),np.diag(cov)))
        self.m['identifiability']=dict(rank=full['rank'],scaled_singular_values=full['singular_values'],scaled_condition_number=full['condition_number'],
            original_feature_norms=st['feature_norms'],training_scales=self.scales.tolist(),
            maximum_absolute_RMS_gram_offdiagonal=float(np.max(np.abs(g-np.diag(np.diag(g))))),
            maximum_absolute_Pearson_correlation=float(np.max(np.abs(pearson-np.eye(12)))),scaled_gram=g.tolist(),Pearson=pearson.tolist())
        lambda_ref=float(np.trace(g)/12);self.m['ridge_lambda_ref']=lambda_ref
        for ratio in self.cfg['ridge']['relative_penalties']:
            lam=ratio*lambda_ref;coef=np.linalg.solve(g+lam*np.eye(12),v);self.m['ridge_calls']+=1
            stat=float(np.max(np.abs((g+lam*np.eye(12))@coef-v))/max(1.,float(np.max(np.abs(v)))))
            self.check('ridge_stationarity_'+str(ratio),stat,1e-10)
            rec=self.augment_fit(dict(relative_lambda=ratio,lambda_value=lam,scaled_coefficients=coef.tolist(),stationarity=stat,
                objective=float(0.5*(t-2*v@coef+coef@g@coef)+0.5*lam*(coef@coef))))
            self.m['ridge'].append(rec)
        self.m['selected_ridge_index']=min(range(11),key=lambda i:self.m['ridge'][i]['validation_aggregate'])
        lam_max=float(np.max(np.abs(v)));self.check('lambda_max_nonzero',-lam_max,0,strict=True,reason='ZERO_REFERENCE_STOP')
        self.m['lambda_max']=lam_max;warm=np.zeros(12);seen={}
        for i in range(31):
            lam=lam_max*10**(-5*i/30);settings=self.cfg['lasso']
            rec=fitting.lasso(g,v,lam,warm,settings['kkt_normalized_tolerance'],settings['max_sweeps'],settings['polish_every'])
            self.m['lasso_problems']+=1;warm=np.asarray(rec['scaled_coefficients'])
            rec.update(path_index=i,lambda_value=lam,beta=(warm/self.scales).tolist(),
                unpenalized_half_mse=float(0.5*(t-2*v@warm+warm@g@warm)),
                penalty=float(lam*np.abs(warm).sum()),objective=float(0.5*(t-2*v@warm+warm@g@warm)+lam*np.abs(warm).sum()))
            self.m['lasso'].append(rec);self.flush()
            self.check('lasso_KKT_'+str(i),rec['kkt_normalized'],settings['kkt_normalized_tolerance'],reason='SPARSE_SOLVER_STOP')
            support=tuple(rec['support'])
            if support and support not in seen:seen[support]=dict(first_lambda=lam,first_path_index=i)
        for support,first in seen.items():
            if support==tuple(range(12)):
                refit=json.loads(json.dumps(self.m['full_ols']));refit['reused_full_OLS']=True
            else:
                refit=fitting.regress(z,y,list(support));self.m['support_ols_calls']+=1
                self.check('support_rank_'+str(list(support)),abs(refit['rank']-len(support)),0,reason='RANK_STOP')
                self.check('support_stationarity_'+str(list(support)),refit['stationarity'],1e-10)
                refit=self.augment_fit(refit);refit['reused_full_OLS']=False
            refit.update(first,refit_id='support_'+str(len(self.m['refits'])))
            self.m['refits'].append(refit)
        for rec in self.m['lasso']:
            rec['refit_id']=next((r['refit_id'] for r in self.m['refits'] if r['support']==rec['support']),None)
        chosen=fitting.select(self.m['refits'],self.cfg['selection']['tie_tolerance'])
        self.m['selection_status']='SELECTED' if chosen is not None else 'NO_ACCEPTABLE_SUPPORT'
        selection=dict(task_id='Q1_2B_T005',status=self.m['selection_status'],selected=chosen,
            scales=self.scales.tolist(),split_manifest_sha256=sha(WORK/'hamiltonian_split_manifest.json'),
            feature_manifest_sha256=sha(WORK/'feature_manifest.json'),reserved_manifest_sha256=self.plan['reserved_manifest_sha256'],
            config_sha256=sha(ROOT/'configs/Q1_2B_T005.json'),plan_sha256=self.m['plan_sha256'],
            splits=self.cfg['splits'],features=self.cfg['features'],E0=1,lambda_max=lam_max,
            lasso_path=self.m['lasso'],support_refits=self.m['refits'],full_OLS=self.m['full_ols'],
            ridge_path=self.m['ridge'],selected_ridge_index=self.m['selected_ridge_index'],ridge_objective=self.cfg['ridge'],
            selection_rule=self.cfg['selection'],source_comparisons_performed=False)
        freeze=OUT/'SELECTION_FREEZE.json';assert not freeze.exists();write(freeze,selection)
        self.m['selection_freeze_sha256']=sha(freeze);self.m['selected']=chosen
        self.event('SELECTION_FROZEN',sha256=sha(freeze),status=self.m['selection_status'],support=chosen['support'] if chosen else None)
        self.flush()

    def post_source(self):
        assert 'qgeom.q1_discovery_post' not in sys.modules
        assert sha(OUT/'SELECTION_FREEZE.json')==self.m['selection_freeze_sha256']
        self.event('SOURCE_COMPARISON_START_AFTER_FREEZE')
        from qgeom.benchmarks.q1_two_band.q1_discovery_post import source_vector
        source=source_vector();chosen=self.m['selected'];src_support=np.flatnonzero(source).tolist()
        self.m['source_comparison']=dict(source_support=src_support,source_beta=source.tolist(),
            selected_support=chosen['support'] if chosen else None,
            support_matches=chosen['support']==src_support if chosen else False,
            coefficient_deviations=(np.asarray(chosen['beta'])-source).tolist() if chosen else None)
        for cid,d in self.data.items():
            self.context=dict(case_id=cid,N=256)
            analytic=error(d['A']@source,d['Y']);fd=error(d['X']@source,d['Y'])
            self.m['source_diagnostics'].append(dict(case_id=cid,analytic=analytic,numerical_FD=fd,
                selected=chosen['errors'][cid] if chosen else None,full_OLS=self.m['full_ols']['errors'][cid],
                selected_Ridge=self.m['ridge'][self.m['selected_ridge_index']]['errors'][cid]))
            self.check('source_analytic_after_freeze',analytic['relative_l2'],1e-10,details=analytic,reason='SOURCE_STOP')
        assert sha(OUT/'SELECTION_FREEZE.json')==self.m['selection_freeze_sha256']
        self.m['source_support_matches']=self.m['source_comparison']['support_matches']

    def run(self):
        try:
            self.initialize()
            for p in self.cfg['models']:self.compute(p)
            self.learn();self.post_source();self.context={}
            for name,value,target in [('solves',self.m['solver_calls'],6),('samples',self.m['matrix_samples'],393216),('full_ols',self.m['full_ols_calls'],1),('ridge',self.m['ridge_calls'],11),('lasso',self.m['lasso_problems'],31)]:
                self.check('exact_'+name,abs(value-target),0)
            self.m.update(complete=True,numerical_quality=True,validation_success=self.m['selected'] is not None)
            self.event('BATCH_COMPLETE',status=self.m['selection_status'],reserved_evaluations=0)
        except BaseException as exc:
            self.m.update(stop_reason=getattr(exc,'reason','IMPLEMENTATION_ERROR'),exception=repr(exc),traceback=traceback.format_exc());self.flush();raise
        self.flush();return self.m
