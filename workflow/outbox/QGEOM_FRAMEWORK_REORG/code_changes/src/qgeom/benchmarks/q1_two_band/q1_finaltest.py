"""Frozen T005 predictor on H7/H8 once; accepted scientific files are immutable."""
from contextlib import contextmanager
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import sys
import traceback

import numpy as np
import qgeom.benchmarks.q1_two_band.q1_kernel as kernel; import qgeom.benchmarks.q1_two_band.q1_geometry as geometry
import qgeom.benchmarks.q1_two_band.q1_discovery_model as model; import qgeom.benchmarks.q1_two_band.q1_discovery_geometry as expanded
from qgeom.benchmarks.q1_two_band.q1_transfer import Evaluation as QA, Stop, error, metadata, read, write, sha
from qgeom.core.domain import periodic_grid

ROOT=Path(__file__).resolve().parents[4]
WORK=ROOT/'workflow/work/Q1_2B_T006'
OUT=ROOT/'workflow/outbox/Q1_2B_T006'
CASES=('H7','H8')


def write_once(path,value):
    with path.open('x',encoding='utf-8') as f:
        f.write(json.dumps(value,indent=2,allow_nan=False)+'\n');f.flush();os.fsync(f.fileno())


@contextmanager
def authorized_cases():
    """Adapt only the old ticket allowlists, never a numerical function or input ID."""
    old_model,old_geometry=model.ALLOWED,expanded.ALLOWED
    assert old_model==old_geometry==('H1','H2','H3','H4','H5','H6')
    model.ALLOWED=expanded.ALLOWED=CASES
    try:yield
    finally:model.ALLOWED,expanded.ALLOWED=old_model,old_geometry


def sufficient(x,y):
    x=x.reshape(-1,12);y=y.ravel();g=x.T@x
    return dict(rows=len(y),G=g.tolist(),v=(x.T@y.real).tolist(),t=float(y.real@y.real),
        imaginary_label_energy=float(y.imag@y.imag),feature_norms=np.sqrt(np.diag(g)).tolist(),
        feature_means=x.mean(axis=0).tolist(),label_l2=float(np.linalg.norm(y)),
        label_mean=[float(y.real.mean()),float(y.imag.mean())])


class Evaluation:
    check=QA.check;compare=QA.compare;imaginary=QA.imaginary

    def __init__(self,output):
        self.output=Path(output);self.plan=read(WORK/'evaluation_plan.json');self.cfg=self.plan['config']
        self.context={};self.data={};self.stats=dict(per_model={})
        self.m=dict(task_id='Q1_2B_T006',complete=False,stop_reason=None,required_failures=[],checks=[],blocks=[],
            solver_calls=0,model_evaluations=0,matrix_samples=0,shifted_solves=0,fits=0,svds=0,optimizations=0,
            arrays=[],witnesses=[],primary_records=[],source_diagnostics=[],exposed_cases=[],
            numerical_quality=False,frozen_prediction_success=None,primary_aggregate_relative_l2=None,
            versions=dict(python=platform.python_version(),numpy=np.__version__,platform=platform.platform()),
            plan_sha256=sha(WORK/'evaluation_plan.json'),selection_sha256=self.cfg['selection_sha256'],
            reserved_sha256=self.cfg['reserved_sha256'],grid_schema=self.cfg['grid_schema'],
            normalizations=dict(algebra='max(abs(a-b))/max(1,max(abs(a)),max(abs(b)))',
                imaginary='max(abs(Im a))/max(1,max(abs(a)))',relative_l2='norm(pred-complex Y_K)/norm(complex Y_K), all grid points',
                integration='arithmetic mean, dkx*dky/(2*pi)^2; absolute diagnostic only'))

    def event(self,name,**extra):
        with (WORK/'exposure_events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),event=name,**self.context,**extra))+'\n')
            f.flush();os.fsync(f.fileno())

    def flush(self):
        write(self.output/'metrics.json',self.m)
        if OUT.exists():write(OUT/'sufficient_statistics.json',self.stats)

    def initialize(self):
        assert os.environ.get('QGEOM_TASK_ID')=='Q1_2B_T006' and os.environ.get('QGEOM_ACCOUNTED_RUN')
        if OUT.exists() or (WORK/'exposure_events.jsonl').exists():raise Stop('EXPOSURE_STOP','Prior attempt exists')
        assert sha(WORK/'evaluation_plan.json')==(WORK/'evaluation_plan.sha256').read_text(encoding='utf-8').strip()
        for k,v in self.plan['thread_environment'].items():assert os.environ.get(k)==v
        for group in ('code_sha256','input_sha256','protected_scientific_files'):
            for rel,h in self.plan[group].items():
                if sha(ROOT/rel)!=h:raise Stop('INPUT_INTEGRITY_STOP',rel)
        assert sha(ROOT/self.cfg['freeze_path'])==self.cfg['selection_sha256']
        assert sha(ROOT/self.cfg['reserved_path'])==self.cfg['reserved_sha256']
        frozen=read(ROOT/self.cfg['freeze_path']);reserved=read(ROOT/self.cfg['reserved_path'])
        assert self.cfg['models']==reserved['models'] and tuple(p['case_id'] for p in reserved['models'])==CASES
        assert self.cfg['features']==frozen['features'] and self.cfg['E0']==frozen['E0']==1
        assert self.cfg['selected_support']==frozen['selected']['support']
        exact=dict(primary=frozen['selected']['beta'],full_OLS=frozen['full_OLS']['beta'],
            selected_Ridge=frozen['ridge_path'][frozen['selected_ridge_index']]['beta'])
        assert exact==self.cfg['predictors']
        self.coefficients={k:np.asarray(v,dtype=np.float64) for k,v in exact.items()}
        assert all(v.shape==(12,) and np.isfinite(v).all() for v in self.coefficients.values())
        assert np.flatnonzero(self.coefficients['primary']).tolist()==self.cfg['selected_support']
        assert 'qgeom.q1_discovery_post' not in sys.modules and 'qgeom.q1_discovery_fit' not in sys.modules
        OUT.mkdir();(OUT/'witnesses').mkdir()
        coefficients=dict(selection_sha256=self.cfg['selection_sha256'],selection_path=self.cfg['freeze_path'],
            primary_support=self.cfg['selected_support'],selected_ridge_index=frozen['selected_ridge_index'],
            predictors=exact,fields=metadata(self.coefficients),byte_order=sys.byteorder,
            coefficient_source='Verbatim stored original-unit beta; no scaling, rounding or refitting')
        write_once(OUT/'FROZEN_COEFFICIENTS.json',coefficients)
        self.m['coefficient_record_sha256']=sha(OUT/'FROZEN_COEFFICIENTS.json')
        self.event('PLAN_AND_INPUTS_VERIFIED',plan_sha256=self.m['plan_sha256'],selection_sha256=self.cfg['selection_sha256'],
            reserved_sha256=self.cfg['reserved_sha256'],coefficients_sha256=self.m['coefficient_record_sha256'])
        self.event('FINAL_TEST_EXPOSURE_START',case_ids=list(CASES),N=256,
            status='EXPOSED_FOREVER',note='Both cases are exposed after this event, including on any partial failure.')
        self.m['exposed_cases']=list(CASES)
        write_once(WORK/'EXPOSURE_RECORD.json',dict(task_id='Q1_2B_T006',case_ids=list(CASES),N=256,status='EXPOSED',
            event_path='workflow/work/Q1_2B_T006/exposure_events.jsonl',selection_sha256=self.cfg['selection_sha256'],
            future_use='Never untouched tests for subsequent development or refitting.'))
        self.flush()

    def primary(self,p):
        cid=p['case_id'];assert cid in CASES;self.context=dict(case_id=cid,N=256)
        self.event('MODEL_EVALUATION_START');x,y=periodic_grid(256)
        self.m['model_evaluations']+=1;base=model.matrices(x,y,p)
        self.event('EIGHSOLVE_START');self.m['solver_calls']+=1;self.m['matrix_samples']+=256**2
        base['energies'],base['vectors']=np.linalg.eigh(base['H'])
        e,u=base['energies'],base['vectors'];gap=e[...,1]-e[...,0]
        rmin=p['s']*(p['m']-abs(p['zx'])-abs(p['zy'])-abs(p['zm']));d0max=sum(abs(p[k]) for k in ('a','b','c'))
        sp=dict(min_gap=float(gap.min()),occupied_min=float(e[...,0].min()),occupied_max=float(e[...,0].max()),
            empty_min=float(e[...,1].min()),empty_max=float(e[...,1].max()),
            min_mu_margin=min(float(-e[...,0].max()),float(e[...,1].min())),analytic_gap_bound=2*rmin,analytic_mu_margin=rmin-d0max)
        block=dict(case_id=cid,N=256,spectrum=sp,geometry_errors={},numerical_quality=False)
        self.m['blocks'].append(block)
        self.check('safe_gap',.5-sp['min_gap'],0,details=sp,reason='UNSAFE_SPECTRUM_STOP')
        self.check('safe_filling',-sp['min_mu_margin'],0,strict=True,reason='UNSAFE_SPECTRUM_STOP')
        self.check('gap_bound',sp['analytic_gap_bound']-sp['min_gap'],1e-12,reason='UNSAFE_SPECTRUM_STOP')
        self.check('mu_bound',sp['analytic_mu_margin']-sp['min_mu_margin'],1e-12,reason='UNSAFE_SPECTRUM_STOP')
        for k in ('H','Jx','Jy','Hxx','Hxy'):self.compare(k+'_hermitian',base[k],kernel.dagger(base[k]))
        self.compare('eigenpair',base['H']@u,u*e[...,None,:]);self.compare('orthonormal',kernel.dagger(u)@u,np.eye(2))
        self.compare('reconstructed_H',(u*e[...,None,:])@kernel.dagger(u),base['H'])
        pp,qq=(kernel.projector(u[..., :,b]) for b in (0,1))
        for name,mat in (('P',pp),('Q',qq)):
            self.compare(name+'_idempotent',mat@mat,mat);self.compare(name+'_trace',kernel.trace(mat),1)
            self.compare(name+'_hermitian',mat,kernel.dagger(mat))
        self.compare('completeness',pp+qq,np.eye(2));self.compare('orthogonal_projectors',pp@qq,0)
        direct=kernel.direct_derivative(base);ss=kernel.spectral_sums(base)
        self.imaginary('Y_K',direct['Y_K'])
        for k in ('Sx','Sy'):self.imaginary(k,ss[k])
        self.compare('Sx_formula',ss['Sx'],2*(p['a']*np.cos(x)+p['c']*np.cos(x+y)))
        self.compare('Sy_formula',ss['Sy'],2*(p['b']*np.cos(y)+p['c']*np.cos(x+y)))
        self.compare('Fxy_trace',direct['Fxy'],direct['Txy']);self.compare('Fyx_trace',direct['Fyx'],direct['Tyx'])
        self.compare('F_conjugacy',direct['Fyx'],direct['Fxy'].conj())
        self.compare('Qx_hermitian',direct['Qx'],kernel.dagger(direct['Qx']))
        self.compare('projector_tangent',qq@direct['Qx']+direct['Qx']@qq,direct['Qx'])
        self.compare('symmetric_kernel_label',(direct['Kpxy']+direct['Kpyx'])/(2j),direct['Y_K'])
        self.compare('antisymmetric_q1_control',direct['Kpxy']-direct['Kpyx'],0)
        fd=expanded.add_dy(geometry.evaluate(u,2*np.pi/256),2*np.pi/256,cid)
        for k in ('gxx','gxy','dgxy','dygxx','Omega'):self.imaginary(k,fd[k])
        design=expanded.features(fd,gap,ss['Sx'].real,ss['Sy'].real,cid)
        self.check('all_12_features_finite',int(np.count_nonzero(~np.isfinite(design))),0)
        label=direct['Y_K'];self.check('label_nonzero',-float(np.linalg.norm(label.ravel())),0,strict=True,reason='ZERO_REFERENCE_STOP')
        pred=design@self.coefficients['primary'];err=error(pred,label)
        arrays=dict(Y_K=label,X_FD=design,prediction=pred,gap=gap,Sx=ss['Sx'],Sy=ss['Sy'])
        fields=metadata(arrays);self.m['arrays'].append(dict(case_id=cid,storage='transient RAM only',fields=fields))
        record=dict(task_id='Q1_2B_T006',case_id=cid,N=256,rows=256**2,status='PERSISTED_PENDING_NUMERICAL_QA',
            selection_sha256=self.cfg['selection_sha256'],coefficient_record_sha256=self.m['coefficient_record_sha256'],
            beta=self.coefficients['primary'].tolist(),support=self.cfg['selected_support'],
            error=err,fields=fields,source_diagnostics_performed=False,analytic_geometry_performed=False)
        path=OUT/f'PRIMARY_{cid}.json';write_once(path,record)
        summary=dict(case_id=cid,path=path.relative_to(ROOT).as_posix(),sha256=sha(path),error=err)
        self.m['primary_records'].append(summary)
        self.event('PRIMARY_PREDICTION_PERSISTED',path=summary['path'],sha256=summary['sha256'],interpretation='Pending numerical QA')
        self.stats['per_model'][cid]=sufficient(design,label)
        ids=tuple(np.asarray(self.cfg['witness_indices']).T)
        witness=dict(k=np.stack((x[ids],y[ids]),axis=-1),grid_indices=np.asarray(self.cfg['witness_indices']),
            Y_K=label[ids],X_FD=design[ids],selected_features=design[ids][:,self.cfg['selected_support']],prediction=pred[ids])
        wp=OUT/'witnesses'/f'{cid}_N256.npz';np.savez_compressed(wp,**witness)
        self.m['witnesses'].append(dict(case_id=cid,path=wp.relative_to(ROOT).as_posix(),sha256=sha(wp),fields=metadata(witness)))
        self.data[cid]=dict(x=x,y=y,gap=gap,ss=ss,fd=fd,X=design,Y=label,e=e,block=block)
        self.flush()

    def verify_primary_records(self):
        assert len(self.m['primary_records'])==2
        for record in self.m['primary_records']:assert sha(ROOT/record['path'])==record['sha256']

    def geometry_qa(self,p):
        self.verify_primary_records();cid=p['case_id'];self.context=dict(case_id=cid,N=256)
        self.event('ANALYTIC_GEOMETRY_START_AFTER_PRIMARY_PERSISTENCE')
        d=self.data[cid];x,y=d['x'],d['y'];analytic=expanded.analytic(x,y,p)
        scalar=p['a']*np.sin(x)+p['b']*np.sin(y)+p['c']*np.sin(x+y)
        self.compare('eigenvalues_analytic',d['e'],np.stack((scalar-analytic['radius'],scalar+analytic['radius']),axis=-1))
        self.compare('gap_scalar_independent',d['gap'],2*analytic['radius'])
        tol=self.cfg['tolerances']
        for k in ('gxx','gxy','dgxy','dygxx'):
            err=error(d['fd'][k],analytic[k]);near=err['label_rms']<=tol['geometry_near_zero_analytic_rms']
            rec=dict(**err,criterion='absolute RMS and max' if near else 'relative L2',near_zero=near)
            d['block']['geometry_errors'][k]=rec
            if near:
                self.check(k+'_absolute_rms',err['absolute_rms'],tol['geometry_absolute_rms'],details=rec)
                self.check(k+'_absolute_max',err['max_abs'],tol['geometry_absolute_max'])
            else:self.check(k+'_relative',err['relative_l2'],tol['geometry_relative'],strict=True,details=rec)
        d['analytic']=analytic;d['block']['numerical_quality']=True;self.flush()

    def decide_primary(self):
        self.verify_primary_records();self.context={}
        self.m['numerical_quality']=all(b['numerical_quality'] for b in self.m['blocks']) and len(self.m['blocks'])==2
        assert self.m['numerical_quality']
        errors=[r['error']['relative_l2'] for r in self.m['primary_records']]
        self.m['primary_aggregate_relative_l2']=float(np.sqrt(np.mean(np.square(errors))))
        self.m['frozen_prediction_success']=all(r<self.cfg['primary_rule']['per_case_relative_l2_limit'] for r in errors)
        result=dict(task_id='Q1_2B_T006',numerical_quality=True,
            frozen_prediction_success=self.m['frozen_prediction_success'],
            aggregate_relative_l2=self.m['primary_aggregate_relative_l2'],rule=self.cfg['primary_rule'],
            cases=self.m['primary_records'],coefficient_record_sha256=self.m['coefficient_record_sha256'],
            source_diagnostics_performed=False)
        write_once(OUT/'PRIMARY_TEST_RESULT.json',result)
        self.m['primary_test_result_sha256']=sha(OUT/'PRIMARY_TEST_RESULT.json')
        self.event('PRIMARY_DECISION_PERSISTED',sha256=self.m['primary_test_result_sha256'],success=self.m['frozen_prediction_success'])
        self.flush()

    def post_source(self):
        self.verify_primary_records()
        assert sha(OUT/'PRIMARY_TEST_RESULT.json')==self.m['primary_test_result_sha256']
        assert 'qgeom.q1_discovery_post' not in sys.modules
        self.context={};self.event('SOURCE_DIAGNOSTICS_START_AFTER_PRIMARY_DECISION')
        from qgeom.benchmarks.q1_two_band.q1_discovery_post import source_vector
        source=source_vector()
        self.m['source_comparison']=dict(source_beta=source.tolist(),source_support=np.flatnonzero(source).tolist(),
            selected_support=self.cfg['selected_support'],
            coefficient_deviations=(self.coefficients['primary']-source).tolist(),post_test_only=True)
        for cid,d in self.data.items():
            self.context=dict(case_id=cid,N=256)
            adiag=expanded.features(d['analytic'],d['gap'],d['ss']['Sx'].real,d['ss']['Sy'].real,cid)
            self.m['source_diagnostics'].append(dict(case_id=cid,analytic=error(adiag@source,d['Y']),
                numerical_FD=error(d['X']@source,d['Y']),
                full_OLS=error(d['X']@self.coefficients['full_OLS'],d['Y']),
                selected_Ridge=error(d['X']@self.coefficients['selected_Ridge'],d['Y'])))
        self.verify_primary_records();assert sha(OUT/'PRIMARY_TEST_RESULT.json')==self.m['primary_test_result_sha256']

    def run(self):
        try:
            self.initialize()
            with authorized_cases():
                for p in self.cfg['models']:self.primary(p)
                for p in self.cfg['models']:self.geometry_qa(p)
                self.decide_primary()
                if self.m['frozen_prediction_success']:self.post_source()
                else:self.m['stop_reason']='REQUIRED_SCIENTIFIC_CRITERION_FAILED'
            self.context={}
            for name,value,target in [('eigh',self.m['solver_calls'],2),('model',self.m['model_evaluations'],2),('samples',self.m['matrix_samples'],131072)]:
                self.check('exact_'+name,abs(value-target),0)
            assert 'qgeom.q1_discovery_fit' not in sys.modules
            self.m['complete']=True;self.event('BATCH_COMPLETE',success=self.m['frozen_prediction_success'],stop_reason=self.m['stop_reason'])
        except BaseException as exc:
            self.m.update(stop_reason=getattr(exc,'reason','IMPLEMENTATION_ERROR'),exception=repr(exc),traceback=traceback.format_exc())
            self.flush();raise
        self.flush();return self.m
