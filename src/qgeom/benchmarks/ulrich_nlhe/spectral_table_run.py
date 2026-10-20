"""T006: bounded spectral coefficient measurements, no function learning."""
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import sys
import traceback
import unittest
import numpy as np
import scipy
from scipy.stats import qmc
from qgeom.core.affine import affine_jets, rescale_homogeneous
from qgeom.discovery.tomography import tomograph_coefficients
from qgeom.observables.nonlinear_dc import NonlinearDCGreenFunction
from qgeom.observables.tensor_projection import project_quadratic_tensor, cubic_power
from qgeom.validation.freeze import freeze_record, require_frozen_record
from qgeom.validation.provenance import jsonable
from .identifiability_run import JetBank, evaluate_geometry
from .identifiability_grammar import candidates, NAMES
from .response_span_run import read, sha, write, arrays, load, table, error_metrics, prediction_gate
from .run import eigenbasis_diagnostic

ROOT=Path(__file__).resolve().parents[4]
TASK='ULRICH_NLHE_T006'
WORK=ROOT/'workflow/work'/TASK
UPSTREAM=ROOT/'workflow/outbox/ULRICH_NLHE_T005'
PRIMARY='richardson_from_T004'
BACKENDS=(PRIMARY,'fine_h0.0005','coarse_h0.001')
COMPONENTS={'yxx':(1,0,0),'xyy':(0,1,1)}


def permitted_row(rows,point_id):
    if not isinstance(point_id,int) or not 0<=point_id<128:
        raise PermissionError('Reserved or invalid spectral point: parameter records only')
    row=rows[point_id]
    if row['point_id']!=point_id or row['role'] not in ('future_function_training','future_function_development'):
        raise PermissionError('Spectral role/identity mismatch')
    return row


def calibration_scales(phi,y):
    if phi.shape!=(32,11) or y.shape!=(32,):
        raise ValueError('Exactly 32 calibration rows and 11 columns required')
    d=np.sqrt(np.mean(phi**2,axis=0));b=float(np.sqrt(np.mean(y*y)))
    if not np.isfinite(d).all() or not np.isfinite(b) or np.any(d<=0):
        raise ValueError('Finite nonzero calibration column scales required')
    return d,b


def authorize_validation(directory,design_hash,point_id):
    frozen=require_frozen_record(directory/'COEFFICIENT_FREEZE.json')
    if frozen['design_sha256']!=design_hash or frozen['point_id']!=point_id:
        raise PermissionError('Coefficient freeze identity mismatch')
    transfer=read(directory/'transfer_gate.json')
    if not transfer['passed'] or transfer['coefficient_freeze_sha256']!=sha(directory/'COEFFICIENT_FREEZE.json'):
        raise PermissionError('Validation response access requires frozen-vector transfer pass')
    return frozen


class ScientificStop(RuntimeError):
    def __init__(self,status,reason):super().__init__(reason);self.status=status


class SpectralAudit:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
            raise PermissionError('Use the accounted T006 runner')
        self.cfg=read(ROOT/'configs/ULRICH_NLHE_T006.json');self.plan=read(WORK/'PLAN.json')
        self.sources=read(WORK/'source_manifest.json')
        for path,digest in {**self.sources,**self.plan['input_hashes']}.items():
            if sha(ROOT/path)!=digest:raise PermissionError('Source/input identity drift: '+path)
        self.m=read(WORK/'metrics.json') if (WORK/'metrics.json').exists() else dict(task_id=TASK,
            status='IMPLEMENTING',prepared=False,completed_ids=[],raw_component_evaluations=0,
            eigenbasis_component_checks=0,primary_solves=0,sentinel_solves=0,
            transformed_geometry_locations=0,synthetic_raw_checks=0,reserved_response_evaluations=0,
            checks_passed=0,checks_failed=0,next_task_authorized=False)
        if (WORK/'STOP.json').exists() or self.m['status']!='IMPLEMENTING':
            raise PermissionError('Task complete or stopped; reuse saved evidence')
        self.names=self.cfg['canonical_order'];self.degrees=[self.cfg['homogeneity_degrees'][n] for n in self.names]
        self.base=None

    def flush(self):write(WORK/'metrics.json',self.m)

    def event(self,event,**value):
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(jsonable(dict(event=event,utc=datetime.now(timezone.utc).isoformat(),**value)))+'\n')
            f.flush();os.fsync(f.fileno())

    def gate(self,name,passed,status='FAILED',**details):
        record=dict(check=name,passed=bool(passed),**details)
        with (WORK/'checks.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(jsonable(record))+'\n')
        self.m['checks_passed' if passed else 'checks_failed']+=1
        if not passed:
            self.flush();raise ScientificStop(status,name)

    def design(self):
        value=require_frozen_record(WORK/'T006_SPECTRAL_DESIGN_FREEZE.json')
        if value['source_hashes']!=self.sources or value['plan']!=self.plan:
            raise PermissionError('Spectral freeze identity changed')
        return value

    def prepare(self):
        if self.m['prepared']:
            self.design();self.event('reuse_completed_prepare');return
        if (WORK/'T006_SPECTRAL_DESIGN_FREEZE.json').exists():
            raise PermissionError('Partial preparation requires diagnosed review, never regenerate silently')
        draw=qmc.Sobol(d=2,scramble=True,seed=2026101906).random_base2(m=8)
        records=[]
        for i,(u1,u2) in enumerate(draw[:160]):
            center=-2.5+5*u1;gap=1.5+3*u2
            records.append(dict(point_id=i,role='future_function_training' if i<96 else
                ('future_function_development' if i<128 else 'reserved_spectral_final_UNEVALUATED'),
                u1=float(u1),u2=float(u2),xi_minus=float(center-gap/2),xi_plus=float(center+gap/2),
                Gamma=.18,temperature=0.,center=float(center),gap=float(gap),**{'lambda':float(gap/3.5)}))
        versions=dict(python=sys.version,executable=sys.executable,numpy=np.__version__,scipy=scipy.__version__)
        freeze_record(WORK/'T006_SPECTRAL_DESIGN_FREEZE.json',dict(task_id=TASK,version='1.0',
            config=self.cfg,plan=self.plan,source_hashes=self.sources,versions=versions,
            generator='scipy.stats.qmc.Sobol(d=2,scramble=True,seed=2026101906).random_base2(m=8)',
            generated_points=256,used_parameter_records=160,spectral_rows=records,
            reserved_parameter_only_ids=list(range(128,160)),response_normalization='provisional_S8_unit_integral'))
        write(WORK/'versions.json',versions);table(WORK/'spectral_parameters.csv',records)
        self.event('spectral_design_frozen',sha256=sha(WORK/'T006_SPECTRAL_DESIGN_FREEZE.json'))
        sys.path.insert(0,str(ROOT/'tests'))
        result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromName('test_ulrich_spectral_table'))
        self.m['tests']=dict(run=result.testsRun,failures=len(result.failures),errors=len(result.errors))
        self.gate('focused_tests',result.wasSuccessful())
        jets=load(UPSTREAM/'T004_inputs/local_jets.npz')
        arrays(WORK/'base_jets.npz',**{k:v[:64] for k,v in jets.items()})
        features=load(UPSTREAM/'features.npz');base={k:features[k][0] for k in BACKENDS}
        indices=[NAMES.index(n) for n in self.names]
        coarse=load(UPSTREAM/'T004_inputs/local_jet_candidates_h0.001.npz')['hall'][:64,indices]
        fine=load(UPSTREAM/'T004_inputs/local_jet_candidates_h0.0005.npz')['hall'][:64,indices]
        self.gate('cached_backend_identity',np.array_equal(coarse,base['coarse_h0.001']) and
            np.array_equal(fine,base['fine_h0.0005']) and np.array_equal((4*fine-coarse)/3,base[PRIMARY]))
        arrays(WORK/'base_features.npz',**base)
        write(WORK/'feature_reconstruction.json',dict(canonical_order=self.names,degrees=self.degrees,
            base_energies=[-2.,1.5],base_center=-.25,base_gap=3.5,
            rule='full_tensor[:,a,:,:,:] = base[:,a,:,:,:] * (gap/3.5)**degree[a]',
            unknown_coefficient_rescaling_assumed=False,primary=PRIMARY,
            exact_geometry_claim=False,reserved_spectra_features_constructed=False))
        self.affine_control()
        self.m['prepared']=True;self.flush();self.event('affine_control_passed_before_responses')

    def affine_control(self):
        jets=load(WORK/'base_jets.npz');features=load(WORK/'base_features.npz')
        indices=self.cfg['affine_geometry_check']['indices'];centers=self.cfg['affine_geometry_check']['center_gap']
        transformed=[]
        for center,gap in centers:
            transformed.append(affine_jets(jets['H0'][indices],jets['J'][indices],jets['Hessian'][indices],
                center=center,base_center=-.25,scale=gap/3.5))
        bank=JetBank({k:np.concatenate([x[k] for x in transformed]) for k in ('H0','J','Hessian')})
        evaluated=[]
        offsets=[(0.,0.)]+[(h*s if axis==0 else 0.,h*s if axis==1 else 0.)
            for h in (.001,.0005) for axis in (0,1) for s in (1,-1)]
        for q in offsets:
            self.m['transformed_geometry_locations']+=12;self.flush()
            self.gate('geometry_location_cap',self.m['transformed_geometry_locations']<=108)
            self.event('transformed_geometry_attempt',offset=q,probes=12)
            primitives,_,_=evaluate_geometry(bank,np.asarray(q));evaluated.append(primitives)
            self.gate('affine_sample_finite_gap',all(np.isfinite(x).all() for x in primitives.values()) and
                np.all(primitives['energies'][:,1]>primitives['energies'][:,0]),offset=q,
                minimum_gap=float(np.min(np.diff(primitives['energies'],axis=-1))))
        direct={}
        for step,h in enumerate((.001,.0005)):
            start=1+4*step
            dg=np.stack([(evaluated[start+2*a]['metric'][:,0]-evaluated[start+2*a+1]['metric'][:,0])/(2*h) for a in range(2)],axis=1)
            do=np.stack([(evaluated[start+2*a]['curvature'][:,0]-evaluated[start+2*a+1]['curvature'][:,0])/(2*h) for a in range(2)],axis=1)
            _,hall,_=candidates(evaluated[0],dg,do)
            direct['coarse_h0.001' if step==0 else 'fine_h0.0005']=hall[:,[NAMES.index(n) for n in self.names]]
        direct[PRIMARY]=(4*direct['fine_h0.0005']-direct['coarse_h0.001'])/3
        rows=[];saved={}
        for backend in BACKENDS:
            expected=np.concatenate([rescale_homogeneous(features[backend][indices],gap/3.5,self.degrees) for _,gap in centers])
            saved['direct_'+backend]=direct[backend];saved['expected_'+backend]=expected
            for k in range(12):
                error=error_metrics(expected[k],direct[backend][k])
                passed=error['maximum_absolute']<=1e-10 or error['relative_L2']<=1e-9
                rows.append(dict(transform=k//6,base_index=indices[k%6],backend=backend,**error,passed=passed))
        # Independent center-energy/HF jet controls need no extra geometry evaluation.
        basej=jets['J'][indices];baseh=jets['Hessian'][indices]
        velocity=np.stack([np.diagonal(basej[:,a],axis1=-2,axis2=-1).real for a in range(2)],axis=-1)
        hessian=np.empty((6,2,2,2))
        energy=np.array([-2.,1.5])
        for n in range(2):
            other=1-n
            for a in range(2):
                for b in range(2):
                    hessian[:,n,a,b]=baseh[:,a,b,n,n].real+2*(basej[:,a,n,other]*basej[:,b,other,n]).real/(energy[n]-energy[other])
        checks=[]
        expected_e=np.concatenate([np.tile([c-g/2,c+g/2],(6,1)) for c,g in centers])
        expected_v=np.concatenate([velocity*(g/3.5) for _,g in centers])
        expected_h=np.concatenate([hessian*(g/3.5) for _,g in centers])
        for name,expected in [('energies',expected_e),('velocities',expected_v),('hessians',expected_h)]:
            error=error_metrics(expected,evaluated[0][name]);passed=error['maximum_absolute']<=1e-10 or error['relative_L2']<=1e-9
            checks.append(dict(quantity=name,**error,passed=passed));saved[name]=evaluated[0][name];saved['expected_'+name]=expected
        saved['all_location_energies']=np.stack([p['energies'] for p in evaluated])
        arrays(WORK/'affine_geometry_controls.npz',**saved)
        table(WORK/'affine_feature_checks.csv',rows);table(WORK/'affine_energy_jet_checks.csv',checks)
        self.gate('affine_full_tensor_features',all(r['passed'] for r in rows),status='FAILED')
        self.gate('affine_energy_velocity_Hessian',all(r['passed'] for r in checks),status='FAILED')

    def get_base(self):
        if self.base is None:self.base=(load(WORK/'base_jets.npz'),load(WORK/'base_features.npz'))
        return self.base

    def raw(self,row,stage,group):
        permitted_row(self.design()['spectral_rows'],row['point_id'])
        if stage=='validation':authorize_validation(group,sha(WORK/'T006_SPECTRAL_DESIGN_FREEZE.json'),row['point_id'])
        elif stage!='calibration':raise ValueError('Unknown stage')
        p=group/(stage+'_raw.npz');cache=read(group/'cache.json') if (group/'cache.json').exists() else {}
        if p.exists():
            if cache.get(p.name)!=sha(p):raise PermissionError('Incomplete/changed raw cache')
            self.event('raw_cache_reused',point_id=row['point_id'],stage=stage);return load(p)
        jets,_=self.get_base();ix=np.arange(32) if stage=='calibration' else np.arange(32,64)
        changed=affine_jets(jets['H0'][ix],jets['J'][ix],jets['Hessian'][ix],center=row['center'],base_center=-.25,scale=row['lambda'])
        h,j,hess=changed['H0'],changed['J'],changed['Hessian'];raw=np.empty((32,2,2,2))
        observable=NonlinearDCGreenFunction(temperature=0.,chemical_potential=0.,gamma=.18)
        self.event('raw_stage_opened',point_id=row['point_id'],stage=stage,local_indices=ix.tolist())
        for a,b,c in self.cfg['physics']['all_raw_components']:
            component=group/f'{stage}_component_{a}{b}{c}.npz'
            if component.exists():
                if cache.get(component.name)!=sha(component):raise PermissionError('Changed partial component cache')
                values=load(component)['values']
                self.event('raw_component_reused',point_id=row['point_id'],stage=stage,component=[a,b,c])
            else:
                self.m['raw_component_evaluations']+=32;self.flush()
                self.gate('production_component_cap',self.m['raw_component_evaluations']<=49152)
                self.event('raw_component_attempt',point_id=row['point_id'],stage=stage,component=[a,b,c],scalar_evaluations=32)
                values=observable.evaluate(h,j[:,a],j[:,b],j[:,c],hess[:,b,c])
                arrays(component,values=values,local_indices=ix);cache[component.name]=sha(component);write(group/'cache.json',cache)
            raw[:,a,b,c]=values;raw[:,a,c,b]=values
        projection=project_quadratic_tensor(raw)
        arrays(p,raw=raw,hall=projection.hall,ohmic=projection.ohmic,local_indices=ix)
        cache[p.name]=sha(p);write(group/'cache.json',cache)
        scale=max(float(np.max(np.abs(raw))),1e-30)
        checks={'input_exchange':raw-raw.swapaxes(-1,-2),'reconstruction':raw-projection.hall-projection.ohmic,
            'Hall_idempotence':project_quadratic_tensor(projection.hall).hall-projection.hall,
            'Ohmic_full_symmetry':projection.ohmic-projection.ohmic.swapaxes(-1,-3),
            'Hall_yxx_identity':projection.hall[:,1,0,0]-(2/3)*(raw[:,1,0,0]-raw[:,0,0,1]),
            'Hall_xyy_identity':projection.hall[:,0,1,1]-(2/3)*(raw[:,0,1,1]-raw[:,1,0,1])}
        records=[]
        for name,error in checks.items():
            absolute=float(np.max(np.abs(error)));records.append(dict(check=name,absolute=absolute,normalized=absolute/scale,passed=absolute/scale<=1e-10))
        for field in self.plan['cubic_power_fields']:
            absolute=float(np.max(np.abs(cubic_power(projection.hall,np.array(field)))))
            normalized=absolute/(scale*np.linalg.norm(field)**3)
            records.append(dict(check='zero_power_'+str(field),absolute=absolute,normalized=float(normalized),passed=normalized<=1e-10))
        table(group/(stage+'_tensor_checks.csv'),records)
        self.gate('raw_tensor_'+stage,all(r['passed'] for r in records),point_id=row['point_id'])
        return load(p)

    def sentinel_raw(self,row,raw,group):
        jets,_=self.get_base();ix=self.cfg['sentinel_local_indices']
        changed=affine_jets(jets['H0'][ix],jets['J'][ix],jets['Hessian'][ix],center=row['center'],base_center=-.25,scale=row['lambda'])
        records=[]
        for k,i in enumerate(ix):
            for a,b,c in self.cfg['physics']['all_raw_components']:
                self.m['eigenbasis_component_checks']+=1;self.flush()
                self.gate('eigenbasis_cap',self.m['eigenbasis_component_checks']<=72)
                self.event('eigenbasis_attempt',point_id=row['point_id'],local_index=i,component=[a,b,c])
                reference,_=eigenbasis_diagnostic((changed['H0'][k],changed['J'][k,a],changed['J'][k,b],changed['J'][k,c],changed['Hessian'][k,b,c]),0.,.18)
                err=error_metrics(np.array([reference.item()]),np.array([raw['raw'][i,a,b,c]]))
                passed=err['maximum_absolute']<=1e-12 or (err['relative_L2'] is not None and err['relative_L2']<=1e-10)
                records.append(dict(point_id=row['point_id'],local_index=i,component=f'{a};{b}{c}',**err,passed=passed))
        table(group/'raw_eigenbasis_checks.csv',records)
        self.gate('sentinel_raw_checks',all(x['passed'] for x in records),point_id=row['point_id'])

    def fit(self,row,phi,y,d,b,backend,group):
        key='primary_solves' if backend==PRIMARY else 'sentinel_solves'
        self.m[key]+=3;self.flush();self.gate(key+'_cap',self.m[key]<=(384 if backend==PRIMARY else 24))
        self.event('tomography_attempt',point_id=row['point_id'],backend=backend,solves=3,calibration_only=True)
        result=tomograph_coefficients((y/b)[None],(phi/d)[None],
            {'xi_minus':[row['xi_minus']],'xi_plus':[row['xi_plus']]},[f"spectral_{row['point_id']:03d}"],
            dict(subsets=self.cfg['base_bank']['subsets'],max_condition=100,max_residual=1e-8,max_subset_discrepancy=1e-6,near_zero_norm=1e-12))
        theta=result.coefficients[0];subtheta=result.subset_coefficients[0]
        beta=b*theta/d;subbeta=b*subtheta/d
        pred=phi@beta;errors=error_metrics(y,pred)
        discrepancy=float(np.linalg.norm(subtheta[0]-subtheta[1])/max(np.linalg.norm(theta),1e-30))
        roundtrip=float(np.linalg.norm(beta*d/b-theta)/max(np.linalg.norm(theta),1e-30))
        passed=errors['relative_L2']<=1e-8 and discrepancy<=1e-6 and roundtrip<=1e-12 and np.isfinite(beta).all()
        record=dict(point_id=row['point_id'],backend=backend,**errors,theta_subset_relative_discrepancy=discrepancy,
            roundtrip_relative=roundtrip,passed=bool(passed),primary=backend==PRIMARY)
        result.save(group/(backend+'_tomography.json'))
        arrays(group/(backend+'_coefficients.npz'),beta=beta,theta=theta,subset_beta=subbeta,subset_theta=subtheta,
            subset_beta_difference=subbeta[0]-subbeta[1],subset_theta_difference=subtheta[0]-subtheta[1],d=d,b=np.asarray(b))
        arrays(group/(backend+'_calibration_prediction.npz'),truth=y,prediction=pred,residual=pred-y)
        write(group/(backend+'_fit_metrics.json'),record)
        return beta,record

    def prediction_records(self,row,raw,features,betas,local,group,stage):
        records=[];sensitivity=[];saved={}
        for backend,beta in betas.items():
            for component,(a,b,c) in COMPONENTS.items():
                truth=raw['hall'][:,a,b,c];pred=features[backend][local,...,a,b,c]@beta
                err=error_metrics(truth,pred);gate=prediction_gate(err)
                records.append(dict(point_id=row['point_id'],stage=stage,backend=backend,component=component,**err,**gate,
                    primary_gate=backend==PRIMARY and (stage=='validation' or component=='xyy')))
                saved[backend+'_'+component]=pred;saved[backend+'_'+component+'_residual']=pred-truth
        for component,(a,b,c) in COMPONENTS.items():
            truth=raw['hall'][:,a,b,c]
            primary=features[PRIMARY][local,...,a,b,c]@betas[PRIMARY]
            fine=features['fine_h0.0005'][local,...,a,b,c]@betas[PRIMARY]
            err=error_metrics(truth,truth+fine-primary)
            sensitivity.append(dict(point_id=row['point_id'],stage=stage,component=component,
                change_absolute_RMS=err['absolute_RMS'],change_relative_to_signal=err['relative_L2'],
                change_maximum_absolute=err['maximum_absolute']))
            saved['frozen_beta_fine_'+component]=fine
        arrays(group/(stage+'_predictions.npz'),**saved)
        table(group/(stage+'_prediction_errors.csv'),records);table(group/(stage+'_derivative_sensitivity.csv'),sensitivity)
        return records

    def measure_one(self,point_id):
        design=self.design();row=permitted_row(design['spectral_rows'],point_id)
        if not self.m['prepared']:raise PermissionError('Affine controls must pass first')
        group=WORK/'groups'/f'{point_id:03d}';group.mkdir(parents=True,exist_ok=True)
        if (group/'COMPLETE.json').exists():
            complete=read(group/'COMPLETE.json')
            for name,digest in complete['artifact_hashes'].items():
                if sha(group/name)!=digest:raise PermissionError('Completed group evidence changed')
            self.event('completed_group_reused',point_id=point_id);return
        if (group/'COEFFICIENT_FREEZE.json').exists():
            raise PermissionError('Partial post-fit group requires explicit diagnosed continuation, not repeat fitting')
        write(group/'point.json',row)
        _,base=self.get_base();features={k:rescale_homogeneous(v,row['lambda'],self.degrees) for k,v in base.items()}
        raw=self.raw(row,'calibration',group)
        sentinel=point_id in self.cfg['sentinel_spectral_indices']
        if sentinel:self.sentinel_raw(row,raw,group)
        phi=features[PRIMARY][:32,...,1,0,0];y=raw['hall'][:,1,0,0]
        d,b=calibration_scales(phi,y);arrays(group/'scales.npz',d=d,b=np.asarray(b))
        self.gate('calibration_signal',b>1e-10,status='INCONCLUSIVE_LOCAL_SIGNAL',point_id=point_id,signal_RMS=b)
        ranks=[]
        for name,indices in [('full',list(range(32))),('first',list(range(16))),('second',list(range(16,32)))]:
            singular=np.linalg.svd(phi[indices]/d,compute_uv=False)
            rank=int(np.count_nonzero(singular>singular[0]*1e-10));condition=float(singular[0]/singular[-1])
            ranks.append(dict(point_id=point_id,subset=name,rank=rank,common_calibration_scaled_condition=condition,
                singular_values=singular.tolist(),passed=rank==11 and condition<=100))
        write(group/'rank_conditioning.json',ranks)
        self.gate('calibration_rank_conditioning',all(r['passed'] for r in ranks),status='SPAN_NOT_ESTABLISHED',point_id=point_id)
        beta,primary=self.fit(row,phi,y,d,b,PRIMARY,group);betas={PRIMARY:beta}
        # Only yxx calibration information is used before the coefficient freeze.
        if sentinel:
            for backend in BACKENDS[1:]:betas[backend],_=self.fit(row,features[backend][:32,...,1,0,0],y,d,b,backend,group)
        if not primary['passed']:
            change=error_metrics(y,y+(features['fine_h0.0005'][:32,...,1,0,0]@beta-phi@beta))
            ratio=primary['absolute_RMS']/max(change['absolute_RMS'],1e-30)
            write(group/'failure_derivative_sensitivity.json',dict(**change,residual_to_sensitivity=ratio))
            self.gate('primary_calibration',False,status='SPAN_NOT_ESTABLISHED' if ratio>10 else 'INCONCLUSIVE_DERIVATIVE_ACCURACY',point_id=point_id,metrics=primary)
        self.gate('primary_calibration',True,point_id=point_id,metrics=primary)
        hashes={name:sha(group/name) for name in ['calibration_raw.npz','scales.npz',PRIMARY+'_coefficients.npz','rank_conditioning.json']}
        freeze_record(group/'COEFFICIENT_FREEZE.json',dict(task_id=TASK,point_id=point_id,row=row,
            design_sha256=sha(WORK/'T006_SPECTRAL_DESIGN_FREEZE.json'),source_manifest_sha256=sha(WORK/'source_manifest.json'),
            input_hashes=self.plan['input_hashes'],base_features_sha256=sha(WORK/'base_features.npz'),
            calibration_hashes=hashes,beta=beta,d=d,b=b,canonical_order=self.names,calibration_local_indices=list(range(32))))
        self.event('coefficients_frozen',point_id=point_id,sha256=sha(group/'COEFFICIENT_FREEZE.json'))
        transfer=self.prediction_records(row,raw,features,betas,slice(0,32),group,'transfer')
        passed=all(r['passed'] for r in transfer if r['primary_gate'])
        write(group/'transfer_gate.json',dict(passed=passed,coefficient_freeze_sha256=sha(group/'COEFFICIENT_FREEZE.json')))
        self.gate('frozen_xyy_transfer',passed,status='SPAN_NOT_ESTABLISHED',point_id=point_id)
        self.event('transfer_passed',point_id=point_id)
        validation=self.raw(row,'validation',group)
        records=self.prediction_records(row,validation,features,betas,slice(32,64),group,'validation')
        self.gate('response_withheld_validation',all(r['passed'] for r in records if r['primary_gate']),status='SPAN_NOT_ESTABLISHED',point_id=point_id)
        for name,digest in hashes.items():self.gate('frozen_calibration_unchanged',sha(group/name)==digest,point_id=point_id,artifact=name)
        complete=dict(point_id=point_id,status='PASSED',artifact_hashes={p.name:sha(p) for p in group.iterdir() if p.is_file()})
        write(group/'COMPLETE.json',complete)
        self.m['completed_ids'].append(point_id);self.flush();self.event('group_completed',point_id=point_id)

    def measure(self,start,stop):
        if not 0<=start<stop<=128 or start%4 or stop%4:raise ValueError('Aligned permitted groups of at most four')
        for first in range(start,stop,4):
            self.event('batch_started',point_ids=list(range(first,first+4)),maximum_batch_spectra=4)
            for point_id in range(first,first+4):self.measure_one(point_id)
            print(json.dumps(dict(batch=first//4,completed=len(self.m['completed_ids']))),flush=True)
        if len(self.m['completed_ids'])==128:self.finish()

    def finish(self):
        self.gate('all_128_groups_complete',sorted(self.m['completed_ids'])==list(range(128)))
        rows=[];betas=[];thetas=[];sub=[];ds=[];bs=[];raw=[];hall=[];ohmic=[]
        for point_id in range(128):
            group=WORK/'groups'/f'{point_id:03d}';row=read(group/'point.json')
            fit=load(group/(PRIMARY+'_coefficients.npz'))
            rows.append({k:row[k] for k in ('point_id','role','xi_minus','xi_plus','Gamma','temperature','center','gap','lambda')}
                | {'beta_'+name:float(value) for name,value in zip(self.names,fit['beta'])})
            betas.append(fit['beta']);thetas.append(fit['theta']);sub.append(fit['subset_beta']);ds.append(fit['d']);bs.append(fit['b'])
            for key,target in [('raw',raw),('hall',hall),('ohmic',ohmic)]:
                target.append(np.concatenate([load(group/'calibration_raw.npz')[key],load(group/'validation_raw.npz')[key]]))
        table(WORK/'coefficient_table.csv',rows)
        arrays(WORK/'coefficient_table.npz',point_ids=np.arange(128),beta=np.stack(betas),theta=np.stack(thetas),
            subset_beta=np.stack(sub),column_scales=np.stack(ds),target_scales=np.asarray(bs))
        arrays(WORK/'measured_tensors.npz',point_ids=np.arange(128),raw=np.stack(raw),hall=np.stack(hall),ohmic=np.stack(ohmic))
        self.gate('final_production_counts',self.m['raw_component_evaluations']==49152 and self.m['eigenbasis_component_checks']==72
            and self.m['primary_solves']==384 and self.m['sentinel_solves']==24 and self.m['transformed_geometry_locations']==108
            and self.m['reserved_response_evaluations']==0)
        self.m['status']='COEFFICIENT_TABLE_READY';self.flush()
        write(WORK/'CHECKPOINT_DECISION.json',dict(task_id=TASK,status=self.m['status'],measured_spectra=128,
            training_spectra=96,development_spectra=32,reserved_parameters=32,reserved_responses=0,
            energy_functions_fitted=False,exact_formula=False,next_task_authorized=False))
        self.event('scientific_outcome',status=self.m['status'])


def main():
    audit=None
    try:
        audit=SpectralAudit()
        if sys.argv[1:]==['prepare']:audit.prepare()
        elif len(sys.argv)==4 and sys.argv[1]=='measure':audit.measure(int(sys.argv[2]),int(sys.argv[3]))
        else:raise ValueError('Expected prepare or measure START STOP')
    except ScientificStop as exc:
        audit.m['status']=exc.status;audit.flush()
        decision=dict(task_id=TASK,status=exc.status,reason=str(exc),completed_ids=audit.m['completed_ids'],next_task_authorized=False)
        write(WORK/'STOP.json',decision);write(WORK/'CHECKPOINT_DECISION.json',decision);audit.event('scientific_stop',**decision)
        print(json.dumps(decision));return 0
    except Exception:
        traceback.print_exc()
        if audit is not None:audit.flush();audit.event('execution_exception',traceback=traceback.format_exc())
        return 1
    print(json.dumps(dict(task_id=TASK,status=audit.m['status'],completed=len(audit.m['completed_ids']))));return 0


if __name__=='__main__':raise SystemExit(main())
