"""Bounded T005 adapter: cached features, independent labels, generic tomography.

No geometric derivatives, periodic models, coefficient-function learning, or
paper-specific solver are implemented here. All scientific calls are accounted.
"""
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import sys
import traceback
import unittest
import numpy as np
import scipy
from qgeom.discovery.tomography import tomograph_coefficients
from qgeom.observables.nonlinear_dc import NonlinearDCGreenFunction
from qgeom.observables.tensor_projection import project_quadratic_tensor, cubic_power
from qgeom.validation.freeze import freeze_record, require_frozen_record
from qgeom.validation.provenance import jsonable
from qgeom.validation.structural_identifiability import structural_rank
from .run import eigenbasis_diagnostic

ROOT = Path(__file__).resolve().parents[4]
TASK = 'ULRICH_NLHE_T005'
WORK = ROOT/'workflow/work'/TASK
UPSTREAM = ROOT/'workflow/outbox/ULRICH_NLHE_T004'
PRIMARY = 'richardson_from_T004'
BACKENDS = (PRIMARY, 'fine_h0.0005', 'coarse_h0.001')
COMPONENTS = {'yxx':(1,0,0), 'xyy':(0,1,1)}


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix+'.tmp')
    with temporary.open('w', encoding='utf-8') as f:
        f.write(json.dumps(jsonable(value), indent=2, allow_nan=False)+'\n')
        f.flush()
        os.fsync(f.fileno())
    temporary.replace(path)


def arrays(path, **values):
    path = Path(path)
    temporary = path.with_suffix('.pending.npz')
    np.savez_compressed(temporary, **values)
    temporary.replace(path)


def load(path):
    with np.load(path, allow_pickle=False) as f:
        return {k:f[k] for k in f.files}


def table(path, records):
    if records:
        with Path(path).open('w', newline='', encoding='utf-8') as f:
            writer = csv.DictWriter(f, fieldnames=list(records[0]))
            writer.writeheader()
            writer.writerows(records)


def error_metrics(truth, prediction):
    truth, prediction = np.asarray(truth), np.asarray(prediction)
    if truth.shape != prediction.shape or not truth.size or not np.isfinite(truth).all() or not np.isfinite(prediction).all():
        raise ValueError('Matching finite nonempty response arrays required')
    error = prediction-truth
    norm = float(np.linalg.norm(truth))
    return dict(absolute_RMS=float(np.sqrt(np.mean(error**2))),
                relative_L2=float(np.linalg.norm(error)/norm) if norm else None,
                maximum_absolute=float(np.max(np.abs(error))),
                raw_signal_RMS=float(np.sqrt(np.mean(truth**2))))


def prediction_gate(row):
    near_zero = row['raw_signal_RMS'] <= 1e-10
    return dict(branch='absolute_near_zero' if near_zero else 'relative_nonzero',
                limit=1e-12 if near_zero else 1e-8,
                passed=bool(row['absolute_RMS']<=1e-12 if near_zero else row['relative_L2']<=1e-8))


def feature_backends(coarse, fine, indices):
    """Fixed full-tensor canonical columns; no response arguments or selection."""
    if coarse.shape != fine.shape or coarse.shape != (192,19,2,2,2):
        raise ValueError('Exact cached full-tensor shapes required')
    if not np.isfinite(coarse).all() or not np.isfinite(fine).all():
        raise ValueError('Nonfinite cached features')
    c, f = coarse[:,indices], fine[:,indices]
    return {PRIMARY:(4*f-c)/3, 'fine_h0.0005':f, 'coarse_h0.001':c}


def calibration_scaling(primary_yxx, calibration_labels):
    """Caller supplies calibration-only arrays; no validation argument exists."""
    if primary_yxx.shape != (3,32,11) or calibration_labels.shape != (3,32):
        raise ValueError('Scaling accepts only the frozen calibration shapes')
    d = np.sqrt(np.mean(primary_yxx**2, axis=1))
    b = np.sqrt(np.mean(calibration_labels**2, axis=1))
    if not np.isfinite(d).all() or not np.isfinite(b).all() or np.any(d<=0):
        raise ValueError('Finite nonzero calibration column scales required')
    return d,b


def restore_coefficients(theta, d, b):
    return b[:,None]*theta/d


def predict(features, beta):
    return np.einsum('sma,sa->sm', features, beta)


class ScientificStop(RuntimeError):
    def __init__(self, status, reason):
        super().__init__(reason)
        self.status = status


class SpanAudit:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
            raise PermissionError('Use the accounted runner')
        self.config = read(ROOT/'configs/ULRICH_NLHE_T005.json')
        self.plan = read(WORK/'PLAN.json')
        self.original_sources = read(WORK/'source_manifest.json')
        self.sources = dict(self.original_sources)
        self.repair = None
        if (WORK/'REPAIR_01_FREEZE.json').exists():
            self.repair=require_frozen_record(WORK/'REPAIR_01_FREEZE.json')
            if self.repair['original_source_manifest_sha256']!=sha(WORK/'source_manifest.json') or self.repair['original_design_sha256']!=sha(WORK/'T005_DESIGN_FREEZE.json'):
                raise PermissionError('Repair does not match preserved original design/source')
            self.sources.update(self.repair['repaired_source_hashes'])
        for path,digest in {**self.sources,**self.plan['input_hashes']}.items():
            if sha(ROOT/path)!=digest:
                raise PermissionError('Frozen input/source changed: '+path)
        self.m = read(WORK/'metrics.json') if (WORK/'metrics.json').exists() else dict(
            task_id=TASK,status='IMPLEMENTING',checks=[],raw_component_evaluations=0,
            production_probes=0,eigenbasis_component_checks=0,coefficient_solves=0,
            synthetic_raw_checks=0,calibration_opened=False,validation_opened=False,
            calibration_complete=False,transfer_passed=False,validation_complete=False,
            new_geometry_evaluations=0,new_final_holdouts=[],next_task_authorized=False)
        if (WORK/'STOP.json').exists() or self.m['status']!='IMPLEMENTING':
            raise PermissionError('Completed/stopped task; reuse saved evidence')

    def flush(self):
        write(WORK/'metrics.json',self.m)

    def event(self,name,**data):
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(jsonable(dict(event=name,utc=datetime.now(timezone.utc).isoformat(),**data)))+'\n')
            f.flush()
            os.fsync(f.fileno())

    def check(self,name,passed,**details):
        row = dict(name=name,passed=bool(passed),**details)
        self.m['checks'].append(row)
        self.flush()
        return bool(passed)

    def required(self,name,passed,status='FAILED',**details):
        if not self.check(name,passed,**details):
            raise ScientificStop(status,name)

    def freeze(self):
        payload = require_frozen_record(WORK/'T005_DESIGN_FREEZE.json')
        if payload['source_hashes']!=self.original_sources or payload['plan']!=self.plan:
            raise PermissionError('Design identity changed')
        return payload

    def prepare(self):
        if (WORK/'features.npz').exists():
            self.freeze()
            return
        if (WORK/'T005_DESIGN_FREEZE.json').exists():
            self.freeze()
            self.event('original_design_reused_with_test_fixture_repair',repair_sha256=sha(WORK/'REPAIR_01_FREEZE.json'))
        else:
            freeze_record(WORK/'T005_DESIGN_FREEZE.json',dict(task_id=TASK,version='1.0',
                config=self.config,plan=self.plan,source_hashes=self.sources,
                T004_mapping=read(UPSTREAM/'canonical_basis_mapping.json'),
                response_normalization='provisional_S8_unit_integral',
                exposure_role='geometry-exposed response-withheld validation',
                coefficients_or_expected_support=None))
            self.event('design_frozen',sha256=sha(WORK/'T005_DESIGN_FREEZE.json'))
        sys.path.insert(0,str(ROOT/'tests'))
        self.event('focused_test_raw_attempts_declared',scalar_checks=0 if self.repair else 2,
                   test='test_two_scalar_raw_exchange_checks',production=False)
        suite = unittest.defaultTestLoader.loadTestsFromNames(self.repair['test_names_to_rerun']) if self.repair else unittest.defaultTestLoader.loadTestsFromName('test_ulrich_response_span')
        result = unittest.TextTestRunner(verbosity=2).run(suite)
        self.m['tests'] = dict(run=result.testsRun,failures=len(result.failures),errors=len(result.errors))
        if self.repair:
            self.m['tests'].update(previous_successes_reused=6,unique_tests=7,
                total_test_executions=8,initial_failures_preserved=1)
        self.m['synthetic_raw_checks'] = 2
        self.required('focused_tests',result.wasSuccessful())
        write(WORK/'versions.json',dict(python=sys.version,executable=sys.executable,
            numpy=np.__version__,scipy=scipy.__version__))
        mapping = read(UPSTREAM/'canonical_basis_mapping.json')
        names = self.config['canonical_order']
        self.required('canonical_order',names==mapping['canonical_order'])
        indices = [mapping['original_order'].index(n) for n in names]
        coarse = load(UPSTREAM/'local_jet_candidates_h0.001.npz')['hall']
        fine = load(UPSTREAM/'local_jet_candidates_h0.0005.npz')['hall']
        backends = feature_backends(coarse,fine,indices)
        map_rows=[]
        for backend,original in [('coarse_h0.001',coarse),('fine_h0.0005',fine)]:
            canonical = backends[backend]
            for j,name in enumerate(mapping['original_order']):
                restored = sum(factor*canonical[:,names.index(base)] for base,factor in
                    mapping['original_column_in_canonical_coordinates'][name].items())
                absolute = float(np.max(np.abs(original[:,j]-restored)))
                normalized = absolute/max(float(np.max(np.abs(original[:,j]))),1e-30)
                row=dict(backend=backend,column=name,maximum_absolute=absolute,normalized=normalized,
                         passed=absolute<=1e-12 or normalized<=1e-10)
                map_rows.append(row)
        table(WORK/'canonicalization_checks.csv',map_rows)
        self.required('canonical_reconstruction',all(r['passed'] for r in map_rows))
        arrays(WORK/'features.npz',**{k:v.reshape(3,64,11,2,2,2) for k,v in backends.items()})
        warnings = dict(primary=PRIMARY,estimated_order=4,exact_derivatives=False,
            roundoff_warning='Richardson subtracts nearby cached values; two steps do not empirically prove fourth order.',
            fine_Richardson_maxabs=float(np.max(np.abs(backends[PRIMARY]-backends['fine_h0.0005']))),
            coarse_fine_maxabs=float(np.max(np.abs(fine-coarse))),new_geometry_evaluations=0)
        write(WORK/'feature_resolution_policy.json',warnings)
        self.m['prepared']=True
        self.flush()

    def raw_tensor(self,stage):
        """Only H0,J,Hessian enter the accepted microscopic evaluator."""
        self.freeze()
        destination = WORK/(stage+'_raw.npz')
        if destination.exists():
            expected = self.m.get(stage+'_raw_sha256')
            if not expected or sha(destination)!=expected:
                raise PermissionError('Raw cache identity incomplete/changed')
            self.event('reuse_raw_tensor',stage=stage,sha256=expected)
            return load(destination)
        if stage=='validation':
            frozen=require_frozen_record(WORK/'T005_COEFFICIENT_FREEZE.json')
            if not self.m['transfer_passed'] or frozen['design_file_sha256']!=sha(WORK/'T005_DESIGN_FREEZE.json'):
                raise PermissionError('Validation blocked before frozen coefficients and transfer pass')
        elif stage!='calibration':
            raise ValueError('Unknown response stage')
        self.required(stage+'_not_previously_attempted',not self.m.get(stage+'_opened',False))
        jets = load(UPSTREAM/'local_jets.npz')
        local = self.config['probes']['calibration_indices' if stage=='calibration' else 'response_withheld_indices']
        indices = np.asarray([s*64+i for s in range(3) for i in local])
        h=jets['H0'][indices];j=jets['J'][indices];hessian=jets['Hessian'][indices]
        raw=np.empty((96,2,2,2))
        self.m[stage+'_opened']=True
        self.m['production_probes']+=96
        self.flush()
        self.event('raw_stage_opened',stage=stage,indices=indices.tolist(),role='calibration' if stage=='calibration' else 'geometry-exposed_response-withheld_validation')
        backend=NonlinearDCGreenFunction(temperature=0.,chemical_potential=0.,gamma=.18)
        for a,b,c in self.config['physics']['all_raw_components']:
            self.m['raw_component_evaluations']+=len(indices)
            self.required('raw_evaluation_cap',self.m['raw_component_evaluations']<=1152)
            self.event('raw_component_attempt',stage=stage,component=[a,b,c],probes=len(indices))
            values=backend.evaluate(h,j[:,a],j[:,b],j[:,c],hessian[:,b,c])
            raw[:,a,b,c]=values;raw[:,a,c,b]=values
            arrays(WORK/f'{stage}_raw_component_{a}{b}{c}.npz',indices=indices,values=values)
            self.event('raw_component_saved',stage=stage,component=[a,b,c],sha256=sha(WORK/f'{stage}_raw_component_{a}{b}{c}.npz'))
        projection=project_quadratic_tensor(raw)
        arrays(destination,indices=indices,raw=raw.reshape(3,32,2,2,2),
               hall=projection.hall.reshape(3,32,2,2,2),ohmic=projection.ohmic.reshape(3,32,2,2,2))
        self.m[stage+'_raw_sha256']=sha(destination)
        self.flush()
        self.tensor_checks(stage,raw,projection)
        return load(destination)

    def tensor_checks(self,stage,raw,projection):
        hall=projection.hall;ohmic=projection.ohmic
        scale=max(float(np.max(np.abs(raw))),1e-30)
        residuals={
            'input_exchange':raw-raw.swapaxes(-1,-2),
            'projection_reconstruction':raw-hall-ohmic,
            'hall_input_exchange':hall-hall.swapaxes(-1,-2),
            'ohmic_full_symmetry':ohmic-ohmic.swapaxes(-1,-3),
            'hall_idempotence':project_quadratic_tensor(hall).hall-hall,
            'ohmic_has_no_hall':project_quadratic_tensor(ohmic).hall,
            'hall_two_component_yxx':hall[:,1,0,0]-(2/3)*(raw[:,1,0,0]-raw[:,0,0,1]),
            'hall_two_component_xyy':hall[:,0,1,1]-(2/3)*(raw[:,0,1,1]-raw[:,1,0,1])}
        records=[]
        for name,error in residuals.items():
            absolute=float(np.max(np.abs(error)))
            records.append(dict(stage=stage,check=name,absolute=absolute,normalized=absolute/scale,passed=absolute/scale<=1e-10))
        for field in self.plan['cubic_power_fields']:
            error=cubic_power(hall,np.asarray(field))
            absolute=float(np.max(np.abs(error)))
            normalized=absolute/(scale*float(np.linalg.norm(field))**3)
            records.append(dict(stage=stage,check='hall_zero_power_'+str(field),absolute=absolute,normalized=normalized,passed=normalized<=1e-10))
        table(WORK/(stage+'_tensor_checks.csv'),records)
        self.required(stage+'_tensor_checks',all(r['passed'] for r in records))

    def raw_diagnostics(self,calibration):
        jets=load(UPSTREAM/'local_jets.npz');records=[]
        for s in range(3):
            for i in (0,15,31):
                k=s*64+i
                for a,b,c in self.config['physics']['all_raw_components']:
                    matrices=(jets['H0'][k],jets['J'][k,a],jets['J'][k,b],jets['J'][k,c],jets['Hessian'][k,b,c])
                    self.m['eigenbasis_component_checks']+=1
                    self.required('diagnostic_evaluation_cap',self.m['eigenbasis_component_checks']<=54)
                    self.event('eigenbasis_component_attempt',anchor=s,index=i,component=[a,b,c])
                    reference,_=eigenbasis_diagnostic(matrices,0.,.18)
                    actual=calibration['raw'][s,i,a,b,c]
                    errors=error_metrics(np.asarray([reference.item()]),np.asarray([actual]))
                    passed=errors['maximum_absolute']<=1e-12 or (errors['relative_L2'] is not None and errors['relative_L2']<=1e-10)
                    records.append(dict(anchor=s,index=i,component=f'{a};{b}{c}',**errors,passed=passed))
        table(WORK/'raw_eigenbasis_diagnostics.csv',records)
        self.required('all_raw_eigenbasis_diagnostics',all(r['passed'] for r in records))

    def calibrate(self):
        self.prepare()
        self.freeze()
        if self.m['calibration_complete']:
            raise PermissionError('Calibration already complete; do not repeat fits')
        raw=self.raw_tensor('calibration')
        self.raw_diagnostics(raw)
        features=load(WORK/'features.npz')
        primary=features[PRIMARY][:,:32,...,1,0,0]
        y=raw['hall'][...,1,0,0]
        d,b=calibration_scaling(primary,y)
        arrays(WORK/'scales.npz',column_RMS=d,target_RMS=b)
        self.required('calibration_signal_nonzero',bool(np.all(b>1e-10)),
                      status='INCONCLUSIVE_LOCAL_SIGNAL',signal_RMS=b.tolist(),limit=1e-10)
        subsets=self.config['probes']['calibration_stability_subsets']
        ranks=[];rank_details={}
        for backend in BACKENDS:
            for s in range(3):
                for subset,local in [('full',list(range(32))),('first',subsets[0]),('second',subsets[1])]:
                    matrix=features[backend][s,local,...,1,0,0]
                    result=structural_rank(matrix,self.config['canonical_order'])
                    # Also report conditioning in the actual common calibration coordinates.
                    singular=np.linalg.svd(matrix/d[s],compute_uv=False)
                    actual_rank=int(np.count_nonzero(singular>singular[0]*1e-10))
                    actual_condition=float(singular[0]/singular[-1])
                    passed=result['rank']==11 and result['retained_subspace_condition']<=100 and actual_rank==11 and actual_condition<=100
                    ranks.append(dict(backend=backend,anchor=s,subset=subset,rank=result['rank'],
                        own_RMS_condition=result['retained_subspace_condition'],
                        primary_calibration_scaled_rank=actual_rank,primary_calibration_scaled_condition=actual_condition,
                        passed=passed,primary_gate=backend==PRIMARY))
                    rank_details[f'{backend}_anchor{s}_{subset}']=result
        table(WORK/'rank_conditioning.csv',ranks);write(WORK/'rank_details.json',rank_details)
        rank_ok=all(r['passed'] for r in ranks if r['primary_gate'])
        self.required('primary_rank_conditioning',rank_ok,status='SPAN_NOT_ESTABLISHED')
        policy=dict(subsets=subsets,max_condition=100.,max_residual=1e-8,
                    max_subset_discrepancy=1e-6,near_zero_norm=1e-12)
        coordinates={'xi_minus':np.asarray(self.config['physics']['spectral_anchors'])[:,0],
                     'xi_plus':np.asarray(self.config['physics']['spectral_anchors'])[:,1]}
        groups=[f'anchor{s}' for s in range(3)]
        coefficients={};fit_rows=[];error_rows=[];gates=[]
        for backend in BACKENDS:
            phi=features[backend][:,:32,...,1,0,0]
            self.m['coefficient_solves']+=9
            self.required('coefficient_solve_cap',self.m['coefficient_solves']<=27)
            self.event('tomography_attempt',backend=backend,solves=9,local_indices=list(range(32)),target='yxx_only')
            result=tomograph_coefficients(y/b[:,None],phi/d[:,None,:],coordinates,groups,policy)
            theta=result.coefficients;beta=restore_coefficients(theta,d,b)
            subset_beta=b[:,None,None]*result.subset_coefficients/d[:,None,:]
            coefficients[backend]=dict(theta=theta,beta=beta,subset_theta=result.subset_coefficients,subset_beta=subset_beta)
            result.save(WORK/(backend+'_tomography.json'))
            arrays(WORK/(backend+'_coefficients.npz'),**coefficients[backend])
            predictions=predict(phi,beta)
            arrays(WORK/(backend+'_calibration_predictions.npz'),truth=y,prediction=predictions,residual=predictions-y)
            for s in range(3):
                errors=error_metrics(y[s],predictions[s])
                roundtrip=float(np.linalg.norm(beta[s]*d[s]/b[s]-theta[s])/max(np.linalg.norm(theta[s]),1e-30))
                discrepancy=float(np.linalg.norm(result.subset_coefficients[s,0]-result.subset_coefficients[s,1])/max(np.linalg.norm(theta[s]),1e-30))
                passed=errors['relative_L2']<=1e-8 and discrepancy<=1e-6 and roundtrip<=1e-12 and bool(np.isfinite(beta[s]).all())
                row=dict(backend=backend,anchor=s,**errors,theta_subset_relative_discrepancy=discrepancy,
                         scaling_roundtrip_relative=roundtrip,passed=passed,primary_gate=backend==PRIMARY)
                fit_rows.append(row)
                if backend==PRIMARY:gates.append(passed)
                # Subset error records use each fit only on its own fixed calibration subset.
                for label,ix,coefficient in [('full',list(range(32)),beta[s]),
                    ('first',subsets[0],subset_beta[s,0]),('second',subsets[1],subset_beta[s,1])]:
                    err=error_metrics(y[s,ix],phi[s,ix]@coefficient)
                    error_rows.append(dict(stage='calibration',backend=backend,anchor=s,component='yxx',subset=label,**err))
        table(WORK/'calibration_gates.csv',fit_rows)
        table(WORK/'calibration_subset_errors.csv',error_rows)
        sensitivities=self.sensitivity('calibration',features,raw,coefficients[PRIMARY]['beta'],slice(0,32),components=('yxx',))
        self.m['calibration_complete']=True
        self.m['primary_calibration_passed']=all(gates)
        self.flush()
        self.check('primary_calibration_gates',all(gates),failed_anchors=[i for i,p in enumerate(gates) if not p])
        if not all(gates):
            # A prospectively frozen interpretation heuristic, not a relaxed acceptance gate.
            ratios=[]
            for s in range(3):
                residual=fit_rows[s]['absolute_RMS']
                sensitivity=sensitivities[s]['fine_minus_primary_absolute_RMS']
                ratios.append(residual/max(sensitivity,1e-30))
            status='SPAN_NOT_ESTABLISHED' if all(r>10 for r in ratios) else 'INCONCLUSIVE_DERIVATIVE_ACCURACY'
            self.m['failure_interpretation']=dict(residual_to_feature_sensitivity=ratios,
                rule='All three residual/sensitivity >10 -> span not established; otherwise derivative accuracy inconclusive. No threshold change.',
                incomplete_grammar_or_representation_ambiguity_proved=False)
            self.flush()
            raise ScientificStop(status,'Primary calibration gate failed; validation labels remain withheld')
        calibration_hashes={p.name:sha(p) for p in WORK.glob('*') if p.is_file() and
            (p.name in ['calibration_raw.npz','features.npz','scales.npz','calibration_gates.csv','rank_conditioning.csv'] or p.name.endswith('_coefficients.npz'))}
        freeze_record(WORK/'T005_COEFFICIENT_FREEZE.json',dict(task_id=TASK,
            design_file_sha256=sha(WORK/'T005_DESIGN_FREEZE.json'),source_hashes=self.sources,
            primary_backend=PRIMARY,canonical_order=self.config['canonical_order'],
            beta=coefficients[PRIMARY]['beta'],theta=coefficients[PRIMARY]['theta'],column_RMS=d,target_RMS=b,
            calibration_data_hashes=calibration_hashes,fit_indices=list(range(32)),
            coefficient_updates_after_freeze=False))
        self.event('coefficients_frozen',sha256=sha(WORK/'T005_COEFFICIENT_FREEZE.json'))
        self.transfer()

    def frozen_coefficients(self):
        self.freeze()
        frozen=require_frozen_record(WORK/'T005_COEFFICIENT_FREEZE.json')
        if frozen['source_hashes']!=self.sources or frozen['design_file_sha256']!=sha(WORK/'T005_DESIGN_FREEZE.json'):
            raise PermissionError('Coefficient source/design identity changed')
        for name,digest in frozen['calibration_data_hashes'].items():
            if sha(WORK/name)!=digest:raise PermissionError('Calibration artifact changed: '+name)
        return np.asarray(frozen['beta'])

    def sensitivity(self,stage,features,raw,beta,local,components):
        records=[];saved={}
        for component in components:
            a,b,c=COMPONENTS[component]
            primary=predict(features[PRIMARY][:,local,...,a,b,c],beta)
            fine=predict(features['fine_h0.0005'][:,local,...,a,b,c],beta)
            truth=raw['hall'][...,a,b,c]
            saved[component+'_primary']=primary;saved[component+'_fine']=fine
            saved[component+'_change']=fine-primary
            for s in range(3):
                change=error_metrics(truth[s],truth[s]+fine[s]-primary[s])
                records.append(dict(stage=stage,anchor=s,component=component,
                    fine_minus_primary_absolute_RMS=change['absolute_RMS'],
                    fine_minus_primary_relative_to_signal=change['relative_L2'],
                    fine_minus_primary_maximum_absolute=change['maximum_absolute'],
                    interpretation='Frozen primary coefficients; feature sensitivity, not rigorous continuum error bound'))
        arrays(WORK/(stage+'_derivative_sensitivity.npz'),**saved)
        table(WORK/(stage+'_derivative_sensitivity.csv'),records)
        return records

    def transfer(self):
        beta=self.frozen_coefficients()
        features=load(WORK/'features.npz');raw=load(WORK/'calibration_raw.npz')
        records=[];predictions={}
        for backend in BACKENDS:
            own=load(WORK/(backend+'_coefficients.npz'))['beta']
            # Diagnostic backends retain their yxx-calibrated vectors; no xyy refit.
            for component in COMPONENTS:
                a,b,c=COMPONENTS[component]
                pred=predict(features[backend][:,:32,...,a,b,c],own)
                truth=raw['hall'][...,a,b,c]
                predictions[backend+'_'+component]=pred
                predictions[backend+'_'+component+'_residual']=pred-truth
                for s in range(3):
                    err=error_metrics(truth[s],pred[s]);gate=prediction_gate(err)
                    records.append(dict(stage='calibration_transfer',backend=backend,anchor=s,
                        component=component,subset='full_calibration',**err,**gate,
                        primary_gate=backend==PRIMARY and component=='xyy'))
        arrays(WORK/'calibration_tensor_predictions.npz',**predictions)
        table(WORK/'tensor_transfer_errors.csv',records)
        self.sensitivity('calibration_tensor',features,raw,beta,slice(0,32),components=tuple(COMPONENTS))
        passed=all(r['passed'] for r in records if r['primary_gate'])
        self.m['transfer_passed']=passed;self.flush()
        self.required('primary_calibration_xyy_transfer',passed,status='SPAN_NOT_ESTABLISHED')
        self.event('calibration_tensor_transfer_passed')

    def validate(self):
        beta=self.frozen_coefficients()
        if not self.m['transfer_passed']:
            raise PermissionError('Transfer must pass before response-withheld exposure')
        raw=self.raw_tensor('validation');features=load(WORK/'features.npz')
        records=[];predictions={}
        for backend in BACKENDS:
            coefficients=load(WORK/(backend+'_coefficients.npz'))['beta']
            for component in COMPONENTS:
                a,b,c=COMPONENTS[component]
                pred=predict(features[backend][:,32:,...,a,b,c],coefficients)
                truth=raw['hall'][...,a,b,c]
                predictions[backend+'_'+component]=pred
                predictions[backend+'_'+component+'_residual']=pred-truth
                for s in range(3):
                    err=error_metrics(truth[s],pred[s]);gate=prediction_gate(err)
                    records.append(dict(stage='response_withheld_validation',backend=backend,anchor=s,
                        component=component,subset='local_indices_32_to_63',**err,**gate,primary_gate=backend==PRIMARY))
        arrays(WORK/'validation_predictions.npz',**predictions)
        table(WORK/'validation_errors.csv',records)
        self.sensitivity('validation',features,raw,beta,slice(32,64),components=tuple(COMPONENTS))
        self.m['validation_complete']=True
        passed=all(r['passed'] for r in records if r['primary_gate'])
        self.check('all_primary_response_withheld_gates',passed)
        if not passed:
            raise ScientificStop('SPAN_NOT_ESTABLISHED','Frozen primary response-withheld prediction failed')
        self.m['status']='RESPONSE_SPAN_SUPPORTED';self.flush()
        self.event('scientific_outcome',status=self.m['status'])
        write(WORK/'CHECKPOINT_DECISION.json',dict(task_id=TASK,status=self.m['status'],
            scope='Three fixed spectra, Gamma=.18, T=0, geometry-exposed response-withheld local probes',
            exact_formula=False,spectral_function_learned=False,next_task_authorized=False))


def main():
    audit=None
    try:
        audit=SpanAudit()
        if sys.argv[1:]==['calibrate']:audit.calibrate()
        elif sys.argv[1:]==['validate']:audit.validate()
        else:raise ValueError('Expected calibrate or validate')
    except ScientificStop as exc:
        audit.m['status']=exc.status;audit.flush()
        decision=dict(task_id=TASK,status=exc.status,reason=str(exc),
            validation_opened=audit.m['validation_opened'],next_task_authorized=False,
            scientific_failure_preserved=True)
        write(WORK/'STOP.json',decision);write(WORK/'CHECKPOINT_DECISION.json',decision)
        audit.event('scientific_stop',**decision)
        print(json.dumps(decision,indent=2))
        return 0  # A correctly executed negative scientific result is not a process failure.
    except Exception:
        traceback.print_exc()
        if audit is not None:
            audit.flush();audit.event('execution_exception',traceback=traceback.format_exc())
        return 1
    print(json.dumps(dict(task_id=TASK,status=audit.m['status'],checks=len(audit.m['checks']),
                         counts={k:audit.m[k] for k in ['raw_component_evaluations','eigenbasis_component_checks','coefficient_solves']})))
    return 0


if __name__=='__main__':
    raise SystemExit(main())
