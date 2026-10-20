"""One frozen, budgeted Xiang calibration through the existing discovery APIs.

No spectrum-function fit or source-answer comparison is performed. Every
conditioning choice precedes every raw label, including the tiny controls.
"""
import csv
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import traceback
from unittest.mock import patch
import numpy as np
from qgeom.core.model import PointState,MatrixJetModel,ModelMetadata
from qgeom.core.domain import periodic_grid
from qgeom.core.bands import diagonalize_state
from qgeom.discovery.pipeline import build_discovery_dataset
from qgeom.discovery.tomography import tomograph_coefficients
from qgeom.geometry.projectors import (spectral_projector_derivative,quantum_metric_from_projector_derivatives,
                                      quantum_metric_from_interband_matrix_elements)
from qgeom.observables.harmonics import extract_harmonics,reconstruct_harmonic
from qgeom.validation.provenance import content_hash,jsonable
from qgeom.validation.audits import import_graph,boundary_violations
from .models import XiangCalibrationModel
from .structures import grammar,band_state
from . import observable as raw

ROOT=Path(__file__).resolve().parents[4]
WORK=ROOT/'workflow/work/XIANG_FF_T001'
_RESULT=None


def read(path): return json.loads(Path(path).read_text(encoding='utf-8'))
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(jsonable(value),indent=2,allow_nan=False)+'\n',encoding='utf-8');os.replace(temp,path)


def table(path,rows):
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with Path(path).open('w',newline='',encoding='utf-8') as stream:
        out=csv.DictWriter(stream,fieldnames=fields);out.writeheader()
        for row in rows:out.writerow({k:json.dumps(jsonable(v)) if isinstance(v,(list,dict,np.ndarray)) else v for k,v in row.items()})


def error(actual,reference,near_zero=1e-12):
    a,b=np.asarray(actual),np.asarray(reference);difference=a-b
    norm=float(np.linalg.norm(b));absolute=float(np.sqrt(np.mean(np.abs(difference)**2)))
    relative=float(np.linalg.norm(difference)/max(norm,near_zero))
    return dict(relative_l2=relative,absolute_rms=absolute,reference_norm=norm,
                maximum_absolute=float(np.max(np.abs(difference))),near_zero_norm=near_zero,
                metric='absolute_rms' if norm<near_zero else 'relative_l2',
                tested_value=absolute if norm<near_zero else relative)


def jet_model(triple,currents):
    size=len(currents);h=np.zeros((size,2,2),complex)
    h[:,0,0]=triple[0];h[:,1,1]=triple[1]
    return MatrixJetModel(h,(currents[:,0],currents[:,1]),ModelMetadata(2,((0,size),(0,1)),
        {'local_Taylor_jets':True,'not_full_BZ_models':True},2,{'mu':0,'occupations':[1,0]}))


def jet_state(triple,size,identifier):
    k=np.column_stack((np.arange(size),np.zeros(size)))
    return PointState(k,{},identifier,'calibration',dict(E_minus=triple[0],E_plus=triple[1],omega=triple[2]))


class ScientificStop(RuntimeError): pass


class Calibration:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!='XIANG_FF_T001' or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
            raise PermissionError('Use the authorized cumulative runner')
        self.output=Path(os.environ['QGEOM_OUTPUT_DIR'])
        self.cfg=read(ROOT/'configs/XIANG_FF_T001.json')
        self.plan=read(WORK/'PLANNED_CALIBRATION.json')
        self.m=dict(task_id='XIANG_FF_T001',version='2.0',status='RUNNING',completed_stages=[],checks=[],events=[],
            raw_backend_crosschecks=[],harmonic_checks=[],spectral_geometry_checks=[],regulator_checks=[],
            periodic_calibration=[],tomography_coefficients=[],tomography_rank_condition=[],
            prior_experiments_rerun=False,source_answer_compared=False,smooth_models_fitted=0,final_test_exposures=0)

    def flush(self): write(self.output/'metrics.json',self.m)

    def event(self,name,**details):
        row=dict(event=name,utc=datetime.now(timezone.utc).isoformat(),**details)
        self.m['events'].append(row)
        with (self.output/'events.jsonl').open('a',encoding='utf-8') as stream:
            stream.write(json.dumps(row)+'\n');stream.flush();os.fsync(stream.fileno())
        print(name,flush=True)

    def check(self,name,passed,**details):
        row=dict(name=name,passed=bool(passed),**details);self.m['checks'].append(row)
        if not passed:
            self.flush();raise ScientificStop('Fixed scientific check failed: '+name)

    def comparison(self,category,name,actual,reference,limit=1e-10,**details):
        row=dict(name=name,**details,**error(actual,reference),limit=limit)
        row['passed']=bool(row['tested_value']<=limit)
        self.m[category].append(row)
        self.check(name,row['passed'],value=row['tested_value'],limit=limit,**details)
        return row

    def freeze(self,name,value):
        path=WORK/name
        if path.exists():
            if read(path)!=jsonable(value): raise ScientificStop('Frozen manifest changed: '+name)
        else: write(path,value)
        self.event('FROZEN',file=name,sha256=sha(path))

    def prepare(self):
        self.check('configuration_frozen',sha(ROOT/'configs/XIANG_FF_T001.json')==self.plan['config_sha256'])
        for name,digest in read(WORK/'source_manifest.json').items():
            self.check('source_hash:'+name,sha(ROOT/name)==digest)
        self.check('thread_caps',all(os.environ.get(n)=='2' for n in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_THREAD_LIMIT')))
        graph=import_graph(ROOT/'src/qgeom');violations=boundary_violations(graph)
        self.check('transitive_import_boundaries',not violations,violations=violations)
        # Prove the extended audit rejects both an indirect raw leak and reverse generic import.
        bad=dict(graph);bad['qgeom.benchmarks.xiang_2024_ff.observable']=['qgeom.test_bridge'];bad['qgeom.test_bridge']=['qgeom.geometry.projectors']
        self.check('audit_detects_injected_leak',bool(boundary_violations(bad)))
        reverse=dict(graph);reverse['qgeom.observables.liouville']=['qgeom.benchmarks.xiang_2024_ff.models']
        self.check('audit_detects_reverse_import',bool(boundary_violations(reverse)))
        write(self.output/'import_boundary_audit.json',dict(graph=graph,violations=violations,injected_leak_detected=True,reverse_import_detected=True))
        self.periodic=[];x,y=periodic_grid(self.cfg['periodic_pilot']['N']);k=np.stack((x,y),axis=-1)
        model=XiangCalibrationModel();manifest=[]
        for params in self.cfg['periodic_model_definition']['models']:
            state=PointState(k,params,params['id'],'calibration')
            bands=diagonalize_state(model,state,{})
            matrices=[model.hamiltonian(k,params),*bands.derivatives]
            hermiticity=max(float(np.max(np.abs(a-a.swapaxes(-1,-2).conj()))) for a in matrices)
            self.check('matrix_hermiticity',hermiticity<=self.cfg['qa']['hermiticity_max'],model=params['id'],maximum_absolute=hermiticity)
            gap=bands.energies[...,1]-bands.energies[...,0];minimum=float(gap.min())
            lower_bound=params['m']-abs(params['zx'])-abs(params['zy'])-abs(params['zm'])
            self.check('global_insulating_gap',minimum>=self.cfg['qa']['safe_min_gap'] and np.all(bands.energies[...,0]<0) and np.all(bands.energies[...,1]>0),model=params['id'],min_gap=minimum)
            self.check('analytic_insulating_bound',lower_bound>1.5 and abs(params['a'])+abs(params['b'])+abs(params['c'])<lower_bound,model=params['id'])
            frequencies=[float(ratio*minimum) for ratio in self.cfg['periodic_pilot']['omega_over_observed_min_gap']]
            record=dict(model=params['id'],params=params,N=24,minimum_gap=minimum,frequencies=frequencies,
                        ratios=self.cfg['periodic_pilot']['omega_over_observed_min_gap'],eigenvalues_hash=content_hash(bands.energies))
            manifest.append(record);self.periodic.append((model,state,bands,frequencies))
        self.freeze('PERIODIC_CALIBRATION_FREEZE.json',dict(config_sha256=self.plan['config_sha256'],models=manifest,primary_eta=0.,components=['xx','sym_xy'],raw_labels_evaluated=False))
        rng=np.random.default_rng(self.cfg['tomography']['jet_candidates_seed'])
        entries=rng.uniform(-1.,1.,(64,2,4));bank=np.zeros((64,2,2,2),complex)
        bank[:,:,0,0]=entries[:,:,0];bank[:,:,1,1]=entries[:,:,1]
        bank[:,:,0,1]=entries[:,:,2]+1j*entries[:,:,3];bank[:,:,1,0]=bank[:,:,0,1].conj()
        triples=self.cfg['tomography']['spectral_triplets'];designs={c:[] for c in ('xx','sym_xy')}
        for i,triple in enumerate(triples):
            jm=jet_model(triple,bank);js=jet_state(triple,64,'design_'+str(i));bs=band_state(jm,js,{})
            for component in designs: designs[component].append(grammar(component).evaluate(bs,{}))
        designs={c:np.asarray(g) for c,g in designs.items()}
        scales={c:np.sqrt(np.mean(g*g,axis=1)) for c,g in designs.items()}
        self.check('positive_design_scales',all(np.isfinite(s).all() and np.all(s>0) for s in scales.values()))
        normalized={c:g/scales[c][:,None,:] for c,g in designs.items()}
        selector=np.random.default_rng(self.cfg['tomography']['jet_candidates_seed']+1)
        attempts=[];selected=None
        for attempt in range(self.plan['jet_selection']['max_candidates']):
            indices=selector.permutation(64)[:12];conditions=[];ranks=[]
            for component,g in normalized.items():
                for half in (np.arange(12),np.arange(6),np.arange(6,12)):
                    matrix=g[:,indices[half]];singular=np.linalg.svd(matrix,compute_uv=False)
                    conditions.extend((singular[:,0]/singular[:,-1]).tolist())
                    ranks.extend((np.linalg.matrix_rank(matrix)==g.shape[-1]).tolist())
            acceptable=all(ranks) and max(conditions)<=25.
            attempts.append(dict(attempt=attempt,indices=indices.tolist(),max_condition=max(conditions),full_rank=all(ranks),accepted=acceptable))
            if acceptable: selected=indices;break
        self.check('pre_label_jet_design',selected is not None,attempts=len(attempts))
        self.bank=bank[selected];self.scales=scales
        self.freeze('LOCAL_JET_BANK_FREEZE.json',dict(generator=self.plan['jet_selection'],all_candidate_entries=entries,
            candidate_bank_sha256=content_hash(bank),chosen_indices=selected,selected_bank=bank[selected],
            selected_bank_sha256=content_hash(bank[selected]),spectral_triplets=triples,subsets=self.cfg['tomography']['subsets'],
            column_scales=scales,scale_definition='RMS over all 64 candidate structural rows, per spectral tuple and column; no centering',
            columns={c:grammar(c).names for c in designs},selection_attempts=attempts,raw_labels_evaluated=False,
            trace_metric_note='gxx+gyy; no separate gyy column alongside gxx and trace_metric'))
        self.m['completed_stages'].append('design_freeze');self.flush()

    def controls(self):
        self.event('RAW_LABEL_EVALUATION_START',kind='tiny_controls',both_designs_frozen=True)
        model,state,bands,frequencies=self.periodic[0]
        k=state.k[[3,7,15],[4,11,9]]
        tiny=PointState(k,state.params,'tiny_controls','calibration')
        h=model.hamiltonian(k,state.params);currents=np.stack([model.derivative(k,a,state.params) for a in (0,1)],axis=-3)
        data=raw.bare_band_data(h,currents);saved=dict(H=h,J=currents)
        for i,omega in enumerate(frequencies):
            responses={}
            for sign in (1,-1):
                frequency=sign*omega
                l1=raw.band_harmonic_response(data,frequency)
                # A failing patch proves the orbital route does not call the band solver.
                with patch.object(raw,'band_harmonic_response',side_effect=AssertionError('L2 called L1')):
                    l2=raw.orbital_liouville_response(data,frequency)
                responses[sign]=l1['chi'];saved[f'chi_L1_{i}_{sign}']=l1['chi'];saved[f'chi_L2_{i}_{sign}']=l2['chi']
                self.check('orbital_equation_residual',l2['solve_residual_max']<=1e-10,omega=frequency,value=l2['solve_residual_max'])
                self.comparison('raw_backend_crosschecks','full_tensor_L1_L2',l2['chi'],l1['chi'],omega=frequency)
                for component in ('xx','sym_xy'):
                    self.comparison('raw_backend_crosschecks','projected_L1_L2',raw.project_tensor(l2['chi'],component),raw.project_tensor(l1['chi'],component),omega=frequency,component=component)
            self.comparison('raw_backend_crosschecks','signed_frequency_conjugation',responses[-1],responses[1].conj(),omega=omega)
            for phase in self.plan['harmonic_phases']:
                direct=.5*responses[1]*np.exp(-1j*phase)+.5*responses[-1]*np.exp(1j*phase)
                reconstructed=reconstruct_harmonic(responses[1],phase)
                self.comparison('harmonic_checks','two_half_field_harmonics',reconstructed,direct,omega=omega,phase=phase)
                plus=reconstruct_harmonic(responses[1],phase,'exp(+iwt)')
                self.comparison('harmonic_checks','positive_exponent_convention',plus,np.real(responses[1]*np.exp(1j*phase)),omega=omega,phase=phase)
        with self.assert_raises(ValueError): extract_harmonics(1j,omega=0.)
        with self.assert_raises(ValueError): extract_harmonics(1j,'undeclared')
        with self.assert_raises(ValueError): raw.band_harmonic_response(data,float(np.min(data['energies'][...,1]-data['energies'][...,0])))
        self.check('invalid_frequency_and_convention_guards',True)
        phases=np.random.default_rng(self.plan['gauge_seed']).uniform(-np.pi,np.pi,data['energies'].shape)
        phased=data['vectors']*np.exp(1j*phases[...,None,:])
        altered=raw.bare_band_data(h,currents,vectors=phased)
        for solver in (raw.band_harmonic_response,raw.orbital_liouville_response):
            self.comparison('raw_backend_crosschecks','gauge_phase_response',solver(altered,frequencies[1])['chi'],solver(data,frequencies[1])['chi'],route=solver.__name__)
        geo=diagonalize_state(model,tiny,{})
        for a,b in ((0,0),(1,1),(0,1)):
            dp=[spectral_projector_derivative(geo.energies,geo.vectors,j,0) for j in geo.derivatives]
            metric=quantum_metric_from_projector_derivatives(dp[a],dp[b])
            independent=quantum_metric_from_interband_matrix_elements(geo.energies,geo.vectors,geo.derivatives[a],geo.derivatives[b],0)
            self.comparison('spectral_geometry_checks','projector_vs_interband',metric,independent,component=str((a,b)))
            phased_dp=[spectral_projector_derivative(geo.energies,phased,j,0) for j in geo.derivatives]
            self.comparison('spectral_geometry_checks','metric_gauge_phase',quantum_metric_from_projector_derivatives(phased_dp[a],phased_dp[b]),metric,component=str((a,b)))
        zero_h=np.diag([-1.4,1.7])[None].astype(complex)
        zero_j=np.array([[np.diag([.3,-.2]),np.diag([.7,.1])]],complex)
        zero_data=raw.bare_band_data(zero_h,zero_j)
        for solver in (raw.band_harmonic_response,raw.orbital_liouville_response):
            zero=solver(zero_data,.31)['chi']
            self.comparison('raw_backend_crosschecks','commuting_current_zero',zero,np.zeros_like(zero),route=solver.__name__)
        reference=raw.band_harmonic_response(data,frequencies[1])['chi'];gap=float(np.min(data['energies'][...,1]-data['energies'][...,0]))
        errors=[]
        for ratio in self.plan['eta_over_gap']:
            eta=ratio*gap;l1=raw.band_harmonic_response(data,frequencies[1],eta)['chi'];l2=raw.orbital_liouville_response(data,frequencies[1],eta)['chi']
            self.comparison('raw_backend_crosschecks','regulated_L1_L2',l2,l1,eta=eta)
            row=dict(eta=eta,eta_over_gap=ratio,**error(l1,reference));self.m['regulator_checks'].append(row);errors.append(row['tested_value'])
            saved['eta_'+str(ratio)]=l1
        self.check('regulator_measured_convergence',all(a>b>0 for a,b in zip(errors,errors[1:])),errors=errors,regulator_fit=False)
        np.savez_compressed(self.output/'control_complex_responses.npz',**saved)
        self.m['completed_stages'].append('raw_integrity');self.flush()

    @staticmethod
    def assert_raises(exception):
        # unittest's context object without constructing another numerical test run.
        from unittest import TestCase
        return TestCase().assertRaises(exception)

    def common_api(self):
        from qgeom.discovery import pipeline,tomography
        from qgeom.benchmarks.mitscherling_dc import run as dc
        self.check('same_actual_dataset_function',build_discovery_dataset is pipeline.build_discovery_dataset and dc.build_discovery_dataset is pipeline.build_discovery_dataset)
        self.check('same_actual_tomography_function',tomograph_coefficients is tomography.tomograph_coefficients and dc.tomograph_coefficients is tomography.tomograph_coefficients)
        dataset,result=dc.smoke()
        expected=read(ROOT/'workflow/outbox/QGEOM_FRAMEWORK_REORG/metrics.json')['examples']['example-dc']
        self.check('existing_dc_tiny_smoke',result.accepted and dataset.raw_labels.shape==(16,))
        self.comparison('raw_backend_crosschecks','existing_dc_cached_coefficients',result.coefficients,np.asarray(expected['coefficients']))
        write(self.output/'COMMON_RUNNER_REUSE.json',dict(dataset_function=build_discovery_dataset.__module__+'.'+build_discovery_dataset.__name__,
            tomography_function=tomograph_coefficients.__module__+'.'+tomograph_coefficients.__name__,same_python_function_objects=True,
            existing_fixture='qgeom.benchmarks.mitscherling_dc.run.smoke',rows=16,accepted=result.accepted,
            compared_with_cached_reorganization_example=True,new_large_experiment=False))
        self.m['completed_stages'].append('common_api');self.flush()

    def periodic_calibration(self):
        self.event('PERIODIC_CALIBRATION_START',integrity_passed=True)
        for model,base,bands,frequencies in self.periodic:
            for omega in frequencies:
                state=PointState(base.k,base.params,base.group_id+'_'+str(omega),'calibration',
                    dict(E_minus=bands.energies[...,0],E_plus=bands.energies[...,1],omega=omega))
                output_arrays={}
                for component in ('xx','sym_xy'):
                    observable=raw.XiangFiniteFrequencyObservable(omega,component,'L1')
                    data=build_discovery_dataset(model,observable,grammar(component),[state],{},band_state)
                    chi1=observable.last_response['chi']
                    independent=raw.XiangFiniteFrequencyObservable(omega,component,'L2')
                    label2=independent.evaluate_pointwise(model,state,{})
                    chi2=independent.last_response['chi']
                    self.comparison('raw_backend_crosschecks','periodic_complex_L1_L2',raw.project_tensor(chi2,component),raw.project_tensor(chi1,component),model=base.group_id,omega=omega,component=component)
                    self.comparison('raw_backend_crosschecks','periodic_label_L1_L2',label2.ravel(),data.raw_labels,model=base.group_id,omega=omega,component=component)
                    integrated=self.comparison('raw_backend_crosschecks','integrated_L1_L2',np.mean(raw.project_tensor(chi2,component)),np.mean(raw.project_tensor(chi1,component)),model=base.group_id,omega=omega,component=component)
                    neg=raw.bare_band_data(model.hamiltonian(state.k,state.params),np.stack([model.derivative(state.k,a,state.params) for a in (0,1)],axis=-3))
                    negative1=raw.band_harmonic_response(neg,-omega)['chi'];negative2=raw.orbital_liouville_response(neg,-omega)['chi']
                    self.comparison('raw_backend_crosschecks','periodic_negative_L1_L2',negative2,negative1,model=base.group_id,omega=-omega,component=component)
                    self.comparison('raw_backend_crosschecks','periodic_conjugation',negative1,chi1.conj(),model=base.group_id,omega=omega,component=component)
                    projection=raw.project_tensor(chi1,component);parts=extract_harmonics(projection,omega=omega)
                    self.m['periodic_calibration'].append(dict(model=base.group_id,omega=omega,omega_over_min_gap=omega/np.min(bands.energies[...,1]-bands.energies[...,0]),
                        component=component,N=24,rows=len(data.raw_labels),mean_target=float(np.mean(data.raw_labels)),
                        mean_cosine=float(np.mean(parts['cosine'])),mean_sine=float(np.mean(parts['sine'])),
                        pointwise_target_rms=float(np.sqrt(np.mean(data.raw_labels**2))),integrated_comparison_metric=integrated['metric'],
                        structure_names=grammar(component).names,provenance=data.provenance))
                    output_arrays.update({component+'_chi_L1':chi1,component+'_chi_L2':chi2,component+'_chi_negative_L1':negative1,
                        component+'_chi_negative_L2':negative2,component+'_target':data.raw_labels,component+'_structures':data.structure_matrix,
                        component+'_cosine':parts['cosine'],component+'_sine':parts['sine'],component+'_antisymmetric':(chi1[...,0,1]-chi1[...,1,0])/2})
                np.savez_compressed(self.output/(base.group_id+'_'+str(frequencies.index(omega))+'.npz'),**output_arrays)
                self.flush()
        self.check('fixed_periodic_case_count',len(self.m['periodic_calibration'])==18)
        self.m['completed_stages'].append('periodic');self.flush()

    def tomography(self):
        self.event('LOCAL_TOMOGRAPHY_START',design_sha256=sha(WORK/'LOCAL_JET_BANK_FREEZE.json'))
        triples=np.asarray(self.cfg['tomography']['spectral_triplets']);coordinates={n:triples[:,i] for i,n in enumerate(('E_minus','E_plus','omega'))}
        subsets=self.cfg['tomography']['subsets']
        for component in ('xx','sym_xy'):
            labels=[];designs=[];chi=[];chi_other=[];provenance=[]
            for index,triple in enumerate(triples):
                model=jet_model(triple,self.bank);state=jet_state(triple,12,'spectral_'+str(index))
                observable=raw.XiangFiniteFrequencyObservable(triple[2],component)
                dataset=build_discovery_dataset(model,observable,grammar(component),[state],{},band_state)
                labels.append(dataset.raw_labels);designs.append(dataset.structure_matrix);chi.append(observable.last_response['chi']);provenance.append(dataset.provenance)
                independent=raw.XiangFiniteFrequencyObservable(triple[2],component,'L2')
                other=independent.evaluate_pointwise(model,state,{})
                chi_other.append(independent.last_response['chi'])
                self.comparison('raw_backend_crosschecks','local_jets_L1_L2',other,dataset.raw_labels,spectrum=index,component=component)
            labels=np.asarray(labels);design=np.asarray(designs);scales=self.scales[component]
            normalized=design/scales[:,None,:]
            self.check('fixed_tomography_shapes',labels.shape==(8,12) and design.shape==(8,12,4 if component=='xx' else 3),component=component)
            policy=dict(subsets=subsets,max_condition=25.,max_residual=1e-10,max_subset_discrepancy=1e-8,near_zero_norm=1e-12)
            result=tomograph_coefficients(labels,normalized,coordinates,['spectral_'+str(i) for i in range(8)],policy)
            result.provenance.update(column_scales=scales.tolist(),physical_design_hash=content_hash(design),
                coefficient_units='scaled columns; physical coefficient = coefficient / column_scale',dataset_provenance=provenance)
            result.save(self.output/('tomography_'+component+'_scaled.json'))
            physical=result.coefficients/scales;physical_subsets=result.subset_coefficients/scales[:,None,:]
            for i,record in enumerate(result.checks):
                singular=[np.linalg.svd(normalized[i,ids],compute_uv=False).tolist() for ids in [list(range(12)),*subsets]]
                cross=error(design[i]@physical[i],labels[i]);repeat=error(physical_subsets[i,0],physical_subsets[i,1])
                full=dict(spectrum=i,component=component,**record,full_singular_values=singular[0],subset_singular_values=singular[1:],
                    physical_reconstruction_relative=cross['relative_l2'],physical_subset_relative=repeat['relative_l2'],
                    physical_subset_absolute_rms=repeat['absolute_rms'],column_scales=scales[i].tolist())
                self.m['tomography_rank_condition'].append(full)
                self.check('tomography_fixed_gates',record['accepted'] and max(record['subset_conditions'])<=25. and cross['tested_value']<=1e-10 and repeat['tested_value']<=1e-8,
                    spectrum=i,component=component,rank=record['rank'],condition=record['condition'],physical_subset_error=repeat['tested_value'])
                for j,name in enumerate(grammar(component).names):
                    self.m['tomography_coefficients'].append(dict(spectrum=i,E_minus=triples[i,0],E_plus=triples[i,1],omega=triples[i,2],component=component,
                        structure=name,coefficient=physical[i,j],scaled_coefficient=result.coefficients[i,j],column_scale=scales[i,j],
                        subset_A=physical_subsets[i,0,j],subset_B=physical_subsets[i,1,j],source_answer_compared=False))
            np.savez_compressed(self.output/('tomography_'+component+'.npz'),labels=labels,structures=design,scales=scales,
                physical_coefficients=physical,physical_subset_coefficients=physical_subsets,chi_L1=np.asarray(chi),chi_L2=np.asarray(chi_other),spectral_triplets=triples)
        self.check('all_tomography_cases',len(self.m['tomography_rank_condition'])==16)
        self.m['completed_stages'].append('tomography');self.flush()

    def run(self):
        try:
            self.prepare();self.controls();self.common_api();self.periodic_calibration();self.tomography()
            self.m['status']='READY_FOR_REVIEW'
        except Exception as exc:
            self.m.update(status='FAILED',error=repr(exc),traceback=traceback.format_exc(),scientific_stop=isinstance(exc,ScientificStop))
            write(self.output/'STOP.json',dict(error=repr(exc),scientific_stop=isinstance(exc,ScientificStop)))
        finally:
            for category in ('raw_backend_crosschecks','harmonic_checks','spectral_geometry_checks','regulator_checks','periodic_calibration','tomography_coefficients','tomography_rank_condition'):
                table(self.output/(category+'.csv'),self.m[category])
            self.flush()
        return self.m


def get_calibration():
    global _RESULT
    if _RESULT is None: _RESULT=Calibration().run()
    return _RESULT
