"""One accounted, fixed optical calibration, using the common dataset and solver.

All six channels stay in both designs. No energy functions are proposed or fit.
The predeclared sixteen jets are never screened, extended or reselected.
"""
import csv
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import traceback
import unittest
import numpy as np
from qgeom.core.domain import periodic_grid
from qgeom.core.model import PointState
from qgeom.discovery.pipeline import build_discovery_dataset
from qgeom.discovery.tomography import tomograph_coefficients
from qgeom.observables.optical import optical_tensor,hermitian_absorptive,absorptive_target
from qgeom.geometry.projectors import spectral_projector_derivative,berry_curvature_from_projector_derivatives
from qgeom.validation.provenance import content_hash,jsonable
from qgeom.validation.freeze import freeze_record
from qgeom.validation.audits import import_graph,boundary_violations
from .models import PeriodicOpticalModel,local_model
from .observable import OpticalTensorObservable
from .structures import grammar,band_state,channel_metadata

ROOT=Path(__file__).resolve().parents[4]
WORK=ROOT/'workflow/work/OPTICAL_T001'
_RESULT=None


def read(path): return json.loads(Path(path).read_text(encoding='utf-8'))
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,value):
    path=Path(path);temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(jsonable(value),indent=2,allow_nan=False)+'\n',encoding='utf-8');os.replace(temp,path)


def error(actual,reference):
    a,b=np.asarray(actual),np.asarray(reference)
    absolute=float(np.linalg.norm(a-b));norm=float(np.linalg.norm(b))
    return dict(absolute_norm=absolute,reference_norm=norm,relative_l2=absolute/max(norm,1e-12),
                tested_value=absolute if norm<1e-12 else absolute/norm,
                metric='absolute_norm' if norm<1e-12 else 'relative_l2',near_zero_norm=1e-12)


def current_trace_control(h,currents,omega,eta):
    """Direct orbital current traces for ONE jet; no response/geometry helper.

    Independent contraction code, sharing the task's microscopic ordered-pair
    expression and numerical eigendecomposition. It is not a second coupling
    derivation and is not a geometric-label shortcut.
    """
    energy,vectors=np.linalg.eigh(h);f=(1.,0.)
    projectors=[np.outer(vectors[:,n],vectors[:,n].conj()) for n in (0,1)]
    terms=np.zeros((2,2,2),complex)
    for pair,(n,m) in enumerate(((0,1),(1,0))):
        for a in (0,1):
            for b in (0,1):
                product=np.trace(projectors[n]@currents[a]@projectors[m]@currents[b])
                terms[pair,a,b]=(1j*(f[n]-f[m])*product/
                    ((energy[m]-energy[n])*(energy[n]-energy[m]+omega+1j*eta)))
    return terms.sum(axis=0),terms


class ScientificStop(RuntimeError): pass


class Calibration:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!='OPTICAL_T001' or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
            raise PermissionError('Use the cumulative accounted task runner')
        self.out=Path(os.environ['QGEOM_OUTPUT_DIR'])
        self.cfg=read(ROOT/'configs/OPTICAL_T001.json');self.plan=read(WORK/'PLANNED_CALIBRATION.json')
        self.m=dict(task_id='OPTICAL_T001',version='1.0',status='RUNNING',checks=[],events=[],completed_stages=[],
                    raw_optical_tensor_checks=[],gauge_diagnostics=[],design_rank_condition=[],tomography_calibration=[],
                    periodic_diagnostics=[],source_answer_compared=False,learned_coefficient_functions=0,final_test_exposure=False,
                    optional_liouvillian_equivalence='Not asserted or used for optical validation; old Xiang smoke is separate.')

    def flush(self): write(self.out/'metrics.json',self.m)
    def event(self,name,**details):
        record=dict(event=name,utc=datetime.now(timezone.utc).isoformat(),**details);self.m['events'].append(record)
        with (self.out/'events.jsonl').open('a',encoding='utf-8') as stream:
            stream.write(json.dumps(record)+'\n');stream.flush();os.fsync(stream.fileno())
        print(name,flush=True)
    def check(self,name,passed,**details):
        self.m['checks'].append(dict(name=name,passed=bool(passed),**details))
        if not passed:
            self.flush();raise ScientificStop('Fixed check failed: '+name)
    def compare(self,name,actual,reference,limit=1e-11,category='raw_optical_tensor_checks',**details):
        row=dict(name=name,**error(actual,reference),limit=limit,**details)
        row['passed']=row['tested_value']<=limit;self.m[category].append(row)
        self.check(name,row['passed'],value=row['tested_value'],limit=limit,**details)
    def freeze(self,name,payload):
        result=freeze_record(WORK/name,payload)
        self.event('FROZEN',file=name,file_sha256=sha(WORK/name),payload_sha256=result['sha256'])

    def prepare(self):
        self.check('config_hash',sha(ROOT/'configs/OPTICAL_T001.json')==self.plan['config_sha256'])
        for name,digest in read(WORK/'source_manifest.json').items():
            self.check('source_hash:'+name,sha(ROOT/name)==digest)
        self.check('thread_caps',all(os.environ.get(n)=='2' for n in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS')))
        graph=import_graph(ROOT/'src/qgeom');violations=boundary_violations(graph)
        self.check('transitive_import_audit',not violations,violations=violations)
        injected=dict(graph);injected['qgeom.observables.optical']=['qgeom.bridge'];injected['qgeom.bridge']=['qgeom.geometry.projectors']
        self.check('audit_detects_indirect_geometry_leak',bool(boundary_violations(injected)))
        injected=dict(graph);injected['qgeom.observables.optical']=['qgeom.benchmarks.optical_tensor.observable']
        self.check('audit_detects_benchmark_leak',bool(boundary_violations(injected)))
        write(self.out/'import_dependency_audit.json',dict(graph=graph,violations=violations,negative_controls_passed=True))
        self.freeze('CONVENTIONS_FREEZE.json',self.plan)
        entries=np.random.default_rng(self.cfg['local_jets']['seed']).uniform(-1.,1.,(16,2,4))
        bank=np.zeros((16,2,2,2),complex)
        bank[:,:,0,0]=entries[:,:,0];bank[:,:,1,1]=entries[:,:,1]
        bank[:,:,0,1]=entries[:,:,2]+1j*entries[:,:,3];bank[:,:,1,0]=bank[:,:,0,1].conj()
        self.bank=bank;self.designs=[];self.scales=[]
        for i,coordinates in enumerate(self.cfg['spectral_exposed']):
            model,state=local_model(coordinates,bank);design=grammar().evaluate(band_state(model,state,{}),{})
            scales=np.sqrt(np.mean(design**2,axis=0));self.check('positive_column_scales',np.all(scales>0),spectrum=i)
            self.designs.append(design);self.scales.append(scales)
            for label,indices in [('full',list(range(16))),('half_A',self.plan['subsets'][0]),('half_B',self.plan['subsets'][1])]:
                matrix=design[indices]/scales;sv=np.linalg.svd(matrix,compute_uv=False)
                rank=int(np.linalg.matrix_rank(matrix));condition=float(sv[0]/sv[-1])
                self.m['design_rank_condition'].append(dict(spectrum=i,subset=label,indices=indices,rank=rank,condition=condition,
                    singular_values=sv.tolist(),column_scales=scales.tolist(),passed=rank==6 and condition<=100))
        self.designs=np.asarray(self.designs);self.scales=np.asarray(self.scales)
        self.freeze('LOCAL_DESIGN_FREEZE.json',dict(seed=20261018,entries=entries,bank=bank,bank_sha256=content_hash(bank),
            spectral_coordinates=self.cfg['spectral_exposed'],design=self.designs,design_sha256=content_hash(self.designs),
            column_scales=self.scales,scaling='RMS of all 16 structural rows, per spectrum and column; no centering',
            channels=channel_metadata(),subsets=self.plan['subsets'],conditioning=self.m['design_rank_condition'],
            candidate_banks=1,selection_performed=False,raw_labels_evaluated=False))
        # Preserve a failed bank as a frozen artifact before stopping; never resample.
        self.check('all_frozen_designs_rank_and_condition',all(r['passed'] for r in self.m['design_rank_condition']))
        self.freeze('PERIODIC_CONTROL_FREEZE.json',self.plan['periodic'])
        self.m['completed_stages'].append('design_freeze');self.flush()

    def integrity(self,h,j,result,coordinates,label):
        for name,value in result['qa'].items():
            if name!='ordered_pair_count': self.check(name,value<=1e-11,context=label,value=value)
        self.check('ordered_pair_count',result['qa']['ordered_pair_count']==2,context=label)
        e=result['energies'];self.check('global_gap_and_filling',np.all(e[...,0]<0) and np.all(e[...,1]>0),context=label,minimum_gap=float(np.min(e[...,1]-e[...,0])))
        self.check('fixed_occupations',np.array_equal(result['occupations'],np.broadcast_to([1,0],e.shape)),context=label)
        absorb=hermitian_absorptive(result['sigma'])
        herm=float(np.max(np.linalg.norm(absorb-absorb.swapaxes(-1,-2).conj(),axis=(-2,-1))))
        self.m['raw_optical_tensor_checks'].append(dict(name='absorptive_hermiticity',context=label,absolute_norm=herm,tested_value=herm,metric='maximum_matrix_Frobenius',limit=1e-11,passed=herm<=1e-11))
        self.check('absorptive_hermiticity',herm<=1e-11,context=label,value=herm)
        self.check('absorptive_diagonal_real',float(np.max(np.abs(absorb[...,0,0].imag)))<=1e-11,context=label)
        for target in self.cfg['targets']:
            y=absorptive_target(result['sigma'],target)
            self.check('real_label',not np.iscomplexobj(y) and np.isfinite(y).all(),context=label,target=target,imaginary_error=0.)
        # A common frozen phase generator; no coefficient information enters.
        phases=np.random.default_rng(self.plan['gauge_seed']).uniform(-np.pi,np.pi,e.shape)
        phased=result['vectors']*np.exp(1j*phases[...,None,:])
        other=optical_tensor(h,j,coordinates['omega'],coordinates['eta'],[1,0],phased)
        self.compare('raw_gauge',other['sigma'],result['sigma'],category='gauge_diagnostics',context=label)

    def raw_controls(self):
        self.event('RAW_LABEL_START',designs_frozen=True)
        c=self.cfg['spectral_exposed'][0];model,state=local_model(c,self.bank)
        h=model.hamiltonian(state.k,state.params)[0];j=self.bank[0]
        response=optical_tensor(h,j,c['omega'],c['eta'],[1,0]);self.integrity(h,j,response,c,'fixed_jet_0')
        traced,terms=current_trace_control(h,j,c['omega'],c['eta'])
        self.compare('brute_force_current_trace',response['sigma'],traced)
        self.compare('ordered_pair_lower_upper',response['ordered_terms'][0,1],terms[0])
        self.compare('ordered_pair_upper_lower',response['ordered_terms'][1,0],terms[1])
        self.check('both_ordered_terms_nonzero',all(float(np.linalg.norm(t))>1e-12 for t in terms))
        self.compare('ordered_pair_sum',response['sigma'],response['ordered_terms'][0,1]+response['ordered_terms'][1,0])
        test=unittest.TestCase()
        with test.assertRaises(ValueError): optical_tensor(h,j,c['omega'],0,[1,0])
        with test.assertRaises(ValueError): optical_tensor(h,j,0,c['eta'],[1,0])
        with test.assertRaises(ValueError): optical_tensor(h,j,c['omega'],c['eta'],[1,2])
        bad=h.copy();bad[0,1]+=1j
        with test.assertRaises(ValueError): optical_tensor(bad,j,c['omega'],c['eta'],[1,0])
        self.check('invalid_input_guards',True)
        # Exercise immutable generic freeze behavior without altering real freezes.
        p=self.out/'freeze_guard.json';freeze_record(p,{'value':1});freeze_record(p,{'value':1})
        with test.assertRaises(ValueError): freeze_record(p,{'value':2})
        self.check('immutable_freeze_guard',read(p)['payload']=={'value':1})
        np.savez_compressed(self.out/'raw_control.npz',H=h,J=j,sigma=response['sigma'],ordered_terms=response['ordered_terms'],trace_terms=terms)
        self.m['completed_stages'].append('raw_integrity');self.flush()

    def periodic(self):
        self.event('PERIODIC_DIAGNOSTIC_START')
        x,y=periodic_grid(12);k=np.stack((x,y),axis=-1);model=PeriodicOpticalModel();controls=[]
        for params in self.plan['periodic']['models']:
            c=dict(omega=self.plan['periodic']['omega'],eta=self.plan['periodic']['eta'])
            state=PointState(k,params,params['id'],'calibration',c)
            h=model.hamiltonian(k,params);j=np.stack([model.derivative(k,a,params) for a in (0,1)],axis=-3)
            response=optical_tensor(h,j,c['omega'],c['eta'],[1,0]);self.integrity(h,j,response,c,params['id'])
            bands=band_state(model,state,{});features=grammar().evaluate(bands,{})
            self.m['periodic_diagnostics'].append(dict(model=params['id'],N=12,omega=c['omega'],eta=c['eta'],
                minimum_gap=float(np.min(response['energies'][...,1]-response['energies'][...,0])),
                maximum_absorptive_hermiticity=float(np.max(np.linalg.norm(hermitian_absorptive(response['sigma'])-hermitian_absorptive(response['sigma']).swapaxes(-1,-2).conj(),axis=(-2,-1)))),
                response_norm=float(np.linalg.norm(response['sigma']))))
            controls.append((response,features))
            np.savez_compressed(self.out/(params['id']+'.npz'),k=k,energies=response['energies'],sigma=response['sigma'],
                sigma_abs=hermitian_absorptive(response['sigma']),ordered_terms=response['ordered_terms'],structures=features,
                y_L=absorptive_target(response['sigma'],self.cfg['targets'][0]),y_H=absorptive_target(response['sigma'],self.cfg['targets'][1]))
        positive,g=controls[0];negative,g_other=controls[1]
        self.compare('orientation_isospectral',negative['energies'],positive['energies'])
        self.compare('orientation_tensor_transpose',negative['sigma'],positive['sigma'].swapaxes(-1,-2))
        self.compare('orientation_longitudinal_even',absorptive_target(negative['sigma'],self.cfg['targets'][0]),absorptive_target(positive['sigma'],self.cfg['targets'][0]))
        self.compare('orientation_hall_odd',absorptive_target(negative['sigma'],self.cfg['targets'][1]),-absorptive_target(positive['sigma'],self.cfg['targets'][1]))
        self.compare('orientation_curvature_odd',g_other[...,3],-g[...,3])
        self.compare('orientation_other_channels_even',g_other[...,[0,1,2,4,5]],g[...,[0,1,2,4,5]])
        # Gauge invariance of the new primitive, independently of all labels.
        bands=band_state(model,PointState(k,self.plan['periodic']['models'][0],'gauge','calibration'),{})
        phases=np.random.default_rng(self.plan['gauge_seed']).uniform(-np.pi,np.pi,bands.energies.shape)
        u=bands.vectors*np.exp(1j*phases[...,None,:]);v=u[..., :,0];p=v[..., :,None]*v.conj()[...,None,:]
        a,b=[spectral_projector_derivative(bands.energies,u,j,0) for j in bands.derivatives]
        self.compare('projector_curvature_gauge',berry_curvature_from_projector_derivatives(p,a,b),g[...,3],category='gauge_diagnostics')
        self.m['completed_stages'].append('periodic');self.flush()

    def tomography(self):
        self.event('TOMOGRAPHY_START',design_sha256=sha(WORK/'LOCAL_DESIGN_FREEZE.json'))
        coordinates={key:np.array([c[key] for c in self.cfg['spectral_exposed']]) for key in ('E_lower','E_upper','omega','eta')}
        for target in self.cfg['targets']:
            labels=[];designs=[];responses=[];provenance=[]
            for index,c in enumerate(self.cfg['spectral_exposed']):
                model,state=local_model(c,self.bank);observable=OpticalTensorObservable(c['omega'],c['eta'],target)
                dataset=build_discovery_dataset(model,observable,grammar(),[state],{},band_state)
                response=observable.last_response
                self.integrity(model.matrices,self.bank,response,c,target+'_'+str(index))
                self.check('same_frozen_six_channels',grammar().names==self.cfg['geometry_structures'] and np.array_equal(dataset.structure_matrix,self.designs[index]),target=target,spectrum=index)
                labels.append(dataset.raw_labels);designs.append(dataset.structure_matrix);responses.append(response['sigma']);provenance.append(dataset.provenance)
            y=np.asarray(labels);g=np.asarray(designs)
            self.check('fixed_tomography_shapes',y.shape==(4,16) and g.shape==(4,16,6),target=target)
            result=tomograph_coefficients(y,g/self.scales[:,None,:],coordinates,[f'optical_spectrum_{i}' for i in range(4)],
                dict(subsets=self.plan['subsets'],max_condition=100.,max_residual=1e-10,max_subset_discrepancy=1e-8,near_zero_norm=1e-12))
            physical=result.coefficients/self.scales;subsets=result.subset_coefficients/self.scales[:,None,:]
            result.provenance.update(column_scales=self.scales.tolist(),physical_coefficients=physical.tolist(),
                                     data_provenance=provenance,physical_design_sha256=content_hash(g))
            result.save(self.out/('tomography_'+target+'.json'))
            for i,r in enumerate(result.checks):
                residual=error(g[i]@physical[i],y[i]);repeat=error(subsets[i,0],subsets[i,1])
                row=dict(target=target,spectrum=i,**self.cfg['spectral_exposed'][i],**r,
                         physical_reconstruction=residual,physical_subset_disagreement=repeat,
                         coefficients=physical[i].tolist(),subset_coefficients=subsets[i].tolist(),columns=grammar().names,column_scales=self.scales[i].tolist())
                self.m['tomography_calibration'].append(row)
                self.check('tomography_gates',r['accepted'] and max(r['subset_conditions'])<=100 and residual['tested_value']<=1e-10 and repeat['tested_value']<=1e-8,
                           target=target,spectrum=i,physical_residual=residual['tested_value'],physical_subset=repeat['tested_value'])
            np.savez_compressed(self.out/('dataset_'+target+'.npz'),labels=y,structures=g,column_scales=self.scales,
                coefficients=physical,subset_coefficients=subsets,complex_sigma=np.asarray(responses),
                **coordinates)
        self.check('fixed_case_count',len(self.m['tomography_calibration'])==8)
        self.m['completed_stages'].append('tomography');self.flush()

    def existing_smokes(self):
        from qgeom.discovery import pipeline,tomography
        from qgeom.benchmarks.q1_two_band import run as q1
        from qgeom.benchmarks.mitscherling_dc import run as dc
        from qgeom.benchmarks.xiang_2024_ff import observable as xiang
        self.check('same_common_builder',build_discovery_dataset is pipeline.build_discovery_dataset and q1.build_discovery_dataset is build_discovery_dataset and dc.build_discovery_dataset is build_discovery_dataset)
        self.check('same_common_tomography',tomograph_coefficients is tomography.tomograph_coefficients and dc.tomograph_coefficients is tomograph_coefficients)
        a=q1.smoke();gold=read(ROOT/'tests/fixtures/framework_golden.json')
        expected=np.asarray(gold['q1_label_real']).ravel()+1j*np.asarray(gold['q1_label_imag']).ravel()
        self.compare('existing_q1_smoke',a.raw_labels,expected)
        self.check('existing_q1_shape',a.structure_matrix.shape==(64,4))
        data,result=dc.smoke();self.check('existing_dc_smoke',result.accepted and data.raw_labels.shape==(16,))
        # These are saved exposed Xiang raw-control matrices only, never an optical answer.
        path=ROOT/'workflow/outbox/XIANG_FF_T001/control_complex_responses.npz'
        with np.load(path,allow_pickle=False) as saved:
            raw=xiang.bare_band_data(saved['H'],saved['J']);first=xiang.band_harmonic_response(raw,.37)['chi'];second=xiang.orbital_liouville_response(raw,.37)['chi']
            self.compare('existing_xiang_band_smoke',first,saved['chi_L1_0_1'])
            self.compare('existing_xiang_orbital_smoke',second,saved['chi_L2_0_1'])
        write(self.out/'COMMON_API_REUSE.json',dict(dataset_builder=build_discovery_dataset.__module__+'.'+build_discovery_dataset.__name__,
            solver=tomograph_coefficients.__module__+'.'+tomograph_coefficients.__name__,same_actual_functions=True,
            q1_rows=64,dc_rows=16,xiang_control_matrices=3,full_old_experiments_rerun=False,
            old_coefficients_used_in_optical=False,xiang_optical_physical_equivalence_claimed=False,
            all_states_role='calibration; no train/validation/final split created',
            freeze_helper=freeze_record.__module__+'.'+freeze_record.__name__))
        self.m['completed_stages'].append('existing_smokes');self.flush()

    def run(self):
        try:
            self.prepare();self.raw_controls();self.periodic();self.tomography();self.existing_smokes()
            self.m['status']='READY_FOR_REVIEW'
        except Exception as exc:
            self.m.update(status='FAILED',error=repr(exc),traceback=traceback.format_exc(),scientific_stop=isinstance(exc,ScientificStop))
            write(self.out/'STOP.json',dict(error=repr(exc),scientific_stop=isinstance(exc,ScientificStop)))
        finally:
            for category in ('raw_optical_tensor_checks','gauge_diagnostics','design_rank_condition','tomography_calibration','periodic_diagnostics'):
                rows=self.m[category];fields=list(dict.fromkeys(k for r in rows for k in r))
                with (self.out/(category+'.csv')).open('w',newline='',encoding='utf-8') as stream:
                    writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader()
                    for row in rows:writer.writerow({k:json.dumps(jsonable(v)) if isinstance(v,(list,dict,np.ndarray)) else v for k,v in row.items()})
            self.flush()
        return self.m


def get_calibration():
    global _RESULT
    if _RESULT is None: _RESULT=Calibration().run()
    return _RESULT
