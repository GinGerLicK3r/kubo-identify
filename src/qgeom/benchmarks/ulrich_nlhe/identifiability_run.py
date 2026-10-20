"""T004 fixed-grammar geometry/rank/IBP audit; no raw-response evaluation."""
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
from qgeom.core.model import PointState, ModelMetadata
from qgeom.core.bands import BandState, diagonalize_state
from qgeom.geometry.band_jets import band_jet_geometry
from qgeom.geometry.projectors import quantum_metric_from_interband_matrix_elements
from qgeom.validation.freeze import freeze_record, require_frozen_record
from qgeom.validation.provenance import jsonable
from qgeom.validation.structural_identifiability import structural_rank
from qgeom.validation.ibp_equivalence import periodic_difference, periodic_divergence
from qgeom.observables.tensor_projection import project_quadratic_tensor
from .models import controls, momentum_grid, PAULI
from .identifiability_grammar import NAMES, FORMULAS, ALGEBRAIC_RELATIONS, candidates, ibp_field

ROOT=Path(__file__).resolve().parents[4];TASK='ULRICH_NLHE_T004';WORK=ROOT/'workflow/work'/TASK
def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,v):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);temp=p.with_suffix(p.suffix+'.tmp')
    with temp.open('w',encoding='utf-8') as f:f.write(json.dumps(jsonable(v),indent=2,allow_nan=False)+'\n');f.flush();os.fsync(f.fileno())
    temp.replace(p)
def table(p,rows):
    rows=list(rows)
    if not rows:return
    with Path(p).open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
def append(p,row):
    p=Path(p);exists=p.exists()
    with p.open('a',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(row))
        if not exists:writer.writeheader()
        writer.writerow(row)
def save_arrays(p,**arrays):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);temp=p.with_suffix('.pending.npz')
    np.savez_compressed(temp,**arrays);temp.replace(p)
def load_arrays(p):
    with np.load(p,allow_pickle=False) as data:return {key:data[key] for key in data.files}


class JetBank:
    model_id='T004_geometry_only_local_quadratic_jets'
    metadata=ModelMetadata(2,((-1.,1.),(-1.,1.)),dict(geometry_only=True),2)
    def __init__(self,data):self.h0=data['H0'];self.j=data['J'];self.h=data['Hessian']
    def hamiltonian(self,q,params):
        return self.h0+sum(q[i]*self.j[:,i] for i in range(2))+.5*sum(q[i]*q[j]*self.h[:,i,j] for i in range(2) for j in range(2))
    def derivative(self,q,axis,params):return self.j[:,axis]+sum(q[j]*self.h[:,axis,j] for j in range(2))
    def second_derivative(self,q,i,j,params):return self.h[:,i,j]


class OrbitalTransform:
    def __init__(self,model,u):self.original=model;self.u=u;self.model_id=model.model_id;self.metadata=model.metadata
    def transform(self,a):return self.u.conj().T@a@self.u
    def hamiltonian(self,k,p):return self.transform(self.original.hamiltonian(k,p))
    def derivative(self,k,i,p):return self.transform(self.original.derivative(k,i,p))
    def second_derivative(self,k,i,j,p):return self.transform(self.original.second_derivative(k,i,j,p))


def evaluate_geometry(model,k):
    bands=diagonalize_state(model,PointState(np.asarray(k),{},model.model_id,'geometry_calibration'),{})
    dd=np.stack([np.stack([model.second_derivative(k,i,j,{}) for j in range(2)],axis=-3) for i in range(2)],axis=-4)
    return band_jet_geometry(bands,dd),bands,dd


class GeometryFailure(RuntimeError):pass


class Audit:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):raise PermissionError('Use guarded accounted entry point')
        self.config=read(ROOT/'configs/ULRICH_NLHE_T004.json');self.plan=read(WORK/'PLAN.json')
        self.sources=read(WORK/'source_manifest.json')
        for p,h in self.sources.items():
            if sha(ROOT/p)!=h:raise PermissionError('Frozen code/config changed: '+p)
        for p,h in self.plan['input_hashes'].items():
            if sha(ROOT/p)!=h:raise PermissionError('Input cache/source changed: '+p)
        self.models=controls(read(ROOT/'configs/ULRICH_NLHE_KUBO_T001.json'))
        self.m=read(WORK/'metrics.json') if (WORK/'metrics.json').exists() else dict(task_id=TASK,status='IMPLEMENTING',
            prepared=False,grids_completed=[],derivatives_done=False,jets_done=False,rank_done=False,ibp_done=False,
            checks=[],new_Kubo_evaluations=0,coefficient_fits=0,new_final_holdouts=[])
        if (WORK/'STOP.json').exists() or self.m['status']!='IMPLEMENTING':raise PermissionError('Completed/stopped task; preserve evidence')
    def flush(self):write(WORK/'metrics.json',self.m)
    def event(self,name,**data):
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(dict(event=name,utc=datetime.now(timezone.utc).isoformat(),**data))+'\n');f.flush();os.fsync(f.fileno())
    def gate(self,case,name,passed,absolute=0.,normalized=0.,limit=1e-10,details=None):
        row=dict(case=case,check=name,absolute_error=float(absolute),normalized_error=float(normalized),limit=limit,passed=bool(passed),details=json.dumps(details or {}))
        append(WORK/'geometry_backend_checks.csv',row);self.m['checks'].append(row);self.flush()
        if not passed:raise GeometryFailure(case+': '+name)
    def compare(self,case,name,a,b,limit=1e-10):
        absolute=float(np.max(np.abs(a-b)));normalized=absolute/max(float(np.max(np.abs(b))),1e-12)
        self.gate(case,name,normalized<=limit,absolute,normalized,limit)
    def freeze(self):
        result=require_frozen_record(WORK/'T004_GRAMMAR_FREEZE.json')
        if sha(WORK/'local_jets.npz')!=result['local_jets_sha256']:raise PermissionError('Frozen jets changed')
        return result
    def prepare(self):
        if self.m['prepared']:raise PermissionError('Preparation already complete')
        if list(NAMES)!=self.config['tensor_templates']:raise ValueError('Grammar ordering differs from supplied configuration')
        cfg=self.config['local_jet_probes'];rng=np.random.default_rng(cfg['seed']);h0s=[];js=[];hs=[];coefficients=[]
        for anchor in cfg['spectral_anchors']:
            jc=rng.normal(size=(64,2,4))*.5;hc=rng.normal(size=(64,3,4))*.35
            j=np.einsum('...c,cij->...ij',jc,PAULI);ht=np.einsum('...c,cij->...ij',hc,PAULI)
            h=np.empty((64,2,2,2,2),complex);h[:,0,0]=ht[:,0];h[:,0,1]=h[:,1,0]=ht[:,1];h[:,1,1]=ht[:,2]
            h0s.append(np.broadcast_to(np.diag(anchor),(64,2,2)).copy());js.append(j);hs.append(h)
            coefficients.append(dict(anchor=anchor,J_coefficients=jc,Hessian_coefficients=hc))
        save_arrays(WORK/'local_jets.npz',H0=np.concatenate(h0s),J=np.concatenate(js),Hessian=np.concatenate(hs))
        write(WORK/'local_jet_manifest.json',dict(seed=cfg['seed'],rng='numpy.default_rng PCG64',
            ordering='anchor order, then J[64,2,4], then Hessian[64,3,4]; I,sigma_x,sigma_y,sigma_z; xx,xy,yy',
            data=coefficients,sha256=sha(WORK/'local_jets.npz'),rejections=0,geometry_only=True))
        payload=dict(task_id=TASK,version='1.0',utc=datetime.now(timezone.utc).isoformat(),config=self.config,plan=self.plan,
            names=NAMES,formulas=FORMULAS,algebraic_relations=ALGEBRAIC_RELATIONS,
            local_jets_sha256=sha(WORK/'local_jets.npz'),local_jet_manifest_sha256=sha(WORK/'local_jet_manifest.json'),
            source_hashes=self.sources,resource_counters=read(WORK/'PREFLIGHT.json'),
            backend='spectral projector derivatives; central periodic scalar derivatives; nondegenerate HF band Hessian',
            canonical_band='lower',geometry_phase_convention='Omega_ij=i Tr P[dP_i,dP_j]',
            rank_policy='no centering, per-design column RMS scaling, threshold 1e-10, pivoted QR coordinate map only',
            combined_model_weighting='Each model block divided by sqrt(2*number_of_points); no duplicate mu geometry',
            response_coefficients_fitted=False)
        freeze_record(WORK/'T004_GRAMMAR_FREEZE.json',payload)
        self.event('GRAMMAR_AND_ALL_JETS_FROZEN',sha256=sha(WORK/'T004_GRAMMAR_FREEZE.json'))
        suite=unittest.defaultTestLoader.discover(str(ROOT/'tests'),pattern='test_structural_identifiability.py')
        result=unittest.TextTestRunner(verbosity=2,failfast=True).run(suite)
        self.m['tests']=dict(run=result.testsRun,errors=len(result.errors),failures=len(result.failures))
        self.gate('unit_tests','focused_tests',result.wasSuccessful())
        reused=[]
        for case in self.config['exposed_cases']:
            for n in self.config['grids']:
                key=f"{case['model']}_mu{case['mu']}_N{n}_s0.0";base=ROOT/'workflow/outbox/ULRICH_NLHE_T003/arrays'/key
                data=load_arrays(base/'arrays.npz');hall=data['hall'];error=float(np.max(np.abs(hall-(2/3)*(data['yxx']-data['xxy']))))
                finite=all(np.isfinite(a).all() and a.shape==(n,n) for a in data.values());rms=float(np.sqrt(np.mean(hall*hall)))
                self.gate(key,'cached_raw_Hall_integrity',finite and error<=1e-11 and rms>0,absolute=error,limit=1e-11)
                reused.append(dict(model=case['model'],mu=case['mu'],N=n,source_sha256=sha(base/'arrays.npz'),
                    projection_error=error,L2_norm=float(np.linalg.norm(hall)),RMS=rms,BZ_mean=float(hall.mean()),
                    finite_fraction=float(np.isfinite(hall).mean()),minimum=float(hall.min()),maximum=float(hall.max()),
                    positive_contribution=float(np.maximum(hall,0).mean()),negative_contribution=float(np.minimum(hall,0).mean()),
                    cancellation_index=float(np.abs(hall).mean())/max(abs(float(hall.mean())),1e-15),
                    sign_changing=bool(hall.min()<0<hall.max()),pointwise_nonzero=bool(rms>0),new_Kubo_evaluations=0))
        table(WORK/'raw_Hall_reuse_checks.csv',reused)
        self.m['prepared']=True;self.flush()
    def geometry_gates(self,case,geo,bands,dd):
        p=geo['projectors'];g=geo['metric'];o=geo['curvature'];gap=np.diff(geo['energies'],axis=-1)
        finite=all(np.isfinite(v).all() for v in geo.values())
        self.gate(case,'finite_and_gap',finite and np.all(gap>1.),details=dict(minimum_gap=float(gap.min())))
        self.compare(case,'projector_hermiticity',p,p.swapaxes(-1,-2).conj())
        self.compare(case,'projector_idempotence',p@p,p)
        identity=np.broadcast_to(np.eye(2),p.shape[:-3]+(2,2));self.compare(case,'projector_completeness',p.sum(axis=-3),identity)
        self.compare(case,'dP_hermiticity',geo['dprojectors'],geo['dprojectors'].swapaxes(-1,-2).conj())
        self.compare(case,'two_band_metric_equality',g[...,1,:,:],g[...,0,:,:])
        self.compare(case,'two_band_curvature_opposite',o[...,1,:,:],-o[...,0,:,:])
        direct=np.empty_like(g)
        for band in (0,1):
            for i in (0,1):
                for j in (0,1):direct[...,band,i,j]=quantum_metric_from_interband_matrix_elements(bands.energies,bands.vectors,bands.derivatives[i],bands.derivatives[j],band)
        self.compare(case,'direct_interband_metric',g,direct)
        error=np.abs(np.linalg.det(g)-o[...,0,1]**2/4)
        scale=np.maximum(np.trace(g,axis1=-2,axis2=-1)**2,1e-24);norm=float(np.max(error/scale))
        self.gate(case,'det_metric_curvature_identity',norm<=1e-10,float(error.max()),norm,details=dict(scale='per-point trace(g)^2, floor 1e-24'))
    def grid(self,name,n):
        self.freeze();key=f'{name}_N{n}'
        if not self.m['prepared'] or (name,n) not in [('U1',64),('U1',96),('U2',64),('U2',96)] or key in self.m['grids_completed']:raise PermissionError('Invalid/completed geometry grid')
        geo,bands,dd=evaluate_geometry(self.models[name],momentum_grid(n));self.geometry_gates(key,geo,bands,dd)
        step=2*np.pi/n;dg=np.stack([periodic_difference(geo['metric'][...,0,:,:],i,step) for i in (0,1)],axis=-3)
        do=np.stack([periodic_difference(geo['curvature'][...,0,:,:],i,step) for i in (0,1)],axis=-3)
        raw,hall,design=candidates(geo,dg,do)
        destination=WORK/'grids'/key;destination.mkdir(parents=True,exist_ok=True)
        save_arrays(destination/'primitives.npz',**{k:geo[k] for k in ('energies','metric','curvature','velocities','hessians')},dmetric=dg,dcurvature=do)
        save_arrays(destination/'candidate_tensors.npz',raw=raw,hall=hall,columns=design)
        self.m['grids_completed'].append(key);self.flush();self.event('GEOMETRY_GRID_COMPLETED',model=name,N=n,mu_independent=True)
    def derivatives(self):
        design=self.freeze()
        if len(self.m['grids_completed'])!=4 or self.m['derivatives_done']:raise PermissionError('Four geometry grids required exactly once')
        points=np.asarray(self.plan['fixed_k_points']);steps=[2*np.pi/64,2*np.pi/96,np.pi/96]
        reference_steps=[1e-4,5e-5];rows=[];u=np.array([[1,1j],[1j,1]])/np.sqrt(2)
        for name in ('U1','U2'):
            model=self.models[name];base,bands,dd=evaluate_geometry(model,points)
            phases=np.exp(1j*np.stack([.37+np.sin(points[:,0]),-.91+np.cos(points[:,1])],axis=-1))
            gauged=band_jet_geometry(BandState(bands.energies,bands.vectors*phases[...,None,:],bands.derivatives),dd)
            rotated,_,_=evaluate_geometry(OrbitalTransform(model,u),points)
            for primitive in ('metric','curvature','velocities','hessians'):
                self.compare(name,'gauge_phase_'+primitive,gauged[primitive],base[primitive])
                self.compare(name,'constant_orbital_'+primitive,rotated[primitive],base[primitive])
            values={}
            for step in steps+reference_steps:
                differences={p:[] for p in ('metric','curvature','velocities')}
                for axis in (0,1):
                    offset=np.eye(2)[axis]*step;plus,_,_=evaluate_geometry(model,points+offset);minus,_,_=evaluate_geometry(model,points-offset)
                    for p in differences:
                        a,b=(plus[p][...,0,:,:],minus[p][...,0,:,:]) if p!='velocities' else (plus[p],minus[p])
                        differences[p].append((a-b)/(2*step))
                values[step]={p:np.stack(v,axis=-3) if p!='velocities' else np.stack(v,axis=-1) for p,v in differences.items()}
            for primitive in ('metric','curvature','velocities'):
                ref=values[reference_steps[-1]][primitive] if primitive!='velocities' else base['hessians']
                ref_error=float(np.sqrt(np.mean((values[reference_steps[0]][primitive]-values[reference_steps[-1]][primitive])**2)))
                ref_scale=max(float(np.sqrt(np.mean(ref*ref))),1e-12)
                self.gate(name,'derivative_reference_stability_'+primitive,ref_error<=1e-9 or ref_error/ref_scale<=1e-6,ref_error,ref_error/ref_scale,1e-6)
                errors=[]
                for step in steps:
                    error=float(np.sqrt(np.mean((values[step][primitive]-ref)**2)));errors.append(error)
                    rows.append(dict(model=name,primitive=primitive,step=step,RMS_error=error,reference_RMS=ref_scale,
                        previous_error_ratio=errors[-2]/error if len(errors)>1 and error>0 else None,
                        reference_steps=json.dumps(reference_steps),reference_step_disagreement=ref_error,
                        values=json.dumps(values[step][primitive].tolist()),reference_values=json.dumps(ref.tolist())))
                self.gate(name,'derivative_refinement_'+primitive,all(b<=a+1e-10 for a,b in zip(errors[:-1],errors[1:])),
                          absolute=errors[-1],details=dict(errors=errors,ratios=[a/b if b>0 else None for a,b in zip(errors[:-1],errors[1:])],
                          interpretation='measured truncation diagnostic, not exact derivatives'))
            save_arrays(WORK/f'{name}_anchor_derivative_diagnostics.npz',k=points,**{f'{p}_h{i}':values[h][p] for i,h in enumerate(steps+reference_steps) for p in values[h]},analytic_hessians=base['hessians'])
        table(WORK/'derivative_step_convergence.csv',rows);self.m['derivatives_done']=True;self.flush()
    def jets(self):
        self.freeze()
        if not self.m['derivatives_done'] or self.m['jets_done']:raise PermissionError('Derivative controls required exactly once')
        bank=JetBank(load_arrays(WORK/'local_jets.npz'));center,bands,dd=evaluate_geometry(bank,np.zeros(2));self.geometry_gates('local_jet_centers',center,bands,dd)
        for step in self.config['local_jet_probes']['finite_difference_steps']:
            derivatives={p:[] for p in ('metric','curvature')}
            for axis in (0,1):
                offset=np.eye(2)[axis]*step;plus,_,_=evaluate_geometry(bank,offset);minus,_,_=evaluate_geometry(bank,-offset)
                gap=min(float(np.diff(plus['energies'],axis=-1).min()),float(np.diff(minus['energies'],axis=-1).min()))
                self.gate('local_jets','sample_point_gap',gap>1,details=dict(step=step,axis=axis,minimum_gap=gap))
                for p in derivatives:derivatives[p].append((plus[p][...,0,:,:]-minus[p][...,0,:,:])/(2*step))
            dg,do=(np.stack(derivatives[p],axis=-3) for p in ('metric','curvature'))
            raw,hall,columns=candidates(center,dg,do)
            save_arrays(WORK/f'local_jet_candidates_h{step}.npz',raw=raw,hall=hall,columns=columns,dmetric=dg,dcurvature=do)
        coarse=load_arrays(WORK/'local_jet_candidates_h0.001.npz');fine=load_arrays(WORK/'local_jet_candidates_h0.0005.npz')
        write(WORK/'local_jet_derivative_stability.json',{key:dict(RMS_step_difference=float(np.sqrt(np.mean((coarse[key]-fine[key])**2))),
            relative_L2_step_difference=float(np.linalg.norm(coarse[key]-fine[key]))/max(float(np.linalg.norm(fine[key])),1e-12),
            exact_derivative_claimed=False) for key in ('dmetric','dcurvature','columns')})
        self.m['jets_done']=True;self.flush();self.event('LOCAL_JET_GEOMETRY_COMPLETED',anchors=3,jets_per_anchor=64,new_Kubo_evaluations=0)
    def ranks(self):
        self.freeze()
        if not self.m['jets_done'] or self.m['rank_done']:raise PermissionError('All geometry controls must pass before rank')
        records={};grid_rows=[];jet_rows=[];relations=[]
        def analyze(key,x,context,target):
            record=structural_rank(x,list(NAMES));records[key]=record
            target.append(dict(**context,rank=record['rank'],raw_rank=record['raw_rank'],condition=record['retained_subspace_condition'],
                condition_warning=record['condition_warning'],basis_names=json.dumps(record['qr_basis_names']),
                column_RMS=json.dumps(record['column_rms']),zero_columns=json.dumps(record['zero_columns']),
                singular_values=json.dumps(record['scaled_singular_values']),raw_singular_values=json.dumps(record['raw_singular_values']),
                map_residual=record['reconstruction_relative_error']))
        grids={}
        for name in ('U1','U2'):
            for n in (64,96):
                key=f'{name}_N{n}';data=load_arrays(WORK/'grids'/key/'candidate_tensors.npz');x=data['columns'].reshape(-1,19);grids[key]=x
                analyze(key,x,dict(model=name,N=n,weighting='single_model_no_mu_duplication'),grid_rows)
                for dependent,base,factor in ALGEBRAIC_RELATIONS:
                    a=data['hall'][...,NAMES.index(dependent),:,:,:];b=factor*data['hall'][...,NAMES.index(base),:,:,:]
                    absolute=float(np.max(np.abs(a-b)));normal=absolute/max(float(np.max(np.abs(b))),1e-12)
                    relations.append(dict(case=key,dependent=dependent,base=base,factor=factor,absolute_error=absolute,normalized_error=normal,
                        classification='POINTWISE_IDENTITY',basis='independent index algebra plus synthetic primitive test',passed=normal<=1e-10))
                    self.gate(key,'predeclared_algebra_'+dependent,normal<=1e-10,absolute,normal)
        for n in (64,96):
            x=np.concatenate([grids[f'{name}_N{n}']/np.sqrt(2*len(grids[f'{name}_N{n}'])) for name in ('U1','U2')])
            analyze(f'combined_N{n}',x,dict(model='equal_U1_U2',N=n,weighting='equal_model_blocks_no_mu_duplication'),grid_rows)
        for step in self.config['local_jet_probes']['finite_difference_steps']:
            data=load_arrays(WORK/f'local_jet_candidates_h{step}.npz')['columns'].reshape(3,64,19)
            for anchor in range(3):
                for half,select in [('full',slice(None)),('first',slice(0,32)),('second',slice(32,64))]:
                    key=f'anchor{anchor}_h{step}_{half}'
                    analyze(key,data[anchor,select],dict(anchor=anchor,xi_minus=self.config['local_jet_probes']['spectral_anchors'][anchor][0],
                        xi_plus=self.config['local_jet_probes']['spectral_anchors'][anchor][1],step=step,bank=half),jet_rows)
        transfers={}
        for step in self.config['local_jet_probes']['finite_difference_steps']:
            data=load_arrays(WORK/f'local_jet_candidates_h{step}.npz')['columns'].reshape(3,64,19)
            for anchor in range(3):
                full=records[f'anchor{anchor}_h{step}_full'];indices=full['qr_basis_indices'];names=full['qr_basis_names']
                for half,select in [('first',slice(0,32)),('second',slice(32,64))]:
                    transfers[f'anchor{anchor}_h{step}_{half}_full_basis']=structural_rank(data[anchor,select][:,indices],names)
        comparisons=[]
        reference=np.asarray(records['U1_N96']['raw_null_projector'])
        for key,record in records.items():
            comparisons.append(dict(design=key,reference='U1_N96',rank=record['rank'],null_projector_distance=float(np.linalg.norm(np.asarray(record['raw_null_projector'])-reference)),
                QR_names_can_differ=True,interpretation='comparison of original-column dependency spans, not response fitting'))
        write(WORK/'structural_nullspace.json',dict(records=records,full_bank_QR_subset_half_checks=transfers,span_comparisons=comparisons,classification='numerical dependencies; algebraically certified subset listed separately',
            local_fixed_spectrum_not_BZ=True,response_span_tested=False))
        table(WORK/'grid_structural_rank.csv',grid_rows);table(WORK/'local_jet_rank.csv',jet_rows)
        write(WORK/'pointwise_identity_checks.json',relations)
        self.m['rank_summary']=dict(grid_ranks=[r['rank'] for r in grid_rows],local_jet_ranks=[r['rank'] for r in jet_rows],
            local_rank_stable=len({r['rank'] for r in jet_rows})==1,local_condition_warning=any(r['condition_warning'] for r in jet_rows),
            full_QR_subsets_stable_on_halves=all(r['rank']==r['columns'] for r in transfers.values()),
            transferred_subset_condition_warning=any(r['condition_warning'] for r in transfers.values()),
            original_columns=19,pointwise_algebra_relations=8,coefficient_tomography_performed=False)
        self.m['rank_done']=True;self.flush()
    def ibp(self):
        self.freeze()
        if not self.m['rank_done'] or self.m['ibp_done']:raise PermissionError('Rank study required exactly once')
        rows=[];products={};fieldrecords=[]
        for name in ('U1','U2'):
            for n in (64,96):
                data=load_arrays(WORK/'grids'/f'{name}_N{n}'/'primitives.npz');step=2*np.pi/n;stored={}
                for prefactor in ('gap','band_center'):
                    for family in (0,1,2):
                        field,expanded=ibp_field(data,data['dmetric'],data['dcurvature'],prefactor,family)
                        direct=periodic_divergence(field,(step,step));hd=project_quadratic_tensor(direct).hall;he=project_quadratic_tensor(expanded).hall
                        key=f'{prefactor}_family{family}';stored[key+'_direct']=hd;stored[key+'_expanded']=he
                        product=float(np.sqrt(np.mean((hd-he)**2)));products[name,n,prefactor,family]=product
                        fieldrecords.append(dict(model=name,N=n,prefactor=prefactor,family=family,full_tensor_product_RMS_error=product))
                        for a in (0,1):
                            for b in (0,1):
                                for c in (0,1):
                                    v=hd[...,a,b,c];mean=float(v.mean());rms=float(np.sqrt(np.mean(v*v)));threshold=max(1e-12,1e-10*rms)
                                    passed=abs(mean)<=threshold
                                    rows.append(dict(model=name,N=n,prefactor=prefactor,family=family,component=f'{a};{b}{c}',mean=mean,RMS=rms,maxabs=float(np.max(np.abs(v))),
                                        mean_over_RMS=abs(mean)/max(rms,1e-30),threshold=threshold,passed=passed,product_RMS_error=float(np.sqrt(np.mean((v-he[...,a,b,c])**2)))))
                                    self.gate(f'{name}_N{n}','IBP_direct_mean_'+key+f'_{a}{b}{c}',passed,abs(mean),abs(mean)/max(rms,1e-30),threshold)
                save_arrays(WORK/f'IBP_{name}_N{n}.npz',**stored)
        refinements=[]
        for name in ('U1','U2'):
            for prefactor in ('gap','band_center'):
                for family in (0,1,2):
                    coarse,fine=products[name,64,prefactor,family],products[name,96,prefactor,family]
                    passed=fine<coarse or max(fine,coarse)<=1e-12
                    refinements.append(dict(model=name,prefactor=prefactor,family=family,error_N64=coarse,error_N96=fine,ratio=coarse/fine if fine else None,
                        status='REFINEMENT_OBSERVED' if passed else 'INCONCLUSIVE_PRODUCT_RULE'))
        self.gate('IBP','nonzero_pointwise_divergence',max(r['maxabs'] for r in rows)>1e-10,details=dict(maxabs=max(r['maxabs'] for r in rows)))
        table(WORK/'IBP_divergence_checks.csv',rows)
        write(WORK/'IBP_equivalence_classes.json',dict(
            classification='INTEGRATED_DIVERGENCE_EQUIVALENCE',six_fields=self.plan['IBP_fields'],
            boundary_assumptions='Smooth periodic full BZ; endpoint-excluded central discrete derivative; constant multiples only; no discontinuous T0 occupations',
            product_rule_refinement=refinements,full_tensor_product_errors=fieldrecords,
            exact_leibniz_at_finite_step=False,pointwise_columns_removed=False,
            unknown_spectral_coefficients='Not quotiented. partial_l(C V_l) includes (partial_l C)V_l; a constant-prefactor null relation cannot discard arbitrary C-weighted columns.',
            interpretation='Exhibited vector fields certify equal integrated representatives; they do not establish pointwise equality or explain the cached Kubo means.'))
        self.m['ibp_product_rule_passed']=all(r['status']=='REFINEMENT_OBSERVED' for r in refinements)
        self.m['ibp_done']=True;self.flush()
    def finish(self):
        self.freeze()
        if not self.m['ibp_done']:raise PermissionError('Audit incomplete')
        summary=self.m['rank_summary']
        if not self.m['ibp_product_rule_passed']:status='INCONCLUSIVE_GEOMETRY'
        elif any(r<19 for r in summary['local_jet_ranks']):status='UNDERDETERMINED_BASIS'
        else:status='READY_FOR_REVIEW'
        self.m.update(status=status,original_channels_uniquely_identifiable=False,
            reduced_span_structurally_plausible=summary['local_rank_stable'] and summary['full_QR_subsets_stable_on_halves'] and not summary['local_condition_warning'] and not summary['transferred_subset_condition_warning'],
            response_in_candidate_span_established=False,next_task_authorized=False)
        self.flush();write(WORK/'CHECKPOINT_DECISION.json',{k:self.m[k] for k in ('task_id','status','rank_summary','original_channels_uniquely_identifiable','reduced_span_structurally_plausible','response_in_candidate_span_established','next_task_authorized')})
    def run(self,args):
        self.event('STAGE_STARTED',arguments=args)
        try:
            if args==['prepare']:self.prepare()
            elif len(args)==3 and args[0]=='grid':self.grid(args[1],int(args[2]))
            elif args in (['derivatives'],['jets'],['ranks'],['ibp'],['finish']):getattr(self,args[0])()
            else:raise ValueError('Unknown T004 stage')
            self.event('STAGE_COMPLETED',arguments=args,status=self.m['status']);print(json.dumps(dict(stage=args,status=self.m['status'],checks=len(self.m['checks']))));return 0
        except Exception as exc:
            self.m.update(status='INCONCLUSIVE_GEOMETRY' if isinstance(exc,GeometryFailure) else 'FAILED',error=repr(exc));self.flush()
            write(WORK/'STOP.json',dict(task_id=TASK,status=self.m['status'],stage=args,error=repr(exc),scientific_failure=isinstance(exc,GeometryFailure)))
            traceback.print_exc();return 1
