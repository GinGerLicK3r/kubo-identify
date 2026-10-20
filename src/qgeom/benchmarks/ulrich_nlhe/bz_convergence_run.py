"""Frozen T003 integration pilot; unchanged raw component and tensor APIs."""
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
from qgeom.core.model import PointState
from qgeom.core.bands import diagonalize_state
from qgeom.observables.nonlinear_dc import NonlinearDCGreenFunction
from qgeom.observables.tensor_projection import project_quadratic_tensor
from qgeom.validation.bz_convergence import SquareMesh, summarize_scalar, classify_sequence, checkpoint_status
from qgeom.validation.freeze import freeze_record, require_frozen_record
from qgeom.validation.provenance import content_hash, jsonable
from .models import controls, momentum_grid
from .hall_projection import collect_tensor

ROOT=Path(__file__).resolve().parents[4]
TASK='ULRICH_NLHE_T003'
WORK=ROOT/'workflow/work'/TASK


def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,v):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    temporary=p.with_suffix(p.suffix+'.tmp')
    with temporary.open('w',encoding='utf-8') as stream:
        stream.write(json.dumps(jsonable(v),indent=2,allow_nan=False)+'\n');stream.flush();os.fsync(stream.fileno())
    temporary.replace(p)
def table(p,rows):
    rows=list(rows)
    if not rows:return
    with Path(p).open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
def array_file(p,**arrays):
    p=Path(p);temp=p.with_suffix('.pending.npz');np.savez_compressed(temp,**arrays);temp.replace(p)
def point_values(model,k,mu,gamma,a,bc):
    state=PointState(k,{},model.model_id,'previously_exposed_calibration')
    return NonlinearDCGreenFunction(output_axis=a,input_axes=bc,temperature=0.,gamma=gamma,chemical_potential=mu).evaluate_pointwise(model,state,{})


def local_spot_checks():
    """The single predeclared U1/mu/N64 local control; called by one focused test."""
    design=require_frozen_record(WORK/'T003_DESIGN_FREEZE.json')
    model=controls(design['T001_config'])['U1'];mu=-2.9;gamma=design['config']['gamma']
    indices=np.asarray(design['spot_indices'],dtype=int)
    k=momentum_grid(64)[indices[:,0],indices[:,1]]
    y=point_values(model,k,mu,gamma,1,(0,0));x=point_values(model,k,mu,gamma,0,(0,1))
    full=collect_tensor(model,k,mu,gamma);projection=project_quadratic_tensor(full)
    results=[]
    def compare(name,a,b,relative_limit=1e-10,absolute_limit=1e-11):
        for j in range(len(k)):
            error=float(np.max(np.abs(a[j]-b[j])))
            rel=float(np.linalg.norm(a[j]-b[j]))/max(float(np.linalg.norm(a[j])),float(np.linalg.norm(b[j])),1e-11)
            results.append(dict(model='U1',mu=mu,N=64,point=j,ix=int(indices[j,0]),iy=int(indices[j,1]),
                                kx=float(k[j,0]),ky=float(k[j,1]),check=name,absolute_error=error,relative_error=rel,
                                absolute_limit=absolute_limit,relative_limit=relative_limit,passed=error<=absolute_limit or rel<=relative_limit))
    compare('two_components_vs_full_projector',(2/3)*(y-x),projection.hall[...,1,0,0])
    compare('Hxy_Hyx',model.second_derivative(k,0,1,{}),model.second_derivative(k,1,0,{}),1e-11)
    for a in (0,1):
        compare('raw_'+str(a)+'_xy_yx',point_values(model,k,mu,gamma,a,(0,1)),point_values(model,k,mu,gamma,a,(1,0)),1e-11)
    table(WORK/'raw_tensor_spot_checks.csv',results)
    array_file(WORK/'spot_control.npz',indices=indices,k=k,raw=full,ohmic=projection.ohmic,hall=projection.hall,yxx=y,xxy=x)
    return results


class PhysicsFailure(RuntimeError):pass


class Pilot:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
            raise PermissionError('Use the accounted T003 runner')
        self.plan=read(WORK/'PLAN.json');self.config=read(ROOT/'configs/ULRICH_NLHE_T003.json')
        self.sources=read(WORK/'source_manifest.json')
        for path,digest in self.sources.items():
            if sha(ROOT/path)!=digest:raise PermissionError('Frozen source/config mismatch: '+path)
        for path,digest in self.plan['input_hashes'].items():
            if sha(ROOT/path)!=digest:raise PermissionError('Upstream evidence mismatch: '+path)
        self.models=controls(read(ROOT/'configs/ULRICH_NLHE_KUBO_T001.json'))
        self.metrics=read(WORK/'metrics.json') if (WORK/'metrics.json').exists() else dict(
            task_id=TASK,status='IMPLEMENTING',prepared=False,completed_meshes=[],cases=[],checks=[],cache_events=[],
            source_answer_used=False,new_final_holdouts=[],optional_UI_used=False)
        if (WORK/'STOP.json').exists():raise PermissionError('Task stopped; preserve successful chunks and diagnose before any repair')
        if self.metrics['status']!='IMPLEMENTING':raise PermissionError('Task already evaluated; reuse its results')
    def flush(self):write(WORK/'metrics.json',self.metrics)
    def event(self,name,**details):
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as stream:
            stream.write(json.dumps(dict(event=name,utc=datetime.now(timezone.utc).isoformat(),**details))+'\n');stream.flush();os.fsync(stream.fileno())
    def check(self,name,passed,**details):
        self.metrics['checks'].append(dict(check=name,passed=bool(passed),**details));self.flush()
        if not passed:raise PhysicsFailure(name)
    def prepare(self):
        if self.metrics['prepared']:raise PermissionError('Prepare completed; reuse existing evidence')
        payload=dict(task_id=TASK,version='1.0',utc=datetime.now(timezone.utc).isoformat(),config=self.config,
            T001_config=read(ROOT/'configs/ULRICH_NLHE_KUBO_T001.json'),source_hashes=self.sources,plan=self.plan,
            spot_indices=self.plan['spot_indices'],schedule=self.plan['schedule'],seed=None,
            chunksize=4096,flatten_order='C, ij mesh, second index fastest',
            reduction='concatenate successful chunks in order; NumPy float64 mean on complete C-order scalar arrays',
            velocity='Hellmann-Feynman diag(U^dagger dH/dk U); max Euclidean gradient over both bands and k',
            convergence_rule=dict(relative_mean=.01,relative_rms=.001,absolute_floor=1e-10,signal_multiple=5.),
            sign_policy='A numerically passing resolved case with unstable N64/N96/N128 sign is INCONCLUSIVE_GRID',
            resource_counters=read(WORK/'PREFLIGHT.json'),optional_UI=False,exposure='U1/U2 previously exposed calibration only')
        freeze_record(WORK/'T003_DESIGN_FREEZE.json',payload)
        self.event('DESIGN_FROZEN',sha256=sha(WORK/'T003_DESIGN_FREEZE.json'))
        suite=unittest.TestSuite()
        for pattern in ('test_bz_convergence.py','test_ulrich_bz_convergence.py'):
            suite.addTests(unittest.defaultTestLoader.discover(str(ROOT/'tests'),pattern=pattern))
        result=unittest.TextTestRunner(verbosity=2,failfast=True).run(suite)
        self.metrics['tests']=dict(run=result.testsRun,failures=len(result.failures),errors=len(result.errors))
        self.check('generic_and_local_tests',result.wasSuccessful())
        # Reuse historical components and means verbatim, without any old Kubo evaluation.
        historical=[]
        prior=ROOT/'workflow/outbox/ULRICH_NLHE_T002'
        for case in self.config['controls']:
            for n in (12,20):
                name,mu=case['model_id'],case['mu'];p=prior/f'{name}_N{n}_mu{mu}_g0.18_tensors.npz'
                with np.load(p,allow_pickle=False) as data:
                    arrays=dict(yxx=data['raw'][...,1,0,0],xxy=data['raw'][...,0,0,1],hall=data['hall'][...,1,0,0])
                original=list(csv.DictReader((prior/'full_tensor_components.csv').open(newline='',encoding='utf-8')))
                stats={key:summarize_scalar(v,SquareMesh(n)) for key,v in arrays.items()}
                for key,kind,component in [('yxx','raw','y;xx'),('xxy','raw','x;xy'),('hall','hall','y;xx')]:
                    old=next(x for x in original if x['model']==name and float(x['mu'])==mu and int(x['N'])==n and float(x['gamma'])==.18 and x['tensor']==kind and x['component']==component)
                    difference=abs(stats[key]['mean']-float(old['BZ_mean']))
                    self.check('historical_array_matches_saved_mean',difference<=1e-11,model=name,mu=mu,N=n,component=key,absolute_error=difference)
                    stats[key]['mean']=float(old['BZ_mean'])
                historical.append(self.summary_row(name,mu,n,0.,stats,float(old['minimum_gap']),'T002_exact_cache'))
                self.metrics['cache_events'].append(dict(kind='historical_T002',path=p.relative_to(ROOT).as_posix(),sha256=sha(p),physics_recomputed=False))
        table(WORK/'historical_N12_N20.csv',historical)
        self.metrics['prepared']=True;self.flush();self.event('PREPARE_COMPLETED')
    def summary_row(self,name,mu,n,shift,stats,gap,origin):
        row=dict(model=name,mu=mu,gamma=.18,temperature=0.,N=n,shift_x=shift,shift_y=shift,origin=origin)
        for key,values in stats.items():
            for label in ('mean','rms','minimum','maximum','max_absolute','finite_fraction','nonfinite_count'):
                row[label+'_'+key]=values[label]
        row.update(positive_hall=stats['hall']['positive_contribution'],negative_hall=stats['hall']['negative_contribution'],
                   mean_absolute_hall=stats['hall']['mean_absolute'],cancellation_index=stats['hall']['cancellation_index'],
                   minimum_gap=gap,mean_projection_absolute_error=abs(stats['hall']['mean']-(2/3)*(stats['yxx']['mean']-stats['xxy']['mean'])))
        return row
    def mesh(self,n,shift):
        if not self.metrics['prepared']:raise PermissionError('Prepare must pass first')
        schedule=self.plan['schedule'];index=len(self.metrics['completed_meshes'])
        if index>=len(schedule) or schedule[index]!=dict(N=n,shift=shift):raise PermissionError('Unexpected/repeated mesh stage')
        design=require_frozen_record(WORK/'T003_DESIGN_FREEZE.json')
        self.event('MESH_STARTED',N=n,shift=shift)
        for case in self.config['controls']:
            name,mu=case['model_id'],case['mu'];key=f'{name}_mu{mu}_N{n}_s{shift}'
            destination=WORK/'cases'/key;destination.mkdir(parents=True,exist_ok=True)
            result_file=destination/'result.json'
            if result_file.exists():
                result=read(result_file)
                if result['source_design_sha256']!=sha(WORK/'T003_DESIGN_FREEZE.json'):raise PermissionError('Completed case design mismatch')
                if sha(destination/'arrays.npz')!=result['arrays_sha256']:raise PermissionError('Completed case cache corrupt')
                self.metrics['cache_events'].append(dict(kind='completed_T003_case',case=key,physics_recomputed=False))
            else:
                model=self.models[name];mesh=SquareMesh(n,(shift,shift))
                k=momentum_grid(n) if shift==0 else mesh.points();flat=k.reshape(-1,2)
                blocks=[];gaps=[];velocities=[]
                for begin in range(0,len(flat),design['chunksize']):
                    end=min(begin+design['chunksize'],len(flat));chunk=destination/f'chunk_{begin:06d}'
                    meta_path=chunk.with_suffix('.json');npz_path=chunk.with_suffix('.npz')
                    identity=content_hash(dict(case=case,N=n,shift=shift,begin=begin,end=end,gamma=.18,T=0,
                                               design_sha256=sha(WORK/'T003_DESIGN_FREEZE.json')))
                    if meta_path.exists():
                        meta=read(meta_path)
                        if meta['identity']!=identity or meta['arrays_sha256']!=sha(npz_path):raise PermissionError('Chunk identity mismatch')
                        self.metrics['cache_events'].append(dict(kind='completed_T003_chunk',case=key,begin=begin,physics_recomputed=False))
                    else:
                        points=flat[begin:end]
                        y=point_values(model,points,mu,.18,1,(0,0));x=point_values(model,points,mu,.18,0,(0,1));hall=(2/3)*(y-x)
                        bands=diagonalize_state(model,PointState(points,{},name,'previously_exposed_calibration'),{})
                        # Only band velocities are used here; no geometric feature is constructed.
                        gradient=np.stack([np.einsum('...in,...ij,...jn->...n',bands.vectors.conj(),v,bands.vectors).real for v in bands.derivatives],axis=-1)
                        gap=np.diff(bands.energies,axis=-1)[...,0];speed=np.linalg.norm(gradient,axis=-1)
                        array_file(npz_path,yxx=y,xxy=x,hall=hall)
                        finite=all(np.isfinite(a).all() for a in (y,x,hall,gap,speed))
                        self.check('chunk_finite',finite,case=key,begin=begin,nonfinite_count=sum(int(np.count_nonzero(~np.isfinite(a))) for a in (y,x,hall,gap,speed)))
                        self.check('minimum_direct_gap',np.all(gap>1.),case=key,begin=begin,minimum=float(gap.min()))
                        meta=dict(identity=identity,case=key,begin=begin,end=end,arrays_sha256=sha(npz_path),
                                  minimum_gap=float(gap.min()),max_band_velocity=float(speed.max()),finite=True)
                        write(meta_path,meta);self.event('CHUNK_COMPLETED',case=key,begin=begin,end=end,sha256=meta['arrays_sha256'])
                    with np.load(npz_path,allow_pickle=False) as data:blocks.append({key:data[key] for key in ('yxx','xxy','hall')})
                    gaps.append(meta['minimum_gap']);velocities.append(meta['max_band_velocity'])
                arrays={key:np.concatenate([b[key] for b in blocks]).reshape(n,n) for key in ('yxx','xxy','hall')}
                array_file(destination/'arrays.npz',**arrays)
                # Reopen saved arrays for the required pointwise and integrated identity checks.
                with np.load(destination/'arrays.npz',allow_pickle=False) as data:
                    exact=float(np.max(np.abs(data['hall']-(2/3)*(data['yxx']-data['xxy']))))
                    self.check('saved_array_pointwise_identity',exact==0.,case=key,absolute_error=exact)
                    stats={key:summarize_scalar(data[key],mesh) for key in ('yxx','xxy','hall')}
                    if name=='U1' and mu==-2.9 and n==64 and shift==0:
                        with np.load(WORK/'spot_control.npz',allow_pickle=False) as spot:
                            ix=spot['indices'];actual=data['hall'][ix[:,0],ix[:,1]];reference=spot['hall'][...,1,0,0]
                            err=float(np.max(np.abs(actual-reference)));rel=float(np.linalg.norm(actual-reference))/max(float(np.linalg.norm(reference)),1e-11)
                            self.check('saved_N64_vs_full_tensor_spot',err<=1e-11 or rel<=1e-10,absolute_error=err,relative_error=rel)
                row=self.summary_row(name,mu,n,shift,stats,min(gaps),'new_T003')
                self.check('mean_linear_projection',row['mean_projection_absolute_error']<=1e-11,case=key,absolute_error=row['mean_projection_absolute_error'])
                resolution=dict(model=name,mu=mu,N=n,shift_x=shift,shift_y=shift,Delta_k=float(2*np.pi/n),
                    max_band_velocity=max(velocities),gamma=.18,velocity_displacement_over_gamma=max(velocities)*2*np.pi/n/.18,
                    diagnostic_only=True,acceptance_gate=False)
                result=dict(case=key,row=row,stats=stats,resolution=resolution,arrays_sha256=sha(destination/'arrays.npz'),
                            chunk_count=len(blocks),source_design_sha256=sha(WORK/'T003_DESIGN_FREEZE.json'))
                write(result_file,result)
            if key not in self.metrics['cases']:self.metrics['cases'].append(key)
            self.flush();self.export_tables();self.event('CASE_COMPLETED',case=key)
        self.metrics['completed_meshes'].append(dict(N=n,shift=shift));self.flush();self.event('MESH_COMPLETED',N=n,shift=shift)
    def export_tables(self):
        done=[read(WORK/'cases'/key/'result.json') for key in self.metrics['cases']]
        historical=list(csv.DictReader((WORK/'historical_N12_N20.csv').open(newline='',encoding='utf-8')))
        table(WORK/'bz_mean_convergence.csv',historical+[x['row'] for x in done])
        if done:table(WORK/'resolution_diagnostics.csv',[x['resolution'] for x in done])
    def finish(self):
        design=require_frozen_record(WORK/'T003_DESIGN_FREEZE.json');cases=[]
        for case in self.config['controls']:
            values=[read(WORK/'cases'/key/'result.json') for key in self.metrics['cases']]
            subset=[v for v in values if v['row']['model']==case['model_id'] and v['row']['mu']==case['mu']]
            unshifted={v['row']['N']:v['stats']['hall'] for v in subset if v['row']['shift_x']==0}
            shifted=next((v['stats']['hall'] for v in subset if v['row']['shift_x']==.5),None)
            classification=classify_sequence(unshifted,shifted)
            cases.append(dict(model=case['model_id'],mu=case['mu'],**classification))
        self.metrics['case_classifications']=cases;self.metrics['status']=checkpoint_status(cases)
        if self.metrics['completed_meshes']!=design['schedule']:self.metrics['status']='INCONCLUSIVE_GRID'
        flat=[]
        for c in cases:flat.append({k:json.dumps(v) if isinstance(v,(dict,list)) else v for k,v in c.items()})
        table(WORK/'bz_grid_gate.csv',flat);self.export_tables();self.flush()
        self.event('TASK_EVALUATED',status=self.metrics['status'])
    def run(self,args):
        try:
            if args==['prepare']:self.prepare()
            elif args==['finish']:self.finish()
            elif len(args)==3 and args[0]=='mesh':self.mesh(int(args[1]),float(args[2]))
            else:raise ValueError('Expected prepare, mesh N shift, or finish')
            print(json.dumps(dict(stage=args,status=self.metrics['status'],cases_completed=len(self.metrics['cases']))));return 0
        except Exception as exc:
            self.metrics.update(status='FAILED',error=repr(exc),scientific_failure=isinstance(exc,PhysicsFailure));self.flush()
            write(WORK/'STOP.json',dict(task_id=TASK,status='FAILED',stage=args,error=repr(exc),scientific_failure=isinstance(exc,PhysicsFailure)))
            traceback.print_exc();return 1


if __name__=='__main__':raise SystemExit(Pilot().run(sys.argv[1:]))
