"""Bounded full-tensor calibration using the unchanged T001 matrix observable."""
from dataclasses import dataclass
from datetime import datetime,timezone
import csv
import hashlib
import itertools
import json
import os
from pathlib import Path
import sys
import traceback
import unittest
import numpy as np
from qgeom.core.model import PointState
from qgeom.observables.nonlinear_dc import NonlinearDCGreenFunction
from qgeom.observables.tensor_projection import project_quadratic_tensor,cubic_power
from qgeom.validation.freeze import freeze_record,require_frozen_record
from .models import controls,momentum_grid
from .run import eigenbasis_diagnostic

ROOT=Path(__file__).resolve().parents[4]
WORK=ROOT/'workflow/work/ULRICH_NLHE_T002'
TASK='ULRICH_NLHE_T002'
COMPONENTS=((0,0,0),(0,0,1),(0,1,1),(1,0,0),(1,0,1),(1,1,1))
AXES='xy'


def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def clean(v):
    if isinstance(v,np.ndarray):return clean(v.tolist())
    if isinstance(v,np.generic):return clean(v.item())
    if isinstance(v,dict):return {k:clean(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)):return [clean(x) for x in v]
    if isinstance(v,float) and not np.isfinite(v):return None
    return v
def write(p,v):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(clean(v),indent=2,allow_nan=False)+'\n',encoding='utf-8')
def append_row(p,row):
    p=Path(p);exists=p.exists()
    with p.open('a',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(row))
        if not exists:writer.writeheader()
        writer.writerow(clean(row))
def label(abc):return AXES[abc[0]]+';'+AXES[abc[1]]+AXES[abc[2]]


def collect_tensor(model,k,mu,gamma,*,cached_yxx=None):
    """Six existing component evaluations; exchange is independently gated first."""
    raw=np.empty(k.shape[:-1]+(2,2,2));state=PointState(k,{},model.model_id,'calibration_exposed')
    for a,b,c in COMPONENTS:
        if (a,b,c)==(1,0,0) and cached_yxx is not None:
            values=np.asarray(cached_yxx)
            if values.shape!=k.shape[:-1] or not np.isfinite(values).all():raise ValueError('Invalid cached y;xx array')
        else:
            observable=NonlinearDCGreenFunction(output_axis=a,input_axes=(b,c),chemical_potential=mu,gamma=gamma)
            values=observable.evaluate_pointwise(model,state,{})
        raw[...,a,b,c]=values;raw[...,a,c,b]=values
    return raw


@dataclass
class TransformedControl:
    original: object
    unitary: np.ndarray | None = None
    shift: float = 0.
    @property
    def model_id(self):return self.original.model_id
    def transform(self,a):return a if self.unitary is None else self.unitary.conj().T@a@self.unitary
    def hamiltonian(self,k,params):
        h=self.transform(self.original.hamiltonian(k,params));return h+self.shift*np.eye(h.shape[-1])
    def derivative(self,k,axis,params):return self.transform(self.original.derivative(k,axis,params))
    def second_derivative(self,k,b,c,params):return self.transform(self.original.second_derivative(k,b,c,params))


class ScientificStop(RuntimeError):pass


class HallTask:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
            raise PermissionError('Use the accounted T002 runner')
        self.config=read(ROOT/'configs/ULRICH_NLHE_T002.json');self.plan=read(WORK/'PLAN.json')
        self.old_config=read(ROOT/'configs/ULRICH_NLHE_KUBO_T001.json');self.models=controls(self.old_config)
        self.m=read(WORK/'metrics.json') if (WORK/'metrics.json').exists() else {
            'task_id':TASK,'version':'1.0','status':'IMPLEMENTING','completed_stages':[],'checks':[],
            'events':[],'cached_yxx_reused':[],'new_final_holdouts':[],'geometric_answer_used':False,
            'normalization':'provisional_S8_unit_integral','finite_temperature_validated':False,'BZ_convergence_claimed':False}
        self.gates=self.config['gates'];self.out=Path(os.environ['QGEOM_OUTPUT_DIR'])
        for p,h in read(WORK/'source_manifest.json').items():
            if sha(ROOT/p)!=h:raise PermissionError('Frozen source/config changed: '+p)
        for p,h in self.plan['input_hashes'].items():
            if sha(ROOT/p)!=h:raise PermissionError('Upstream input changed: '+p)
        if (WORK/'STOP.json').exists():raise PermissionError('Task stopped; preserve evidence')
    def flush(self):write(WORK/'metrics.json',self.m)
    def event(self,event,**details):
        row={'event':event,'utc':datetime.now(timezone.utc).isoformat(),**details};self.m['events'].append(row)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as stream:
            stream.write(json.dumps(clean(row))+'\n');stream.flush();os.fsync(stream.fileno())
        self.flush()
    def check(self,name,passed,**details):
        self.m['checks'].append({'name':name,'passed':bool(passed),**details});self.flush()
        if not passed:raise ScientificStop(name)
    def row(self,file,row):append_row(WORK/(file+'.csv'),row)
    def comparison(self,file,context,actual,expected,relative_limit=1e-10,absolute_limit=1e-11):
        a,b=np.asarray(actual),np.asarray(expected);d=a-b
        absolute=float(np.max(np.abs(d)));reference=max(float(np.linalg.norm(a)),float(np.linalg.norm(b)),1e-11)
        relative=float(np.linalg.norm(d))/reference
        passed=bool(np.isfinite(d).all() and (relative<=relative_limit or absolute<=absolute_limit))
        self.row(file,{**context,'absolute_error':absolute,'relative_error':relative,'reference_norm':reference,
                       'relative_limit':relative_limit,'absolute_limit':absolute_limit,'passed':passed})
        self.check(context['check'],passed,**{k:v for k,v in context.items() if k!='check'},absolute_error=absolute,relative_error=relative)
    def projection_checks(self,raw,context):
        projected=project_quadratic_tensor(raw);o,h=projected.ohmic,projected.hall
        po,ph=project_quadratic_tensor(o),project_quadratic_tensor(h)
        scale=np.maximum(1.,np.max(np.abs(raw),axis=(-3,-2,-1)))
        def normcheck(name,actual,expected,limit=None):
            error=np.abs(np.asarray(actual)-np.asarray(expected));extra=error.ndim-scale.ndim
            normalized=error/scale[(...,)+(None,)*extra]
            value=float(np.max(normalized));bound=self.gates['tensor_projector_normalized_max'] if limit is None else limit
            passed=bool(np.isfinite(error).all() and value<=bound)
            self.row('hall_projection_checks',{**context,'check':name,'absolute_error':float(np.max(error)),
                'normalized_error':value,'limit':bound,'passed':passed})
            self.check(name,passed,**context,normalized_error=value)
        for name,a,b in [('PO_squared',po.ohmic,o),('PH_squared',ph.hall,h),('PO_PH',ph.ohmic,np.zeros_like(h)),
                         ('PH_PO',po.hall,np.zeros_like(o)),('decomposition',o+h,raw),('hall_bc_exchange',h,h.swapaxes(-1,-2)),
                         ('Hall_yxx_2over3',h[...,1,0,0],(2/3)*(raw[...,1,0,0]-raw[...,0,0,1])),
                         ('Hall_xxy_minus_half',h[...,0,0,1],-.5*h[...,1,0,0])]:normcheck(name,a,b)
        prefix=tuple(range(o.ndim-3));axes=tuple(range(o.ndim-3,o.ndim))
        for perm in itertools.permutations(range(3)):
            normcheck('ohmic_permutation_'+''.join(map(str,perm)),o,o.transpose(prefix+tuple(axes[i] for i in perm)))
        for i,field in enumerate(self.freeze['fields_by_dimension']['2']):
            e=np.asarray(field);power=cubic_power(h,e)
            rms=np.sqrt(np.mean(raw*raw,axis=(-3,-2,-1)))
            weighted=np.einsum('...abc,a,b,c->...',np.abs(raw),np.abs(e),np.abs(e),np.abs(e))
            denom=np.maximum(1.,np.maximum(weighted,rms*np.linalg.norm(e)**3));value=float(np.max(np.abs(power)/denom))
            limit=self.gates['hall_power_contraction_normalized_max'];passed=bool(value<=limit)
            self.row('hall_projection_checks',{**context,'check':'hall_power_field_'+str(i),'absolute_error':float(np.max(np.abs(power))),
                'normalized_error':value,'limit':limit,'passed':passed});self.check('hall_power',passed,**context,field_index=i,normalized_error=value)
        axes=tuple(range(raw.ndim-3));mean_raw=raw.mean(axis=axes) if axes else raw
        mean_o=o.mean(axis=axes) if axes else o;mean_h=h.mean(axis=axes) if axes else h;mean_proj=project_quadratic_tensor(mean_raw)
        mean_scale=max(1.,float(np.max(np.abs(mean_raw))))
        for name,a,b in [('projection_commutes_mean_O',mean_o,mean_proj.ohmic),('projection_commutes_mean_H',mean_h,mean_proj.hall),
                         ('mean_Hall_yxx_2over3',mean_h[1,0,0],(2/3)*(mean_raw[1,0,0]-mean_raw[0,0,1])),
                         ('mean_Hall_xxy_minus_half',mean_h[0,0,1],-.5*mean_h[1,0,0])]:
            absolute=float(np.max(np.abs(a-b)));value=absolute/mean_scale;limit=self.gates['tensor_projector_normalized_max']
            self.row('hall_projection_checks',{**context,'check':name,'absolute_error':absolute,'normalized_error':value,'limit':limit,'passed':value<=limit})
            self.check(name,value<=limit,**context,normalized_error=value)
        return projected
    def prepare(self):
        old=read(ROOT/self.plan['T001_freeze'])
        rng=np.random.default_rng(self.config['frozen_algebra_seeds']['random_tensor_seed'])
        fields={str(d):rng.normal(size=(8,d)).tolist() for d in (2,3,4)}
        fields['2']+=self.config['frozen_algebra_seeds']['explicit_2d_fields']
        payload={'task_id':TASK,'version':'1.0','utc':datetime.now(timezone.utc).isoformat(),'config':self.config,
            'random_tensor_seed':20261018,'field_rng':'numpy.random.default_rng PCG64; dimensions in 2,3,4 order',
            'fields_by_dimension':fields,'fixed_k_points':old['fixed_k_points'],
            'unitary_real':old['unitary_real'],'unitary_imag':old['unitary_imag'],'energy_zero_shift':old['energy_zero_shift'],
            'mutation_detection_relative':old['negative_mutation_minimum'],'mutation_fixture':{'seed':913,'energy':.21,'mu':.43,'gamma':.29},
            'model_config':self.old_config,'plan':self.plan,'source_manifest':read(WORK/'source_manifest.json'),
            'source_normalization':'provisional_S8_unit_integral','new_final_holdouts':[],
            'algebra_normalization':'per-point max(1,max(abs(raw)))',
            'power_normalization':'max(1,sum(abs(raw_abc E_a E_b E_c)),RMS(raw)*norm(E)^3)',
            'inversion_reference_scale':'maximum absolute raw component over the same UI grid',
            'signal_reference_scale':'per fixed-k RMS over all 8 raw tensor entries, floor 1e-10'}
        freeze_record(WORK/'T002_DESIGN_FREEZE.json',payload);self.freeze=payload
        self.event('DESIGN_FROZEN',sha256=sha(WORK/'T002_DESIGN_FREEZE.json'))
        suite=unittest.defaultTestLoader.discover(str(ROOT/'tests'),pattern='test_ulrich_hall_projection.py')
        result=unittest.TextTestRunner(verbosity=2,failfast=True).run(suite)
        self.m['tests']={'run':result.testsRun,'failures':len(result.failures),'errors':len(result.errors)};self.flush()
        self.check('synthetic_and_mutation_tests',result.wasSuccessful())
        # Copy numerical residuals from this command without rerunning its tests.
        for name in ('algebra_projection_checks','mixed_vertex_mutation_checks'):
            (WORK/(name+'.csv')).write_bytes((self.out/(name+'.csv')).read_bytes())
    def controls_phase(self):
        points=np.asarray(self.freeze['fixed_k_points']);gamma=.18;signals=[];arrays={}
        self.event('FIXED_POINT_CALIBRATION_STARTED',models=['U1','U2','UI'],role='previously_exposed_calibration')
        for name,model in self.models.items():
            h=model.hamiltonian(points,{});eps=np.linalg.eigvalsh(h);gap=eps[:,1]-eps[:,0]
            self.check('sampled_gap',np.all(gap>self.gates['min_gap_at_calibration_points']),model=name,minimum=float(gap.min()))
            hx,hy=model.derivative(points,0,{}),model.derivative(points,1,{})
            hxy,hyx=model.second_derivative(points,0,1,{}),model.second_derivative(points,1,0,{})
            for mu in self.config['physical_parameters']['calibration'][name]:
                ctx={'model':name,'N':'fixed_points','mu':mu,'gamma':gamma}
                for i in range(len(points)):
                    self.comparison('raw_backend_xxy_checks',{**ctx,'point':i,'check':'Hxy_Hyx_contact_exchange'},hxy[i],hyx[i],1e-11,1e-11)
                state=PointState(points,{},name,'calibration_exposed')
                for a in (0,1):
                    values=[]
                    for bc in ((0,1),(1,0)):
                        values.append(NonlinearDCGreenFunction(output_axis=a,input_axes=bc,chemical_potential=mu,gamma=gamma).evaluate_pointwise(model,state,{}))
                    for i in range(len(points)):
                        self.comparison('raw_backend_xxy_checks',{**ctx,'point':i,'check':AXES[a]+'_xy_yx_raw_exchange'},values[0][i],values[1][i],1e-11,1e-11)
                xxy=NonlinearDCGreenFunction(output_axis=0,input_axes=(0,1),chemical_potential=mu,gamma=gamma).evaluate_pointwise(model,state,{})
                reference,_=eigenbasis_diagnostic((h,hx,hx,hy,hxy),mu,gamma)
                for i in range(len(points)):
                    self.comparison('raw_backend_xxy_checks',{**ctx,'point':i,'check':'x_xy_independent_eigenbasis'},xxy[i],reference[i])
                raw=collect_tensor(model,points,mu,gamma);p=self.projection_checks(raw,ctx)
                u=np.asarray(self.freeze['unitary_real'])+1j*np.asarray(self.freeze['unitary_imag'])
                delta=self.freeze['energy_zero_shift']
                for control,changed,newmu in [('constant_orbital_U2',TransformedControl(model,unitary=u),mu),
                                              ('common_energy_zero_shift',TransformedControl(model,shift=delta),mu+delta)]:
                    changed_raw=collect_tensor(changed,points,newmu,gamma);pc=project_quadratic_tensor(changed_raw)
                    for tensor,a,b in [('raw',raw,changed_raw),('ohmic',p.ohmic,pc.ohmic),('hall',p.hall,pc.hall)]:
                        for i in range(len(points)):
                            self.comparison('basis_covariance_and_energy_shift',{**ctx,'point':i,'tensor':tensor,'check':control},a[i],b[i])
                key=f'{name}_mu{mu}';arrays.update({key+'_raw':raw,key+'_ohmic':p.ohmic,key+'_hall':p.hall})
                if name in ('U1','U2'):
                    for i in range(len(points)):
                        scale=max(float(np.sqrt(np.mean(raw[i]**2))),1e-10);value=float(p.hall[i,1,0,0]);threshold=1e-8*scale
                        row={**ctx,'point':i,'kx':float(points[i,0]),'ky':float(points[i,1]),'hall_yxx':value,'raw_RMS_scale':scale,
                             'threshold':threshold,'signal_ratio':abs(value)/scale,'nonzero_signal':abs(value)>threshold}
                        self.row('signal_gate',row);signals.append(row)
        np.savez_compressed(WORK/'fixed_point_tensors.npz',k=points,**arrays)
        self.m['signal_detected']=any(r['nonzero_signal'] for r in signals);self.flush()
        if not self.m['signal_detected']:
            self.m['status']='INCONCLUSIVE_SIGNAL';raise ScientificStop('No nonzero Hall signal in the frozen U1/U2 sample bank')
    def grid_phase(self,optional=False):
        cfg=self.config['physical_parameters'];cache_path=ROOT/self.plan['T001_cache'];stats=[]
        with np.load(cache_path,allow_pickle=False) as cached:
            cases=[(name,n,mu,.18) for name in ('U1','U2','UI') for n in (12,20) for mu in cfg['calibration'][name]]
            if optional:cases=[('U1',12,-2.9,.28)]
            for name,n,mu,gamma in cases:
                self.event('GRID_CALIBRATION_STARTED',model=name,N=n,mu=mu,gamma=gamma,previously_exposed=True)
                model=self.models[name];k=momentum_grid(n);key=f'{name}_N{n}_mu{mu}_g{gamma}'
                self.check('cached_grid_matches',np.array_equal(k,cached[f'k_N{n}']),case=key)
                cached_y=cached[key];raw=collect_tensor(model,k,mu,gamma,cached_yxx=cached_y)
                self.check('cached_yxx_exact_reuse',np.array_equal(raw[...,1,0,0],cached_y),case=key)
                self.m['cached_yxx_reused'].append(key)
                gap=np.diff(np.linalg.eigvalsh(model.hamiltonian(k,{})),axis=-1)[...,0]
                self.check('grid_gap',np.all(gap>1.),case=key,minimum=float(gap.min()))
                ctx={'model':name,'N':n,'mu':mu,'gamma':gamma};p=self.projection_checks(raw,ctx)
                np.savez_compressed(WORK/(key+'_tensors.npz'),k=k,raw=raw,ohmic=p.ohmic,hall=p.hall)
                for tensor,values in [('raw',raw),('ohmic',p.ohmic),('hall',p.hall)]:
                    for abc in itertools.product(range(2),repeat=3):
                        v=values[(...,)+abc]
                        row={**ctx,'tensor':tensor,'component':label(abc),'pointwise_RMS':float(np.sqrt(np.mean(v*v))),
                             'minimum':float(v.min()),'maximum':float(v.max()),'BZ_mean':float(v.mean()),'minimum_gap':float(gap.min())}
                        self.row('full_tensor_components',row);stats.append(row)
                        if name=='UI':
                            scale=float(np.max(np.abs(raw)));threshold=max(1e-11,1e-10*scale);error=abs(float(v.mean()));passed=error<=threshold
                            self.row('inversion_null',{**ctx,'tensor':tensor,'component':label(abc),'BZ_mean':float(v.mean()),
                                'absolute_residual':error,'reference_raw_pointwise_scale':scale,'normalized_residual':error/max(scale,1e-11),
                                'threshold':threshold,'passed':passed});self.check('inversion_null',passed,**ctx,tensor=tensor,component=label(abc),absolute_error=error)
        if not optional:
            for name in ('U1','U2','UI'):
                for mu in cfg['calibration'][name]:
                    for tensor in ('raw','ohmic','hall'):
                        for abc in itertools.product(range(2),repeat=3):
                            a,b=[next(r for r in stats if r['model']==name and r['mu']==mu and r['tensor']==tensor and r['component']==label(abc) and r['N']==n) for n in (12,20)]
                            self.row('grid_sensitivity',{'model':name,'mu':mu,'gamma':.18,'tensor':tensor,'component':label(abc),
                                'N_first':12,'N_second':20,'mean_first':a['BZ_mean'],'mean_second':b['BZ_mean'],
                                'absolute_mean_change':abs(b['BZ_mean']-a['BZ_mean']),'convergence_claimed':False})
        self.m['grid_conditions_completed']=self.m.get('grid_conditions_completed',0)+len(cases);self.flush()
    def run(self,stage):
        stages=('prepare','controls','primary','optional')
        if stage not in stages or self.m['completed_stages']!=list(stages[:stages.index(stage)]):raise PermissionError('Wrong or already completed stage')
        self.event('STAGE_STARTED',stage=stage)
        try:
            if stage=='prepare':self.prepare()
            else:
                self.freeze=require_frozen_record(WORK/'T002_DESIGN_FREEZE.json')
                if self.freeze['source_manifest']!=read(WORK/'source_manifest.json'):raise PermissionError('Freeze/source manifest mismatch')
                if stage=='controls':self.controls_phase()
                else:self.grid_phase(optional=stage=='optional')
            self.m['completed_stages'].append(stage)
            if stage=='optional':self.m['status']='READY_FOR_REVIEW'
            self.event('STAGE_COMPLETED',stage=stage);self.flush();print(json.dumps({'stage':stage,'status':self.m['status'],'checks':len(self.m['checks'])}));return 0
        except Exception as exc:
            if self.m['status']!='INCONCLUSIVE_SIGNAL':self.m['status']='FAILED'
            self.m.update(failed_stage=stage,error=repr(exc),scientific_stop=isinstance(exc,ScientificStop));self.flush()
            write(WORK/'STOP.json',{'task_id':TASK,'stage':stage,'status':self.m['status'],'scientific_stop':isinstance(exc,ScientificStop),'error':repr(exc)})
            traceback.print_exc();return 1


if __name__=='__main__':raise SystemExit(HallTask().run(sys.argv[1]))
