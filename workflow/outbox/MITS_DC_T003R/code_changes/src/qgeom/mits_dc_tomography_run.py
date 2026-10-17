"""Frozen T003R local-jet experiment and gated global verification."""
import csv
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import traceback
import numpy as np
from . import kubo,geometry,mits_dc_model
from .dc_features import band_geometry
from .physics import periodic_grid
from .quadrature import EnergyQuadrature
from .tomography import coefficient_tomography
from .coefficient_table import SmoothCoefficientTableModel,coefficient_errors

ROOT=Path(__file__).resolve().parents[2]
TASK='MITS_DC_T003R'; WORK=ROOT/'workflow/work'/TASK
SOURCE_FILES=['src/qgeom/'+n+'.py' for n in ('__init__','tomography','coefficient_table','mits_dc_tomography_run',
    'spline_basis','geometry','dc_features','kubo','spectral','quadrature','mits_dc_model','q1_geometry','physics','q1_discovery_model')]
SOURCE_FILES+=['tests/test_mits_dc_tomography.py','scripts/run_task.py','scripts/run_support.py',
    'scripts/prepare_mits_dc_tomography.py','configs/MITS_DC_T003R.json','workflow/inbox/MITS_DC_T003R.md']

def read(path): return json.loads(path.read_text(encoding='utf-8'))
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def write(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8'); os.replace(tmp,path)
def table(path,rows,fields=None):
    if fields is None: fields=list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields); writer.writeheader()
        for row in rows:
            writer.writerow({k:json.dumps(v) if isinstance(v,(list,dict)) else v for k,v in row.items()})

class ScientificStop(RuntimeError): pass

def local_jets(points,templates):
    """Gap-scaled off-diagonal jets condition measurements, not learner inputs."""
    coords=np.asarray(points); template=np.asarray(templates)
    h=np.zeros((len(coords),len(template),2,2),complex); v=np.zeros_like(h)
    h[...,0,0]=coords[:,0,None]; h[...,1,1]=coords[:,1,None]
    v[...,0,0]=template[:,0]; v[...,1,1]=template[:,1]
    v[...,0,1]=(coords[:,0]-coords[:,1])[:,None]*(template[:,2]+1j*template[:,3])
    v[...,1,0]=v[...,0,1].conj()
    return h,v

def local_structures(h,v):
    e,u=np.linalg.eigh(h)
    dp=geometry.spectral_projector_derivative(e,u,v,0)
    metric=geometry.quantum_metric_from_projector_derivatives(dp,dp)
    return np.stack((v[...,0,0].real**2,v[...,1,1].real**2,metric),axis=-1)

def require_global_freeze(path):
    if not Path(path).is_file():
        raise PermissionError('Global response/features require passed COEFFICIENT_FUNCTION_FREEZE.json')

class Experiment:
    def __init__(self,output,stage):
        self.output=Path(output); self.stage=stage
        self.plan=read(WORK/'prepared_plan.json'); self.cfg=self.plan['config']
        self.split=read(WORK/'SPECTRAL_SPLIT_FREEZE.json')
        self.m=read(WORK/'scientific_state.json') if (WORK/'scientific_state.json').exists() else dict(
            task_id=TASK,completed_stages=[],checks=[],required_failures=[],events=[],tomography_checks=[],
            fit_path=[],validation=[],spectral_test=[],response_errors=[],blocks={},
            raw_local_label_rows=0,raw_global_label_blocks=0,reused_global_blocks=0,
            source_answer_used=False,source_blind_claim=False,status='RUNNING')

    def flush(self):
        write(WORK/'scientific_state.json',self.m); write(self.output/'metrics.json',self.m)

    def event(self,event,**extra):
        value=dict(utc=datetime.now(timezone.utc).isoformat(),event=event,stage=self.stage,**extra)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as stream:
            stream.write(json.dumps(value)+'\n'); stream.flush(); os.fsync(stream.fileno())
        self.m['events'].append(value); print(event,extra,flush=True)

    def check(self,name,passed,**details):
        record=dict(stage=self.stage,name=name,passed=bool(passed),**details)
        self.m['checks'].append(record)
        if not passed:
            self.m['required_failures'].append(record)
            raise ScientificStop('Required check failed: '+name)

    def integrity(self):
        assert os.environ['QGEOM_TASK_ID']==TASK and os.environ['QGEOM_ACCOUNTED_RUN']
        assert self.stage not in self.m['completed_stages'],'Reuse valid completed stage'
        assert not (WORK/'STOP.json').exists(),'Prior stop requires review'
        assert sha(ROOT/f'configs/{TASK}.json')==self.plan['config_sha256']
        assert sha(WORK/'SPECTRAL_SPLIT_FREEZE.json')==self.plan['split_sha256']
        for name,digest in self.plan['protected_sha256'].items(): assert sha(ROOT/name)==digest,name
        sources={name:sha(ROOT/name) for name in SOURCE_FILES}
        if (WORK/'source_manifest.json').exists():
            assert sources==read(WORK/'source_manifest.json'),'Source changed after execution freeze'
        else:
            write(WORK/'source_manifest.json',sources)
            for name in SOURCE_FILES:
                dst=WORK/'executed_source'/name; dst.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(ROOT/name,dst)
            self.event('SOURCE_AND_SPLIT_FROZEN',source_sha256=sha(WORK/'source_manifest.json'),split_sha256=self.plan['split_sha256'])
        for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_THREAD_LIMIT'):
            assert os.environ[name]=='2'
        if (WORK/'SPECTRAL_SELECTION_LOCK.json').exists():
            lock=read(WORK/'SPECTRAL_SELECTION_LOCK.json')
            assert sha(WORK/'candidate_model.json')==lock['model_sha256']
        if (WORK/'COEFFICIENT_FUNCTION_FREEZE.json').exists():
            assert sha(WORK/'COEFFICIENT_FUNCTION_FREEZE.json')==self.m['coefficient_freeze_sha256']

    def new_model(self):
        cfg=self.cfg
        return SmoothCoefficientTableModel(cfg['spectral_coordinates'],cfg['coefficient_names'],
            [cfg['spectral_filter'][n] for n in cfg['spectral_coordinates']],
            energy_scale=cfg['spline']['warp_scale'],degree=cfg['spline']['degree'],n_basis=cfg['spline']['n_basis'])

    def preflight(self):
        points=self.split['points']
        self.check('split_has_all_roles',set(p['split'] for p in points)=={'train','validation','spectral_final'})
        self.check('no_existing_tomography',not (WORK/'tomography_train_validation.npz').exists())
        self.check('prior_M7_M8_unexposed',not read(ROOT/'workflow/state.json')['branches']['MITS_DC']['final_response_feature_exposure'])
        self.m['point_counts']=self.split['counts']
        table(WORK/'tomography_points.csv',points)
        table(WORK/'coefficient_spectral_test.csv',[],['coefficient','relative_l2','absolute_rms','target_norm','epsilon_C','near_zero'])
        self.event('PREFLIGHT_PASSED',counts=self.split['counts'],reusable_M4_blocks=5)

    def measure(self,roles,name):
        points=[p for p in self.split['points'] if p['split'] in roles]
        coords=np.array([[p['xi_plus'],p['xi_minus']] for p in points])
        h,v=local_jets(coords,self.cfg['jet_templates'])
        g=local_structures(h,v)
        # Conditioning is checked before any Kubo labels are evaluated.
        singular=np.linalg.svd(g,compute_uv=False)
        conditions=singular[:,0]/singular[:,-1]
        self.m[name+'_design']=dict(condition_min=float(conditions.min()),condition_max=float(conditions.max()))
        self.check('jet_design_condition',bool(np.all(conditions<=30)),maximum=float(conditions.max()),limit=30)
        self.event('LOCAL_LABEL_EVALUATION_START',roles=list(roles),points=len(points),jets=len(v[0]))
        nodes,weights=EnergyQuadrature(160).nodes_weights()
        labels,qa=kubo.symmetric_dc_integrand(h,v,nodes,weights,.15,0.,.18)
        self.m['raw_local_label_rows']+=int(labels.size); self.m[name+'_label_qa']=qa
        result=coefficient_tomography(g,labels.real,self.cfg['jet_subsets'],self.cfg['tomography_near_zero_norm'])
        path=WORK/(name+'.npz'); assert not path.exists(),'No repeated tomography'
        np.savez_compressed(path,point_ids=[p['point_id'] for p in points],spectral=coords,
            structures=g,labels=labels,coefficients=result['coefficients'],subset_coefficients=result['subset_coefficients'])
        self.m[name+'_sha256']=sha(path)
        for point,record in zip(points,result['checks']):
            record.update(point_id=point['point_id'],split=point['split'])
        self.m['tomography_checks']+=result['checks']
        table(WORK/'tomography_checks.csv',self.m['tomography_checks'])
        self.flush()
        self.check('raw_label_imaginary',qa['label_imaginary_max']<=1e-10,value=qa['label_imaginary_max'],limit=1e-10)
        self.check('raw_label_nonnegative',qa['label_minimum']>=-1e-11,value=qa['label_minimum'],lower=-1e-11)
        for record in result['checks']:
            point_id=record['point_id']
            self.check('tomography_rank',record['rank']==3,point_id=point_id,rank=record['rank'])
            self.check('tomography_condition',record['condition'] is not None and record['condition']<=30,
                       point_id=point_id,value=record['condition'],limit=30)
            rec_error=record['reconstruction_absolute_rms'] if record['label_norm']<1e-12 else record['reconstruction_relative_l2']
            self.check('tomography_reconstruction',rec_error<=1e-10,point_id=point_id,value=rec_error,limit=1e-10)
            self.check('independent_subset_ranks',record['subset_ranks']==[3,3],point_id=point_id)
            sub_error=record['subset_absolute_discrepancy'] if record['subset_metric']=='absolute' else record['subset_relative_discrepancy']
            self.check('independent_subset_coefficients',sub_error<=1e-8,point_id=point_id,value=sub_error,limit=1e-8)
        return points,result['coefficients']

    def tomography(self):
        self.measure(('train','validation'),'tomography_train_validation')

    def table_data(self):
        path=WORK/'tomography_train_validation.npz'
        assert sha(path)==self.m['tomography_train_validation_sha256']
        with np.load(path,allow_pickle=False) as data:
            spectra=data['spectral']; values=data['coefficients']; ids=data['point_ids']
        roles={p['point_id']:p['split'] for p in self.split['points']}
        result={}
        for role in ('train','validation'):
            mask=np.array([roles[int(i)]==role for i in ids])
            result[role]=dict(spectral={n:spectra[mask,j] for j,n in enumerate(self.cfg['spectral_coordinates'])},coefficients=values[mask])
        return result

    def fit(self):
        data=self.table_data(); model=self.new_model()
        result=model.fit(data['train']['spectral'],data['train']['coefficients'],data['validation'],self.cfg['spline']['lambda_s'])
        self.m['fit_path']=result['path']; self.m['validation']=result['selected']
        self.m['train_rms']=model.train_rms.tolist(); self.m['epsilon_C']=model.epsilon.tolist()
        model.save(WORK/'candidate_model.json')
        np.savez_compressed(WORK/'all_candidate_coefficients.npz',theta=result['candidates'],lambda_s=self.cfg['spline']['lambda_s'])
        table(WORK/'coefficient_fit_path.csv',result['path']); table(WORK/'coefficient_validation.csv',result['selected'])
        # A fixed, label-free diagnostic sample of the selected candidate, even if it fails.
        domains=self.cfg['surface_samples']['domain']; shape=self.cfg['surface_samples']['shape']
        plus,minus=np.meshgrid(np.linspace(*domains[0],shape[0]),np.linspace(*domains[1],shape[1]),indexing='ij')
        sampled=model.predict(dict(xi_plus=plus.ravel(),xi_minus=minus.ravel()))
        sample_rows=[dict(xi_plus=float(p),xi_minus=float(m),physical_domain=bool(p-m>1),
            **{n:float(c[j]) for j,n in enumerate(self.cfg['coefficient_names'])}) for p,m,c in zip(plus.ravel(),minus.ravel(),sampled)]
        table(WORK/'coefficient_surface_samples.csv',sample_rows)
        write(WORK/'surface_sample_metadata.json',dict(status='VALIDATION_SELECTED_CANDIDATE_NOT_ACCEPTED',
            labels_computed=False,specification=self.cfg['surface_samples'],model_sha256=sha(WORK/'candidate_model.json')))
        self.flush()
        # Preserve every coefficient's result before applying the aggregate stop.
        checks=[]
        for record in result['selected']:
            good=record['absolute_rms']<1e-6 if record['near_zero'] else record['relative_l2']<.01
            checks.append(dict(coefficient=record['coefficient'],passed=bool(good),relative_l2=record['relative_l2'],
                               absolute_rms=record['absolute_rms'],near_zero=record['near_zero']))
        self.m['coefficient_validation_gates']=checks
        self.check('spline_kkt',all(r['kkt_normalized']<1e-10 for r in result['path']),
                   maximum=max(r['kkt_normalized'] for r in result['path']),limit=1e-10)
        self.check('coefficient_validation',all(c['passed'] for c in checks),coefficients=checks,relative_limit=.01)
        lock=dict(task_id=TASK,utc=datetime.now(timezone.utc).isoformat(),model_sha256=sha(WORK/'candidate_model.json'),
            validation=result['selected'],split_sha256=self.plan['split_sha256'],spectral_final_used=False)
        write(WORK/'SPECTRAL_SELECTION_LOCK.json',lock)
        self.event('SPECTRAL_SELECTION_LOCKED',model_sha256=lock['model_sha256'])

    def spectral_test(self):
        assert (WORK/'SPECTRAL_SELECTION_LOCK.json').exists()
        self.event('SPECTRAL_FINAL_EXPOSURE_START',selection_sha256=sha(WORK/'SPECTRAL_SELECTION_LOCK.json'))
        points,values=self.measure(('spectral_final',),'tomography_spectral_final')
        model=SmoothCoefficientTableModel.load(WORK/'candidate_model.json')
        spectral={n:np.array([p[n] for p in points]) for n in self.cfg['spectral_coordinates']}
        pred=model.predict(spectral); errors=coefficient_errors(pred,values,model.epsilon)
        for name,record in zip(self.cfg['coefficient_names'],errors): record['coefficient']=name
        self.m['spectral_test']=errors; table(WORK/'coefficient_spectral_test.csv',errors)
        np.savez_compressed(WORK/'spectral_test_predictions.npz',prediction=pred,target=values)
        self.flush()
        self.check('coefficient_spectral_final',all(r['relative_l2']<.02 for r in errors),coefficients=errors,limit=.02)
        freeze=dict(task_id=TASK,utc=datetime.now(timezone.utc).isoformat(),model_sha256=sha(WORK/'candidate_model.json'),
            source_sha256=sha(WORK/'source_manifest.json'),split_sha256=self.plan['split_sha256'],
            config_sha256=self.plan['config_sha256'],validation=self.m['validation'],spectral_final=errors,
            selection_lock_sha256=sha(WORK/'SPECTRAL_SELECTION_LOCK.json'),global_tests_used=False)
        write(WORK/'COEFFICIENT_FUNCTION_FREEZE.json',freeze)
        self.m['coefficient_freeze_sha256']=sha(WORK/'COEFFICIENT_FUNCTION_FREEZE.json')
        meta=read(WORK/'surface_sample_metadata.json'); meta['status']='COEFFICIENT_FUNCTION_FROZEN'; write(WORK/'surface_sample_metadata.json',meta)
        self.event('COEFFICIENT_FUNCTION_FROZEN',sha256=self.m['coefficient_freeze_sha256'])

    def global_model(self,mid):
        require_global_freeze(WORK/'COEFFICIENT_FUNCTION_FREEZE.json')
        model=SmoothCoefficientTableModel.load(WORK/'candidate_model.json')
        if mid=='M4':
            rec=self.plan['reused_M4_geometry']; assert sha(ROOT/rec['path'])==rec['sha256']
            with np.load(ROOT/rec['path'],allow_pickle=False) as data:
                energies=data['energies']; structures=np.column_stack([data[n].ravel() for n in self.cfg['structures']])
            self.event('EXPOSED_DIAGNOSTIC_REUSE_START',model=mid)
        else:
            assert mid in ('M7','M8')
            self.event('FINAL_TEST_EXPOSURE_START',model=mid,freeze_sha256=self.m['coefficient_freeze_sha256'])
            self.flush()
            x,y=periodic_grid(64); params=next(p for p in self.cfg['models'] if p['id']==mid)
            matrices=mits_dc_model.matrices(x,y,params)
            bands=band_geometry(matrices['H'],matrices['vx'],matrices['vy'],metric_backend='spectral_projector')
            energies=bands['energies']; structures=np.column_stack([bands['structures'][n].ravel() for n in self.cfg['structures']])
            self.check('global_gap',bool(np.all(bands['gap']>1)),model=mid,minimum=float(bands['gap'].min()))
        nodes,weights=EnergyQuadrature(160).nodes_weights()
        for mu in self.cfg['mus']:
            key=f'{mid}_G0.18_U{float(mu)}'
            spectral=dict(xi_plus=(energies[...,1]-mu).ravel(),xi_minus=(energies[...,0]-mu).ravel())
            prediction=np.sum(model.predict(spectral)*structures,axis=1)
            if mid=='M4':
                parent=next(r for r in self.plan['reused_M4_blocks'] if r['mu']==mu)
                assert sha(ROOT/parent['path'])==parent['sha256']
                with np.load(ROOT/parent['path'],allow_pickle=False) as data: target=data['target']
                qa=parent['qa']; self.m['reused_global_blocks']+=1
            else:
                target,qa=kubo.symmetric_dc_integrand(matrices['H'],matrices['vx'],nodes,weights,.15,mu,.18)
                target=target.real.ravel(); self.m['raw_global_label_blocks']+=1
            delta=prediction-target
            record=dict(model=mid,mu=mu,role='exposed_diagnostic' if mid=='M4' else 'final_test',
                relative_l2=float(np.linalg.norm(delta)/np.linalg.norm(target)),absolute_rms=float(np.sqrt(np.mean(delta**2))))
            self.m['response_errors'].append(record)
            path=WORK/(key+'.npz'); assert not path.exists()
            np.savez_compressed(path,**spectral,structures=structures,target=target,prediction=prediction)
            self.m['blocks'][key]=dict(sha256=sha(path),qa=qa,reused=mid=='M4')
            table(WORK/'global_response_errors.csv',self.m['response_errors']); self.flush()
            self.check('global_label_quality',qa['label_imaginary_max']<=1e-10 and qa['label_minimum']>=-1e-11,block=key,qa=qa)
            if mid!='M4': self.check('final_block_error',record['relative_l2']<.01,block=key,value=record['relative_l2'],limit=.01)
        if mid=='M8':
            errors=[r['relative_l2'] for r in self.m['response_errors'] if r['role']=='final_test']
            rms=float(np.sqrt(np.mean(np.array(errors)**2)))
            self.m['final_summary']=dict(blocks=len(errors),equal_block_rms=rms,worst_block=max(errors))
            self.check('final_equal_block_rms',len(errors)==10 and rms<.005,value=rms,limit=.005)
            self.m['status']='READY_FOR_REVIEW'; self.m['complete']=True

    def diagnostics(self): self.global_model('M4')
    def test_m7(self): self.global_model('M7')
    def test_m8(self): self.global_model('M8')

    def run(self):
        try:
            self.integrity(); getattr(self,self.stage)(); self.m['completed_stages'].append(self.stage)
        except Exception as exc:
            self.m['stop_reason']=str(exc); self.m['traceback']=traceback.format_exc()
            self.m['status']='BLOCKED' if isinstance(exc,PermissionError) else 'FAILED'
            write(WORK/'STOP.json',dict(status=self.m['status'],reason=str(exc),traceback=self.m['traceback']))
            print(self.m['traceback'],flush=True)
        self.flush(); return self.m
