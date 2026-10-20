"""Independent coefficient-table searches and fail-closed prospective gates.

Microscopic/geometry/final-model imports occur only inside the post-freeze
evaluation function. No exposed labels are regenerated.
"""
import csv
from datetime import datetime,timezone
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys
import traceback
import unittest
import numpy as np
from qgeom.discovery.symbolic import SymbolicCandidate,SymbolicExpressionSearch
from qgeom.discovery.rational_reconstruction import degree_schedule
from qgeom.validation.freeze import freeze_record,require_frozen_record
from qgeom.validation.response_gates import coefficient_response_metrics,grouped_response_metrics
from qgeom.validation.symbolic_validation import pareto_frontier,coefficient_metrics

ROOT=Path(__file__).resolve().parents[4]
WORK=ROOT/'workflow/work/OPTICAL_SYMBOLIC_T001'
DISCOVERY='OPTICAL_SYMBOLIC_T001_DISCOVERY_FREEZE.json'


def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def clean(x):
    if isinstance(x,np.ndarray):return clean(x.tolist())
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,float) and not np.isfinite(x):return None
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    return x
def write(p,x):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(clean(x),indent=2,allow_nan=False)+'\n',encoding='utf-8')
def csv_rows(p,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with Path(p).open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader()
        for r in rows:writer.writerow({k:json.dumps(clean(v)) if isinstance(v,(dict,list,tuple)) else v for k,v in clean(r).items()})
def now():return datetime.now(timezone.utc).isoformat()


def stage_access(role,work=WORK):
    work=Path(work)
    if (work/'STOP.json').exists():raise PermissionError('Task stopped; no further evaluation')
    if role in ('train','development'):return None
    if role not in ('spectral_final','fresh_jet','periodic_final'):raise PermissionError('Unknown input role')
    frozen=require_frozen_record(work/DISCOVERY)
    if frozen.get('task_id')!='OPTICAL_SYMBOLIC_T001' or frozen.get('both_passed') is not True or set(frozen.get('candidates',{}))!={'C_L','C_H'}:
        raise PermissionError('Both independent candidates must pass before any reserved access')
    for spec in frozen['candidates'].values():
        if spec.get('status')!='symbolic_candidate' or spec.get('metrics',{}).get('accepted') is not True:
            raise PermissionError('Failed candidate cannot open reserved data')
    if role in ('fresh_jet','periodic_final'):
        if require_frozen_record(work/'SPECTRAL_PASS.json').get('passed') is not True:raise PermissionError('Spectral gate failed')
    if role=='periodic_final':
        if require_frozen_record(work/'FRESH_JET_PASS.json').get('passed') is not True:raise PermissionError('Fresh-jet gate failed')
    return frozen


class ExposedLoader:
    def __init__(self,cfg,root=ROOT,audit=None):self.cfg=cfg;self.root=Path(root).resolve();self.audit=audit
    def load(self,role):
        if role not in ('train','development'):raise PermissionError('Only exposed tables are loader inputs')
        entry=self.cfg['datasets'][role];p=(self.root/entry['path']).resolve()
        if not p.is_relative_to(self.root) or sha(p)!=entry['sha256']:raise PermissionError('Input hash/path mismatch')
        if self.audit:self.audit('EXPOSED_INPUT_OPEN',role=role,path=entry['path'],sha256=entry['sha256'])
        with np.load(p,allow_pickle=False) as f:
            return {n:f[n] for n in ('Delta','omega','coefficients_0','coefficients_1','structures','labels_0','labels_1')}


class SymbolicTask:
    def __init__(self):
        if os.environ.get('QGEOM_TASK_ID')!='OPTICAL_SYMBOLIC_T001' or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
            raise PermissionError('Use the bounded accounted symbolic runner')
        self.cfg=read(ROOT/'configs/OPTICAL_SYMBOLIC_T001.json');self.plan=read(WORK/'symbolic_search_config.json')
        self.m=read(WORK/'metrics.json') if (WORK/'metrics.json').exists() else {'task_id':'OPTICAL_SYMBOLIC_T001','version':'1.0',
            'status':'IMPLEMENTING','completed_stages':[],'events':[],'searches':{},'reserved_exposure':[],
            'source_answer_compared':False,'new_exposed_label_evaluations':0,'checks':[]}
        for p,h in read(WORK/'source_manifest.json').items():
            if sha(ROOT/p)!=h:raise PermissionError('Executed source/config changed: '+p)
        self.loader=ExposedLoader(self.cfg,audit=self.event)
    def flush(self):write(WORK/'metrics.json',self.m)
    def event(self,event,**details):
        row={'event':event,'utc':now(),**details};self.m['events'].append(row)
        with (WORK/'events.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(clean(row))+'\n');f.flush();os.fsync(f.fileno())
        self.flush()
    def inputs(self):
        stage_access('train');stage_access('development')
        activity=require_frozen_record(ROOT/self.plan['activity']['path'])
        if sha(ROOT/self.plan['activity']['path'])!=self.plan['activity']['sha256']:raise PermissionError('TRAIN activity changed')
        return self.loader.load('train'),self.loader.load('development'),activity
    def prepare(self):
        freeze_record(WORK/'SEARCH_DESIGN_FREEZE.json',{'config':self.cfg,'plan':self.plan,'source_manifest':read(WORK/'source_manifest.json'),'utc':now()})
        train,dev,activity=self.inputs()
        for role,data,n in [('train',train,736),('development',dev,128)]:
            shapes={'Delta':(n,),'omega':(n,),'coefficients_0':(n,6),'coefficients_1':(n,6),'structures':(n,16,6),'labels_0':(n,16),'labels_1':(n,16)}
            for name,array in data.items():
                if array.dtype!=np.float64 or array.shape!=shapes[name] or not np.isfinite(array).all():raise ValueError('Input shape/type/finiteness failed')
        for target,col in [('real_absorptive_xx',0),('imag_absorptive_xy',3)]:
            if [r['active'] for r in activity['activities'][target]]!=[i==col for i in range(6)]:raise ValueError('Frozen structural activity mismatch')
        suite=unittest.defaultTestLoader.discover(str(ROOT/'tests'),pattern='test_symbolic_*.py')
        result=unittest.TextTestRunner(verbosity=2).run(suite)
        self.m['generic_tests']={'run':result.testsRun,'failures':len(result.failures),'errors':len(result.errors)};self.flush()
        if not result.wasSuccessful():raise RuntimeError('Synthetic/contract tests failed')

    def search(self,name,method):
        require_frozen_record(WORK/'SEARCH_DESIGN_FREEZE.json')
        train,dev,activity=self.inputs();spec=self.cfg['coefficients'][name];col=spec['column'];arr=spec['array'];label=spec['label_array']
        target='real_absorptive_xx' if name=='C_L' else 'imag_absorptive_xy';floor=activity['response_floors'][target]
        groups={role:[f'{role}_{i:04d}' for i in range(len(d['Delta']))] for role,d in [('train',train),('development',dev)]}
        # Cached labels and all six structural columns; inactive coefficients are exactly the frozen numerical-zero baseline.
        def response(tp,dp,detailed=False):
            summaries={};all_finite=True;maxima=[]
            for role,d,p in [('train',train,tp),('development',dev,dp)]:
                c=np.zeros((len(p),6));c[:,col]=p;prediction=np.einsum('nmc,nc->nm',d['structures'],c)
                norms=np.linalg.norm(d[label],axis=1);errors=np.linalg.norm(prediction-d[label],axis=1)
                scores=errors/np.where(norms<floor,floor,norms);finite=bool(np.isfinite(scores).all())
                maximum=float(scores.max()) if finite else None;all_finite &= finite
                summaries[role]={'maximum':maximum,'equal_block_RMS':float(np.sqrt(np.mean(scores*scores))) if finite else None}
                if maximum is not None:maxima.append(maximum)
                if detailed:
                    metric=coefficient_response_metrics(d[label],d['structures'],c,groups[role],floor,1e-6)
                    # The ticket uses <=; preserve norms and fallback while honoring that exact comparison.
                    for row in metric['groups']:row['passed']=bool(row['finite'] and row['gate_score']<=1e-6)
                    summaries[role]['groups']=metric['groups'];summaries[role]['residuals']=prediction-d[label]
            return {'finite':all_finite,'maximum':summaries['development']['maximum'],
                    'train_maximum':summaries['train']['maximum'],'roles':summaries}
        learner=SymbolicExpressionSearch(tree_max_ops=4,beam_width=96,max_unique=12000,
            domain_bounds=self.cfg['raw_coordinate_domain'],numerical_noise_relative=self.plan['training_uncertainty_relative'])
        prefix=name.replace('_','');folder=WORK/(prefix+'_'+method);folder.mkdir(exist_ok=False)
        def progress(search):
            # Every completed polynomial pair survives interruption; no silent reruns.
            if method=='rational':write(folder/'partial_diagnostics.json',search.diagnostics)
        winner=learner.fit(raw_coordinates={k:train[k] for k in self.cfg['raw_inputs']},coefficient_values=train[arr][:,col],
            development_coordinates={k:dev[k] for k in self.cfg['raw_inputs']},development_values=dev[arr][:,col],
            name=name,response_evaluator=response,method=method,progress=progress)
        with gzip.open(folder/'all_candidates.json.gz','wt',encoding='utf-8') as f:json.dump(clean(learner.diagnostics),f,allow_nan=False)
        csv_rows(folder/'frontier.csv',learner.frontier)
        if method=='rational':csv_rows(WORK/f'rational_degree_path_{prefix}.csv',learner.diagnostics)
        detail_ids={r['id'] for r in learner.frontier}|{r['id'] for r in learner.diagnostics if r.get('accepted')}
        if method=='rational':detail_ids |= set(learner.candidates)
        details=[];arrays={};models={}
        for identity in sorted(detail_ids):
            candidate=learner.candidates[identity];models[identity]=candidate.to_spec()
            tp=candidate.expression_ast.evaluate({k:train[k] for k in self.cfg['raw_inputs']});dp=candidate.expression_ast.evaluate({k:dev[k] for k in self.cfg['raw_inputs']})
            detail=response(tp,dp,True)
            for role,v in detail['roles'].items():
                arrays[identity+'_'+role]=v.pop('residuals')
                for row in v['groups']:details.append({'candidate_id':identity,'role':role,**row})
        write(folder/'candidate_specs.json',models);csv_rows(folder/'complete_response_errors.csv',details)
        np.savez_compressed(folder/'all_16_jet_residuals.npz',**arrays)
        selected=winner.to_spec() if winner else None
        write(folder/'selected.json',selected)
        summary={'target':name,'method':method,'candidate_count':len(learner.diagnostics),
                 'accepted_count':sum(bool(r.get('accepted')) for r in learner.diagnostics),'tree_counts':learner.tree_counts,
                 'frontier':learner.frontier,'selected':selected,'completed_degree_pairs':len(degree_schedule()) if method=='rational' else 0}
        self.m['searches'][prefix+'_'+method]=summary;self.flush()
        print(json.dumps({'target':name,'method':method,'candidates':summary['candidate_count'],'accepted':summary['accepted_count'],
                          'selected_expression':winner.expression_text if winner else None}),flush=True)

    def select(self):
        expected={'CL_trees','CH_trees','CL_rational','CH_rational'}
        if set(self.m['searches'])!=expected:raise PermissionError('Incomplete prescribed search')
        winners={}
        for name in ('C_L','C_H'):
            prefix=name.replace('_','');rows=[];specs={}
            for method in ('trees','rational'):
                folder=WORK/(prefix+'_'+method)
                with gzip.open(folder/'all_candidates.json.gz','rt',encoding='utf-8') as f:rows.extend(json.load(f))
                specs.update(read(folder/'candidate_specs.json'))
            frontier=pareto_frontier(rows);csv_rows(WORK/f'expression_frontier_{prefix}.csv',frontier)
            eligible=[r for r in rows if r.get('accepted')]
            if eligible:
                choice=min(eligible,key=lambda r:(r['operation_count'],r['fitted_constant_count'],r['development_relative_l2'],r['id']))
                candidate=SymbolicCandidate.from_spec(specs[choice['id']]);candidate.metrics=choice
                winners[name]=candidate.to_spec();write(WORK/f'candidate_{prefix}.json',candidate.to_spec())
                (WORK/f'candidate_{prefix}.tex').write_text(candidate.latex+'\n',encoding='utf-8')
        self.m['identified_targets']=list(winners)
        if len(winners)!=2:
            self.m['status']='FAILED_NOT_IDENTIFIED';self.m['scientific_stop']=True
            write(WORK/'STOP.json',{'task_id':'OPTICAL_SYMBOLIC_T001','status':'FAILED_NOT_IDENTIFIED','utc':now(),
                'reason':'Both independent expressions did not pass all fixed exposed gates','identified_targets':list(winners)})
            self.flush();print('FAILED_NOT_IDENTIFIED: reserved stages remain sealed');return
        frozen=freeze_record(WORK/DISCOVERY,{'task_id':'OPTICAL_SYMBOLIC_T001','utc':now(),'both_passed':True,'candidates':winners,
            'config':self.cfg,'plan':self.plan,'source_manifest':read(WORK/'source_manifest.json'),'versions':read(WORK/'versions.json'),
            'budget_before_freeze_command':read(ROOT/'workflow/state.json')['cumulative_numerical_subprocess_seconds'],
            'scope':'fixed eta=0.12, symbolic candidates, no analytical proof',
            'complexity_claim':'minimum among all evaluated candidates; bounded tree beam is not an exhaustive global minimality proof'})
        self.event('DISCOVERY_FROZEN',sha256=sha(WORK/DISCOVERY),payload_sha256=frozen['sha256'])
        self.m['status']='FROZEN_FOR_PROSPECTIVE_TESTS';self.flush()

    def run(self,stage):
        if (WORK/'STOP.json').exists():raise PermissionError('Preserve STOP; task closed')
        if stage in self.m['completed_stages']:raise PermissionError('Reuse completed stage')
        self.event('STAGE_STARTED',stage=stage)
        if stage=='prepare':self.prepare()
        elif stage.startswith('trees_') or stage.startswith('rational_'):
            if 'prepare' not in self.m['completed_stages']:raise PermissionError('Preparation required')
            method,target=stage.split('_');self.search('C_'+target,method)
        elif stage=='select':self.select()
        else:self.prospective(stage)
        self.m['completed_stages'].append(stage);self.event('STAGE_COMPLETED',stage=stage);self.flush()

    def prospective(self,stage):
        # Implemented below; stage_access must precede all reserved source/data imports.
        stage_access(stage)
        from .symbolic_prospective import evaluate_stage
        evaluate_stage(self,stage)


def main():
    task=SymbolicTask()
    try:task.run(sys.argv[1]);return 0
    except Exception as exc:
        traceback.print_exc();task.m['implementation_error']=repr(exc);task.flush();return 1


if __name__=='__main__':raise SystemExit(main())
