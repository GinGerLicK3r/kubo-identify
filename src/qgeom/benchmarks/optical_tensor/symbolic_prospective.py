"""Conditional evaluation adapter, imported only AFTER the discovery freeze.

Reuses existing microscopic, geometry, tomography and reserved design APIs.
There are no fitted coefficient formulas in this module.
"""
from dataclasses import replace
import numpy as np
from .symbolic_distillation import (ROOT,WORK,DISCOVERY,stage_access,read,write,sha,csv_rows,now,
                                   SymbolicCandidate,coefficient_metrics,grouped_response_metrics)
from qgeom.validation.freeze import freeze_record,require_frozen_record


def evaluate_stage(task,stage):
    frozen=stage_access(stage)  # Repeat gate before touching any microscopic module.
    from qgeom.discovery.pipeline import build_discovery_dataset
    from qgeom.discovery.tomography import tomograph_coefficients
    from qgeom.core.model import PointState
    from qgeom.core.domain import periodic_grid
    from .observable import OpticalTensorObservable
    from .structures import grammar,band_state
    from .models import local_model
    from .functional_learning import from_entries
    candidates={n:SymbolicCandidate.from_spec(s) for n,s in frozen['candidates'].items()}
    cfg=read(ROOT/'configs/OPTICAL_T002R.json')
    activity=require_frozen_record(ROOT/task.plan['activity']['path'])
    rows=[];coefficient_rows=[];tomography_checks=[];passed=True;arrays={}
    def exposure(event,**details):
        task.m['reserved_exposure'].append({'stage':stage,'utc':now(),**details})
        task.event(event,stage=stage,discovery_sha256=sha(WORK/DISCOVERY),**details)
    def metric(labels,pred,ids,target):
        result=grouped_response_metrics(np.asarray(labels),np.asarray(pred),ids,activity['response_floors'][target],1e-6)
        for row in result['groups']:row['passed']=bool(row['finite'] and row['gate_score']<=1e-6)
        return result
    if stage in ('spectral_final','fresh_jet'):
        exposure('RESERVED_DESIGN_OPEN')
        design=require_frozen_record(ROOT/'workflow/outbox/OPTICAL_T002R/OPTICAL_T002R_SPECTRAL_DESIGN_FREEZE.json')
        points=[p for p in design['points'] if p['role']=='spectral_final']
        if stage=='spectral_final':
            assert len(points)==96
            bank=from_entries(require_frozen_record(ROOT/'workflow/outbox/OPTICAL_T001/LOCAL_DESIGN_FREEZE.json')['entries'])
        else:
            by_id={p['id']:p for p in points};points=[by_id[i] for i in design['independent_point_ids']]
            assert len(points)==24
            bank=from_entries(design['independent_bank_entries'])
        ids=[p['id'] for p in points];exposure('RESERVED_LABELS_STARTED',point_ids=ids)
        coords={k:np.array([p[k] for p in points]) for k in ('Delta','omega')}
        for t,(name,target,col) in enumerate((('C_L','real_absorptive_xx',0),('C_H','imag_absorptive_xy',3))):
            labels=[];structures=[]
            for p in points:
                model,state=local_model({'E_lower':-p['Delta']/2,'E_upper':p['Delta']/2,'omega':p['omega'],'eta':.12},bank)
                dataset=build_discovery_dataset(model,OpticalTensorObservable(p['omega'],.12,target),grammar(),
                    [replace(state,group_id=p['id'],split=stage)],{},band_state)
                labels.append(dataset.raw_labels);structures.append(dataset.structure_matrix)
            labels=np.asarray(labels);structures=np.asarray(structures);predcoef=candidates[name].predict(coords)
            c=np.zeros((len(points),6));c[:,col]=predcoef;prediction=np.einsum('nmc,nc->nm',structures,c)
            result=metric(labels,prediction,ids,target);rows.extend({'target':target,**r} for r in result['groups'])
            passed &= all(r['passed'] for r in result['groups'])
            arrays.update({f'labels_{t}':labels,f'structures_{t}':structures,f'prediction_{t}':prediction,f'coefficients_predicted_{t}':c})
            if stage=='spectral_final':
                scales=np.sqrt(np.mean(structures*structures,axis=1))
                if np.any(scales<=0):raise ValueError('Nonpositive structural scale')
                recovered=tomograph_coefficients(labels,structures/scales[:,None,:],coords,ids,
                    {'subsets':cfg['tomography']['subsets'],'max_condition':100.,'max_residual':1e-10,
                     'max_subset_discrepancy':1e-8,'near_zero_norm':1e-12})
                measured=recovered.coefficients/scales;arrays[f'coefficients_measured_{t}']=measured
                tomography_checks.extend({'target':target,**r} for r in recovered.checks);passed &= recovered.accepted
                cm=coefficient_metrics(predcoef,measured[:,col],activity['activities'][target][col]['coefficient_RMS'])
                cm['passed']=bool(cm['finite'] and cm['relative_l2']<=1e-7);passed &= cm['passed']
                coefficient_rows.append({'target':target,'channel':col,**cm})
                for j,decision in enumerate(activity['activities'][target]):
                    if decision['active']:continue
                    contribution=float(np.sqrt(np.mean((measured[:,None,j]*structures[:,:,j])**2)))
                    ok=contribution<=decision['inactive_reserved_bound'];passed &= ok
                    coefficient_rows.append({'target':target,'channel':j,'inactive':True,'contribution_RMS':contribution,
                                             'threshold':decision['inactive_reserved_bound'],'passed':bool(ok)})
        arrays.update(coords);np.savez_compressed(WORK/(stage+'_arrays.npz'),**arrays)
    elif stage=='periodic_final':
        exposure('PERIODIC_MODEL_DEFINITIONS_OPEN',models=['OPT_F1','OPT_F2'])
        from .final_models import OpticalFinalModel
        model=OpticalFinalModel();x,y=periodic_grid(32);k=np.stack((x,y),axis=-1)
        for params in cfg['final_periodic']['models']:
            exposure('PERIODIC_LABELS_STARTED',model=params['id'])
            energies=np.linalg.eigvalsh(model.hamiltonian(k,params));gap=energies[...,1]-energies[...,0]
            if not (np.all((gap>=1.8)&(gap<=8.2)) and np.all(energies[...,0]<0) and np.all(energies[...,1]>0)):
                write(WORK/'STOP.json',{'status':'FAILED_NOT_IDENTIFIED','stage':stage,'reason':'Reserved domain/filling failed'})
                task.m['status']='FAILED_NOT_IDENTIFIED';task.flush();return
            for omega in (1.35,2.45,3.7,5.1,6.6):
                state=PointState(k,params,params['id'],'final',{'Delta':gap,'omega':omega,'eta':.12})
                for name,target,col in (('C_L','real_absorptive_xx',0),('C_H','imag_absorptive_xy',3)):
                    data=build_discovery_dataset(model,OpticalTensorObservable(omega,.12,target),grammar(),[state],{},band_state)
                    coords={'Delta':gap.ravel(),'omega':np.full(gap.size,omega)}
                    c=np.zeros((gap.size,6));c[:,col]=candidates[name].predict(coords);prediction=np.sum(data.structure_matrix*c,axis=1)
                    result=metric(data.raw_labels[None,:],prediction[None,:],[params['id']+'_'+str(omega)],target)
                    rows.append({'model':params['id'],'omega':omega,'target':target,**result['groups'][0]})
                    passed &= result['groups'][0]['passed']
                    np.savez_compressed(WORK/f'periodic_{params["id"]}_{omega}_{name}.npz',labels=data.raw_labels,
                        prediction=prediction,structures=data.structure_matrix,coefficients=c,**coords)
    else:raise PermissionError('Unknown prospective stage')
    csv_rows(WORK/(stage+'_response_errors.csv'),rows)
    csv_rows(WORK/(stage+'_coefficient_errors.csv'),coefficient_rows)
    write(WORK/(stage+'_tomography_checks.json'),tomography_checks)
    summary={'passed':bool(passed),'blocks':len(rows),'maximum':max(r['gate_score'] for r in rows),
             'equal_block_RMS':float(np.sqrt(np.mean([r['gate_score']**2 for r in rows]))),
             'coefficient_errors':coefficient_rows,'discovery_sha256':sha(WORK/DISCOVERY)}
    task.m[stage]=summary;task.flush();print(stage,summary,flush=True)
    if not passed:
        task.m['status']='FAILED_NOT_IDENTIFIED';task.m['scientific_stop']=True
        write(WORK/'STOP.json',{'task_id':'OPTICAL_SYMBOLIC_T001','status':'FAILED_NOT_IDENTIFIED','stage':stage,
            'reason':'Fixed prospective gate failed; no later stage authorized','summary':summary,'utc':now()});task.flush();return
    if stage=='spectral_final':freeze_record(WORK/'SPECTRAL_PASS.json',summary)
    elif stage=='fresh_jet':freeze_record(WORK/'FRESH_JET_PASS.json',summary)
    else:
        task.m['status']='READY_FOR_REVIEW'
        for name,candidate in candidates.items():
            candidate.status='prospectively_tested';write(WORK/f'prospectively_tested_{name}.json',candidate.to_spec())
        task.flush()
