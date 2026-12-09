"""One frozen comparison; never imports a colleague checkout or historical runner."""
import hashlib
import json
import os
from pathlib import Path
import platform
from types import SimpleNamespace
import traceback

import numpy as np
import scipy

from qgeom.benchmarks.q1_two_band.hybrid_comparison import (
    GEOMETRY_NAMES, evaluate_probe, finite_q_label, prescribed_features,
    prescribed_coefficients,
)
from qgeom.benchmarks.q1_two_band import q1_isospectral_model as model
from qgeom.discovery.sparse_baseline import discover_formula, response_error
from qgeom.discovery.tomography import tomograph_coefficients
from qgeom.discovery.coefficient_table import SmoothCoefficientTableModel

ROOT=Path(__file__).resolve().parents[1]
TASK='QGEOM_HYBRID_Q1_PILOT_20261022'
OUT=Path(os.environ['QGEOM_OUTPUT_DIR'])
CFG=ROOT/'configs'/f'{TASK}.json'

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()

def clean(value):
    if isinstance(value,np.ndarray): return clean(value.tolist())
    if isinstance(value,np.generic): return clean(value.item())
    if isinstance(value,dict): return {str(k):clean(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)): return [clean(v) for v in value]
    return value

def save(name,value):
    (OUT/name).write_text(json.dumps(clean(value),indent=2,allow_nan=False)+'\n',encoding='utf-8')

def coordinates(rows):
    return dict(zip(('Delta','Sx','Sy'),np.asarray(rows).T))

def main():
    assert os.environ.get('QGEOM_TASK_ID')==TASK and os.environ.get('QGEOM_ACCOUNTED_RUN')
    plan=json.loads((ROOT/'workflow/work'/TASK/'PLAN_FREEZE.json').read_text(encoding='utf-8'))
    assert sha(CFG)==plan['config_sha256']
    cfg=json.loads(CFG.read_text(encoding='utf-8'))
    textures={p['id']:p for p in cfg['textures']}
    source=[Path(__file__),CFG,ROOT/'src/qgeom/benchmarks/q1_two_band/hybrid_comparison.py']
    source += [ROOT/'src/qgeom/geometry'/name for name in ('projector_jets.py','hermitian_forms.py','library_generator.py','intraband_library.py')]
    source += [ROOT/'src/qgeom/discovery'/name for name in ('hybrid.py','tomography.py','sparse_baseline.py','sparse_solvers.py','coefficient_table.py')]
    save('source_manifest.json',{p.relative_to(ROOT).as_posix():sha(p) for p in source})
    metrics=dict(task_id=TASK,status='RUNNING',checks=[],
        versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),
        exposure_scope=cfg['geometry_exposure'],prior_experiments_rerun=False,
        learned_energy_arm_has_inverse_gap_feature=False,teacher_targets_used=False)
    def check(name,value,limit):
        ok=bool(np.isfinite(value) and value<=limit)
        metrics['checks'].append(dict(name=name,value=float(value),limit=limit,passed=ok))
        save('metrics.json',metrics)
        if not ok: raise RuntimeError('Frozen correctness gate failed: '+name)
    def data(rows,ids):
        rows=np.asarray(rows); labels=[]; structures=[]
        for gid in ids:
            batch=evaluate_probe(textures[gid],rows,cfg['anchor'])
            check('coordinates_'+gid,float(np.max(np.abs(batch['coordinates']-rows))),cfg['gates']['spectral_absolute'])
            check('imaginary_'+gid,float(np.max(np.abs(batch['labels'].imag))),1e-10)
            check('occupied_'+gid,batch['occupied_max'],0.)
            check('empty_'+gid,-batch['empty_min'],0.)
            labels.append(batch['labels'].real); structures.append(batch['structures'])
        return np.stack(labels,axis=1),np.stack(structures,axis=1)
    try:
        # Geometry-only diagnostic: independent angular differentiation, no target identity.
        for gid in cfg['geometry_ids_train']:
            p=textures[gid]; z=np.array([[2.,.2,-.3],[4.,-.1,.5]])
            actual=evaluate_probe(p,z)['structures']
            reference=model.analytic_geometry(model.texture(np.zeros(2),np.zeros(2),p))
            check('geometry_'+gid,float(np.max(np.abs(actual-reference))),cfg['gates']['geometry_absolute'])
        fcfg=cfg['finite_q_check']; z=np.array([fcfg['coordinate']])
        target=evaluate_probe(textures[fcfg['geometry_id']],z)['labels']
        metrics['finite_q_errors']=[]
        for step in fcfg['steps']:
            error=response_error(finite_q_label(textures[fcfg['geometry_id']],z,step),target)['relative_l2']
            metrics['finite_q_errors'].append(error)
            check('finite_q_'+str(step),error,fcfg['relative_limit'])
        # TRAIN and validation only. Test rows are parameters, not evaluated labels yet.
        train_z=np.array(cfg['spectra']['train']); val_z=np.array(cfg['spectra']['validation'])
        ty,tg=data(train_z,cfg['geometry_ids_train']); vy,vg=data(val_z,cfg['geometry_ids_train'])
        policy=cfg['tomography']
        tables=[]
        for role,z,y,g in [('train',train_z,ty,tg),('validation',val_z,vy,vg)]:
            table=tomograph_coefficients(y,g,coordinates(z),[role+'_'+str(i) for i in range(len(z))],policy)
            save(role+'_tomography.json',table.to_dict())
            check(role+'_tomography_accepted',int(not table.accepted),0)
            check(role+'_subset_condition',max(max(r['subset_conditions']) for r in table.checks),policy['max_subset_condition'])
            tables.append(table)
        np.savez_compressed(OUT/'development_data.npz',train_coordinates=train_z,validation_coordinates=val_z,
            train_labels=ty,validation_labels=vy,train_structures=tg,validation_structures=vg,
            train_coefficients=tables[0].coefficients,validation_coefficients=tables[1].coefficients)
        blocks=lambda z,y,g:{gid:dict(X=prescribed_features(g[:,i],z),y=y[:,i])
                           for i,gid in enumerate(cfg['geometry_ids_train'])}
        names=[block+'*'+factor for block in ('Sx_gxy','Sy_gxx','dx_gxy','dy_gxx') for factor in ('1/Delta','1','Delta')]
        sparse=discover_formula(blocks(train_z,ty,tg),blocks(val_z,vy,vg),SimpleNamespace(names=names),cfg['sparse'])
        save('sparse_fit.json',sparse)
        if sparse['selected'] is None: raise RuntimeError('No fixed-library support passed validation')
        beta=np.array(sparse['selected']['beta'])
        smooth_cfg=cfg['smooth']
        smooth=SmoothCoefficientTableModel(cfg['spectral_names'],GEOMETRY_NAMES,cfg['domain'],
            coordinate_warp=smooth_cfg['coordinate_warp'],energy_scale=smooth_cfg['energy_scale'],
            degree=smooth_cfg['degree'],n_basis=smooth_cfg['n_basis'])
        fit=smooth.fit(coordinates(train_z),tables[0].coefficients,
            dict(spectral=coordinates(val_z),coefficients=tables[1].coefficients),smooth_cfg['lambda_path'])
        save('smooth_fit.json',fit); smooth.save(OUT/'smooth_model.json')
        save('sparse_model.json',dict(names=names,beta=beta,support=sparse['selected']['support']))
        frozen=dict(task_id=TASK,config_sha256=sha(CFG),
            models={name:sha(OUT/name) for name in ('smooth_model.json','sparse_model.json')},
            test_labels_evaluated=False,analytical_coefficient_targets_evaluated=False,
            selection='TRAIN fit; validation selection only; all four outputs use every raw coordinate',
            no_interpretation_as_blind_discovery=True)
        save('PREDICTOR_FREEZE.json',frozen)
        reloaded=SmoothCoefficientTableModel.load(OUT/'smooth_model.json')
        check('serialization',float(np.max(np.abs(reloaded.predict(coordinates(val_z))-smooth.predict(coordinates(val_z))))),cfg['gates']['serialization_absolute'])
        rejected=False
        try: reloaded.predict(dict(Delta=np.array([1.4]),Sx=np.array([0.]),Sy=np.array([0.])))
        except ValueError: rejected=True
        check('outside_domain_rejected',int(not rejected),0)
        # Publish exposure before computing test labels. Exposed geometries are named honestly.
        save('TEST_EXPOSURE.json',dict(predictor_freeze_sha256=sha(OUT/'PREDICTOR_FREEZE.json'),
            spectra='test',geometry_ids=cfg['geometry_ids_train']+cfg['geometry_ids_transfer'],
            new_spectral_points=True,fresh_geometry_claim=False,status='STARTED'))
        z=np.array(cfg['spectra']['test'])
        ids=cfg['geometry_ids_train']+cfg['geometry_ids_transfer']
        y,g=data(z,ids)
        known=prescribed_coefficients(beta,z); learned=reloaded.predict(coordinates(z))
        # Diagnostic identity comes AFTER freeze, never as fit/selection data.
        reference=np.column_stack((z[:,1]/z[:,0],-z[:,2]/z[:,0],-np.ones(len(z)),np.zeros(len(z))))
        coefficients={}
        for arm,c in [('prescribed_dictionary',known),('raw_spectral_spline',learned)]:
            coefficients[arm]=[dict(name=name,**response_error(c[:,j],reference[:,j])) for j,name in enumerate(GEOMETRY_NAMES)]
        response={}
        predictions={}
        for arm,c in [('prescribed_dictionary',known),('raw_spectral_spline',learned)]:
            pred=np.einsum('smj,sj->sm',g,c);predictions[arm]=pred
            response[arm]={gid:response_error(pred[:,i],y[:,i]) for i,gid in enumerate(ids)}
        np.savez_compressed(OUT/'test_data.npz',coordinates=z,labels=y,structures=g,
            learned_coefficients=learned,prescribed_coefficients=known,diagnostic_coefficients=reference,**predictions)
        worst={arm:max(row['relative_l2'] for row in records.values()) for arm,records in response.items()}
        metrics.update(response_errors=response,coefficient_errors=coefficients,worst_response_relative=worst,
            fixed_library_support=sparse['selected']['support'],fixed_library_beta=beta,
            smooth_parameters=int(smooth.theta.size),smooth_selected=smooth.selected,
            sample_counts=dict(train_spectra=len(train_z),validation_spectra=len(val_z),test_spectra=len(z),
                               train_geometry=8,transfer_control_geometry=4,test_labels=int(y.size)),
            tomography_max_condition=max(r['condition'] for t in tables for r in t.checks),
            tomography_max_residual=max(r['reconstruction_relative_l2'] for t in tables for r in t.checks),
            predictor_hashes_preserved=all(sha(OUT/name)==value for name,value in frozen['models'].items()))
        # Scientific outcome gates are reported, never used for refitting/retuning.
        outcomes=dict(
            prescribed_response=worst['prescribed_dictionary']<=cfg['gates']['sparse_response_relative'],
            learned_response=worst['raw_spectral_spline']<=cfg['gates']['smooth_response_relative'],
            learned_C1_C2=all(coefficients['raw_spectral_spline'][j]['relative_l2']<=cfg['gates']['smooth_nonzero_coefficient_relative'] for j in (0,1)),
            learned_C3_C4=all(coefficients['raw_spectral_spline'][j]['absolute_rms']<=cfg['gates']['constant_zero_absolute'] for j in (2,3)))
        metrics.update(outcomes=outcomes,status='COMPARISON_COMPLETE' if all(outcomes.values()) else 'COMPARISON_COMPLETE_WITH_FAILED_GATES')
        save('metrics.json',metrics)
        save('TEST_EXPOSURE.json',dict(predictor_freeze_sha256=sha(OUT/'PREDICTOR_FREEZE.json'),
            spectra='test',geometry_ids=ids,new_spectral_points=True,fresh_geometry_claim=False,status='EXPOSED',refit=False))
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
        except ImportError:
            metrics['plot']='omitted: plotting dependency unavailable'
        else:
            figure,axes=plt.subplots(1,2,figsize=(9,3.5),layout='constrained')
            axes[0].semilogy(range(1,13),[response['prescribed_dictionary'][gid]['relative_l2'] for gid in ids],'o-',label='Supplied energy dictionary')
            axes[0].semilogy(range(1,13),[response['raw_spectral_spline'][gid]['relative_l2'] for gid in ids],'s-',label='Learned raw-energy functions')
            axes[0].axvline(8.5,color='gray',ls=':');axes[0].set(xlabel='Geometry control (I01-I12)',ylabel='Relative response error',title='Same independent test labels')
            axes[0].legend(fontsize=7)
            delta=np.linspace(1.5,4.5,150)
            trace=dict(Delta=delta,Sx=np.full(150,.4),Sy=np.full(150,-.3))
            axes[1].plot(delta,.4/delta,color='black',label='Post-freeze reference')
            axes[1].plot(delta,reloaded.predict(trace)[:,0],'--',label='Learned spline')
            axes[1].set(xlabel='Gap Delta',ylabel='Coefficient of g_xy',title='Raw inputs; no inverse-gap feature')
            axes[1].legend(fontsize=7)
            figure.savefig(OUT/'comparison.png',dpi=170);figure.savefig(OUT/'comparison.pdf');plt.close(figure)
            metrics['plot']='comparison.png'
        save('metrics.json',metrics)
        print(json.dumps(clean({key:metrics[key] for key in ('status','worst_response_relative','fixed_library_support','outcomes')}),indent=2))
    except Exception as exc:
        metrics.update(status='FAILED_PRESERVED',error=repr(exc),traceback=traceback.format_exc())
        save('metrics.json',metrics)
        raise

if __name__=='__main__': main()
