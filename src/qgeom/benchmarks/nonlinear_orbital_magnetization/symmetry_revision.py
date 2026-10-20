"""T001R saved-data symmetry and stage policy, with no duplicate response solver."""
import hashlib
import json
import numpy as np
from qgeom.observables.magnetic_source import magnetic_moment
from qgeom.validation.freeze import require_frozen_record

TASK='QGEOM_NLOM_T001R'

def reflection_orbital_unitary(size):
    lx,ly=size;r=np.zeros((lx*ly,lx*ly))
    for y in range(ly):
        for x in range(lx):r[(ly-1-y)*lx+(lx-1-x),y*lx+x]=1
    return np.kron(r,[[0.,1.],[-1.,0.]])

def transformed(u,a):return u@a.conj()@u.conj().T

def covariance(check,table,case,name,a,b,limit):
    absolute=float(np.linalg.norm(a-b));scale=max(float(np.linalg.norm(a)),float(np.linalg.norm(b)),1.)
    check(table,case,name,absolute/scale,limit,json.dumps(dict(absolute_residual=absolute,normalizing_scale=scale)))

def null_audit(root,work,check,save,config):
    prior=root/'workflow/outbox/QGEOM_BASELINE_NLOM_T001'
    frozen=require_frozen_record(work/'CONSTRUCTION_FREEZE.json')
    def load(name):
        p=prior/name
        assert hashlib.sha256(p.read_bytes()).hexdigest()==frozen['original_saved_inputs'][name]
        return np.load(p)
    oldconfig=json.loads((root/'configs/QGEOM_BASELINE_NLOM_T001.json').read_text(encoding='utf-8'))
    assert oldconfig['parent_lattice']==config['parent_lattice']
    records=[]
    for size in config['finite_samples']['sizes']:
        name='x'.join(map(str,size));a=load('model_'+name+'.npz');u=reflection_orbital_unitary(size)
        np.savez_compressed(work/('null_U_'+name+'.npz'),U=u)
        for key,sign in [('H',-1),('X',-1),('Y',-1),('m',1)]:
            covariance(check,'null_symmetry_checks',name,key,transformed(u,a[key]),sign*a[key],1e-12)
        covariance(check,'null_symmetry_checks',name,'P_to_complement',transformed(u,a['P']),np.eye(len(u))-a['P'],1e-12)
        for ratio in oldconfig['drive']['frequencies_over_gap']:
            for pol in oldconfig['drive']['polarizations']:
                case=f'{name}_{ratio}_{pol}';density=load(case+'.npz')['rho20']
                records.append(dict(case=case,rho20_norm=float(np.linalg.norm(density)),
                    absolute_residual=float(np.linalg.norm(transformed(u,density)+density))))
                save(work/'null_density_diagnostics.json',records)
                covariance(check,'null_symmetry_checks',case,'rho20_odd',transformed(u,density),-density,1e-10)
    save(work/'NULL_COMPLETE.json',dict(status='PASS',models=2,densities=24,old_response_solves=0))

def signed_model_controls(root,work,models,check,save):
    diagnostics=[]
    for size in [(2,2),(3,2)]:
        base='x'.join(map(str,size));u=reflection_orbital_unitary(size)
        a=np.load(work/f'model_{base}_s+1.npz');b=np.load(work/f'model_{base}_s-1.npz')
        old=np.load(root/f'workflow/outbox/QGEOM_BASELINE_NLOM_T001/model_{base}.npz')
        for key,sign in [('H',-1),('X',-1),('Y',-1),('m',1)]:
            covariance(check,'signed_model_checks',base,key+'_paired',transformed(u,a[key]),sign*b[key],1e-12)
        covariance(check,'signed_model_checks',base,'P_paired',transformed(u,a['P']),np.eye(len(u))-b['P'],1e-12)
        ga,gb=models[base+'_s+1']['gap'],models[base+'_s-1']['gap']
        check('signed_model_checks',base,'equal_gaps',abs(ga-gb)/max(abs(ga),abs(gb),1),1e-12,
              json.dumps(dict(positive_gap=ga,negative_gap=gb,absolute_difference=abs(ga-gb))))
        for sign,mat in [(1,a),(-1,b)]:
            delta=mat['m']-old['m'];expected=magnetic_moment(mat['H']-old['H'],mat['positions'])
            diagnostics.append(dict(model=f'{base}_s{sign:+d}',moment_change_norm=float(np.linalg.norm(delta))))
            save(work/'full_moment_recomputation.json',diagnostics)
            covariance(check,'signed_model_checks',f'{base}_s{sign:+d}','new_bond_moment_included',delta,expected,1e-12)
            check('signed_model_checks',f'{base}_s{sign:+d}','old_moment_not_reused',0 if np.any(delta!=0) else 1,0)

def signed_response_controls(results,check):
    for plus in [r for r in results if r['scalar_sign']==1]:
        minus=next(r for r in results if r['size']==plus['size'] and r['scalar_sign']==-1 and
            r['ratio']==plus['ratio'] and r['polarization']==plus['polarization'])
        assert plus['omega']==minus['omega']
        error=abs(complex(plus['kappa_real']+minus['kappa_real'],plus['kappa_imag']+minus['kappa_imag']))
        check('signed_response_checks',plus['id'],'signed_kappa_odd',error,1e-9*max(plus['scale'],minus['scale']))

def reference_nonvacuity(results,save,work):
    selected=[r for r in results if r['size']==[2,2] and r['scalar_sign']==1 and r['ratio']==.27 and 'circular' in r['polarization']]
    gates=[dict(case=r['id'],real_magnitude=abs(r['kappa_real']),floor=1e-8*max(r['moment_norm'],1),
        route_disagreement=r['route_difference'],route_floor=100*r['route_difference'],
        passed=abs(r['kappa_real'])>1e-8*max(r['moment_norm'],1) and abs(r['kappa_real'])>100*r['route_difference']) for r in selected]
    passed=len(gates)==2 and all(g['passed'] for g in gates)
    save(work/'nonvacuity.json',dict(passed=passed,fixed_reference_cases=gates))
    return passed

def authorized_prediction_freeze(path,source_hash=None,model_hash=None):
    payload=require_frozen_record(path)
    if (payload.get('task_id')!=TASK or payload.get('cases')!=48 or
        payload.get('nonvacuity_passed') is not True or payload.get('authorizes_floquet') is not True):
        raise PermissionError('Floquet requires this task and explicit passed nonvacuity authorization')
    if source_hash is not None and payload.get('construction_freeze_sha256')!=source_hash:
        raise PermissionError('Floquet source freeze differs')
    if model_hash is not None and payload.get('case_freeze_sha256')!=model_hash:
        raise PermissionError('Floquet model freeze differs')
    return payload
