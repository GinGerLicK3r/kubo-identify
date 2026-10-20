"""Fixed, accounted, fail-fast calibration with immutable stage chronology."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import traceback
import contextlib
import numpy as np
import scipy
from qgeom.observables.liouville import contract_current
from qgeom.observables.magnetic_source import magnetic_moment,peierls_hamiltonian,bond_current_moment,velocity
from qgeom.observables.perturbative_density import occupied_projector,second_order_density,lehmann_density,commutator
from qgeom.validation.floquet_reference import finite_field_moment
from qgeom.validation.freeze import freeze_record,require_frozen_record
from qgeom.validation.provenance import jsonable
from .models import calibration_model,drive

ROOT=Path(__file__).resolve().parents[4]
TASK='QGEOM_BASELINE_NLOM_T001'
WORK=ROOT/'workflow/work'/TASK

def utc():return datetime.now(timezone.utc).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,value):p.write_text(json.dumps(jsonable(value),indent=2,allow_nan=False)+'\n',encoding='utf-8')
def norm(a):return float(np.linalg.norm(a))
def error(a,b):return norm(a-b)/max(norm(a),norm(b),1.)


def event(stage,**extra):
    with (WORK/'exposure_events.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps(dict(utc=utc(),stage=stage,**extra))+'\n');f.flush();os.fsync(f.fileno())


def check(table,case,name,value,limit,detail=''):
    row=dict(case=case,check=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit),detail=detail)
    path=WORK/(table+'.csv');new=not path.exists()
    with path.open('a',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=row.keys())
        if new:writer.writeheader()
        writer.writerow(row);f.flush()
    if not row['passed']:
        save(WORK/'STOP.json',dict(status='NUMERICAL_FAILURE',utc=utc(),failed_check=row))
        raise AssertionError(row)


def guard(stage):
    if os.environ.get('QGEOM_TASK_ID')!=TASK or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
        raise PermissionError('Use the accounted task runner')
    if (WORK/'STOP.json').exists():raise PermissionError('Preserve scientific STOP')
    freeze=require_frozen_record(WORK/'CONSTRUCTION_FREEZE.json')
    for path,digest in freeze['source_sha256'].items():
        if sha(ROOT/path)!=digest:raise PermissionError('Source changed after construction freeze: '+path)
    if (WORK/(stage.upper()+'_COMPLETE.json')).exists():raise PermissionError('Reuse completed stage')
    return json.loads((ROOT/'configs'/f'{TASK}.json').read_text(encoding='utf-8'))


def prepare():
    c=guard('prepare');models={};plan=[]
    for size in c['finite_samples']['sizes']:
        name='x'.join(map(str,size));model=calibration_model(c,size);h=model.hamiltonian;x,y=model.position_operators
        m=magnetic_moment(h,model.positions);occ=occupied_projector(h);p=occ['projector'];gap=occ['gap']
        np.savez_compressed(WORK/f'model_{name}.npz',H=h,X=x,Y=y,m=m,P=p,positions=model.positions,
            energies=occ['energies'],eigenvectors=occ['eigenvectors'])
        event('model_constructed',model=name)
        for label,a in [('H',h),('X',x),('Y',y),('m',m),('P',p)]:
            check('operator_checks',name,label+'_hermiticity',error(a,a.conj().T),1e-12)
        for label,a,b in [('real_H',h,h.conj()),('real_X',x,x.conj()),('real_Y',y,y.conj()),('imaginary_m',m,-m.conj()),
                           ('P_idempotency',p@p,p),('P_commutes_H',commutator(h,p),np.zeros_like(h)),
                           ('source_vs_bond_current',m,bond_current_moment(h,x,y))]:
            check('operator_checks',name,label,error(a,b),1e-12)
        check('operator_checks',name,'occupied_rank',abs(int(sum(occ['occupied']))-size[0]*size[1]),0)
        check('operator_checks',name,'gap_above_0.5',0 if gap>.5 else 1,0,repr(gap))
        for b in c['controls']['magnetic_derivative_steps']:
            derivative=-(peierls_hamiltonian(h,model.positions,b)-peierls_hamiltonian(h,model.positions,-b))/(2*b)
            check('operator_checks',name,f'finite_B_{b}',error(derivative,m),1e-7)
        check('operator_checks',name,'equilibrium_moment',abs(contract_current(m,p)),1e-11*max(norm(m),1))
        ds=max(float(np.linalg.norm(x,2)),float(np.linalg.norm(y,2)),1.)
        models[name]=dict(size=size,gap=gap,occupied_rank=int(sum(occ['occupied'])),area=size[0]*size[1],
                          Dscale=ds,amplitudes=[eps*gap/ds for eps in c['floquet']['dimensionless_drive_sizes']],
                          array_sha256=sha(WORK/f'model_{name}.npz'),metadata=model.metadata)
        for ratio in c['drive']['frequencies_over_gap']:
            for pol in c['drive']['polarizations']:
                plan.append(dict(id=f'{name}_{ratio}_{pol}',model=name,ratio=ratio,omega=ratio*gap,polarization=pol))
    assert len(plan)==24
    freeze_record(WORK/'MODEL_AND_CASE_FREEZE.json',dict(created_utc=utc(),models=models,cases=plan,
        unitary_rule='For each flake independently default_rng(20261020); QR of complex iid normal n by n; Q used directly.',
        representation_kind='finite_sample_total',source_freeze_sha256=sha(WORK/'CONSTRUCTION_FREEZE.json')))
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):np.show_config()
    save(WORK/'versions.json',dict(python=platform.python_version(),executable=os.sys.executable,
         numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),numpy_config=buf.getvalue(),
         environment={k:v for k,v in os.environ.items() if k.endswith('NUM_THREADS') or k in ['OMP_THREAD_LIMIT','CUDA_VISIBLE_DEVICES']}))
    save(WORK/'PREPARE_COMPLETE.json',dict(status='PASS',models=2,primary_cases=24,utc=utc()))
    print('Model/operator preparation passed; 24 cases frozen')


def primary():
    c=guard('primary');plan=require_frozen_record(WORK/'MODEL_AND_CASE_FREEZE.json');results=[]
    assert json.loads((WORK/'PREPARE_COMPLETE.json').read_text())['status']=='PASS'
    for case in plan['cases']:
        name=case['id'];model=case['model'];f=WORK/f'model_{model}.npz'
        assert sha(f)==plan['models'][model]['array_sha256']
        a=np.load(f);h,x,y,m,p=[a[k] for k in ['H','X','Y','m','P']];omega=case['omega']
        v,harmonics=drive(x,y,case['polarization']);event('perturbative_attempt',case=name)
        primary=second_order_density(h,v,omega);entry=lehmann_density(h,v,omega)
        rp,rm,r=[primary[k] for k in ['rho_plus','rho_minus','rho20']]
        kappa=contract_current(m,r);kappa2=contract_current(m,entry['rho20'])
        scale=max(norm(m)*norm(r),1e-12);arrays=dict(rho_plus=rp,rho_minus=rm,rho20=r,
            rho20_lehmann=entry['rho20'],rho_plus_lehmann=entry['rho_plus'],rho_minus_lehmann=entry['rho_minus'],Vplus=v)
        # Save the actual attempted arrays before testing, so failures are auditable.
        path=WORK/(name+'.npz');np.savez_compressed(path,**arrays)
        for label,value,limit in [
            ('first_hermiticity',error(rm,rp.conj().T),1e-10),
            ('first_plus_equation',error(omega*rp-commutator(h,rp),commutator(v,p)),1e-10),
            ('first_minus_equation',error(-omega*rm-commutator(h,rm),commutator(v.conj().T,p)),1e-10),
            ('second_full_equation',error(-commutator(h,r),primary['source0']),1e-10),
            ('second_hermiticity',error(r,r.conj().T),1e-10),
            ('second_trace',abs(np.trace(r))/max(norm(r),1),1e-10),
            ('second_zero_harmonic_purity',error(p@r+r@p+primary['purity_source'],r),1e-10),
            ('rho20_two_routes',error(r,entry['rho20']),1e-9),
            ('kappa_two_routes',abs(kappa-kappa2),1e-9*scale)]:
            check('response_checks',name,label,value,limit)
        vx,vy=velocity(h,x),velocity(h,y)
        for label,velocity_matrix in [('x',vx),('y',vy)]:
            check('symmetry_origin_checks',name,'dc_charge_current_'+label,
                  abs(-contract_current(velocity_matrix,r)),1e-10*max(norm(velocity_matrix)*norm(r),1))
        ax,ay=c['controls']['origin_shift'];xs,ys=x-ax*np.eye(len(h)),y-ay*np.eye(len(h))
        shifted_m=magnetic_moment(h,a['positions']-[ax,ay])
        check('symmetry_origin_checks',name,'origin_operator_identity',error(shifted_m,m+.5*(ax*vy-ay*vx)),1e-12)
        vs,_=drive(xs,ys,case['polarization']);rs=second_order_density(h,vs,omega)['rho20']
        np.savez_compressed(WORK/(name+'_origin.npz'),rho20=rs,m=shifted_m,Vplus=vs)
        check('symmetry_origin_checks',name,'origin_density',error(rs,r),1e-10)
        check('symmetry_origin_checks',name,'origin_moment',abs(contract_current(shifted_m,rs)-kappa),1e-9*scale)
        if case['ratio']==c['controls']['unitary_frequency_over_gap']:
            rng=np.random.default_rng(c['controls']['unitary_seed']);n=len(h)
            u=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
            rotate=lambda z:u.conj().T@z@u
            hr,xr,yr,mr,pr=map(rotate,[h,x,y,m,p]);vr,_=drive(xr,yr,case['polarization'])
            rotated=second_order_density(hr,vr,omega)
            np.savez_compressed(WORK/(name+'_unitary.npz'),U=u,H=hr,X=xr,Y=yr,m=mr,P=pr,rho20=rotated['rho20'])
            check('symmetry_origin_checks',name,'basis_projector_covariance',error(rotated['projector'],pr),1e-10)
            check('symmetry_origin_checks',name,'basis_moment_covariance',abs(contract_current(mr,rotated['rho20'])-kappa),1e-9*scale)
            check('symmetry_origin_checks',name,'rotated_bond_moment',error(mr,bond_current_moment(hr,xr,yr)),1e-12)
        if 'linear' in case['polarization']:
            check('symmetry_origin_checks',name,'linear_null',abs(kappa),1e-9*scale)
        results.append(dict(**case,kappa_real=float(kappa.real),kappa_imag=float(kappa.imag),
            lehmann_real=float(kappa2.real),lehmann_imag=float(kappa2.imag),route_difference=float(abs(kappa-kappa2)),
            scale=scale,moment_norm=norm(m),rho_norm=norm(r),kappa_per_area=float(kappa.real)/plan['models'][model]['area'],
            first_order_routes=primary['first_order_routes'],minimum_full_denominators=primary['minimum_full_denominators'],
            array_sha256=sha(path)))
        save(WORK/'perturbative_predictions.json',results)
        event('perturbative_pass',case=name)
        if case['polarization']=='circular_minus':
            plus=results[-2];other=complex(plus['kappa_real'],plus['kappa_imag'])
            check('symmetry_origin_checks',name,'helicity_reversal',abs(kappa+other),1e-9*max(scale,plus['scale']))
    signals=[r for r in results if 'circular' in r['polarization'] and
        abs(complex(r['kappa_real'],r['kappa_imag']))>1e-8*max(r['moment_norm'],1) and
        abs(complex(r['kappa_real'],r['kappa_imag']))>100*r['route_difference']]
    save(WORK/'nonvacuity.json',dict(passed=bool(signals),qualifying_cases=[r['id'] for r in signals]))
    if not signals:
        save(WORK/'STOP.json',dict(status='INCONCLUSIVE_ZERO_SIGNAL'));raise AssertionError('No nonzero calibration signal')
    freeze_record(WORK/'PERTURBATIVE_PREDICTION_FREEZE.json',dict(created_utc=utc(),cases=24,
        predictions_sha256=sha(WORK/'perturbative_predictions.json'),arrays={r['id']:r['array_sha256'] for r in results},
        case_freeze_sha256=sha(WORK/'MODEL_AND_CASE_FREEZE.json')))
    save(WORK/'PRIMARY_COMPLETE.json',dict(status='PASS',cases=24,utc=utc()))
    print('24 perturbative cases and all symmetry/origin controls passed; predictions frozen')


def floquet():
    c=guard('floquet');freeze=require_frozen_record(WORK/'PERTURBATIVE_PREDICTION_FREEZE.json')
    assert sha(WORK/'perturbative_predictions.json')==freeze['predictions_sha256']
    plan=require_frozen_record(WORK/'MODEL_AND_CASE_FREEZE.json');info=plan['models']['2x2']
    file=WORK/'model_2x2.npz';assert sha(file)==info['array_sha256'];a=np.load(file)
    h,x,y,m=[a[k] for k in ['H','X','Y','m']];omega=.27*info['gap']
    predictions=json.loads((WORK/'perturbative_predictions.json').read_text())
    summaries=[];records=[];solves=0
    for pol in c['floquet']['polarizations']:
        v,_=drive(x,y,pol);by_cutoff={}
        reference=next(r for r in predictions if r['model']=='2x2' and r['ratio']==.27 and r['polarization']==pol)
        tolerance=max(5e-5*abs(reference['kappa_real']) if 'circular' in pol else 0.,1e-9*max(norm(m),1))
        for cutoff in c['floquet']['sideband_cutoffs']:
            ratios=[];previous_subspace=None
            for ai,amplitude in enumerate(info['amplitudes']):
                values=[]
                for sign in c['floquet']['amplitude_signs']:
                    label=f'{pol}_M{cutoff}_a{ai}_s{sign}';event('floquet_attempt',case=label)
                    result=finite_field_moment(h,v,m,omega,sign*amplitude,cutoff);solves+=1
                    vectors=result.pop('occupied_floquet_vectors');columns=result.pop('selected_columns')
                    np.savez_compressed(WORK/('floquet_'+label+'.npz'),occupied_vectors=vectors,selected_columns=columns)
                    continuity=1. if previous_subspace is None else float(np.linalg.svd(previous_subspace.conj().T@vectors,compute_uv=False).min()**2)
                    previous_subspace=vectors
                    record=dict(case=label,cutoff=cutoff,polarization=pol,amplitude=sign*amplitude,
                        moment_real=result['moment'].real,moment_imag=result['moment'].imag,
                        equilibrium_real=result['equilibrium_moment'].real,equilibrium_imag=result['equilibrium_moment'].imag,
                        occupied_overlap=result['occupied_overlap'],unique_replicas=result['unique_replicas'],
                        tracking_pass=result['tracking_pass'],continuation_overlap=continuity,groups=result['groups'])
                    records.append(record);save(WORK/'floquet_finite_fields.json',records)
                    check('floquet_checks',label,'central_occupied_overlap',1-result['occupied_overlap'],.05)
                    check('floquet_checks',label,'unique_and_group_tracking',0 if result['tracking_pass'] else 1,0)
                    check('floquet_checks',label,'amplitude_continuity_overlap',1-continuity,.05)
                    values.append(result['moment'].real-result['equilibrium_moment'].real)
                    event('floquet_pass',case=label)
                ratio=sum(values)/(2*amplitude**2);ratios.append(ratio)
                noise=np.finfo(float).eps*max(norm(m),1)/(amplitude**2)
                # These are raw values, not gates; all amplitudes are retained.
                path=WORK/'floquet_samples.csv';new=not path.exists()
                with path.open('a',newline='',encoding='utf-8') as stream:
                    row=dict(polarization=pol,cutoff=cutoff,amplitude=amplitude,plus_delta=values[0],minus_delta=values[1],
                             R=ratio,roundoff_amplification_indicator=noise)
                    writer=csv.DictWriter(stream,fieldnames=row.keys())
                    if new:writer.writeheader()
                    writer.writerow(row)
            extrap=[(4*ratios[1]-ratios[0])/3,(4*ratios[2]-ratios[1])/3];by_cutoff[cutoff]=extrap
            summaries.append(dict(polarization=pol,cutoff=cutoff,R=ratios,extrapolations=extrap,
                                   perturbative=reference['kappa_real'],tolerance=tolerance))
            save(WORK/'floquet_extrapolations.json',summaries)
            check('floquet_checks',f'{pol}_M{cutoff}','consecutive_extrapolations',abs(extrap[1]-extrap[0]),tolerance)
        check('floquet_checks',pol,'M1_vs_M2_final',abs(by_cutoff[1][-1]-by_cutoff[2][-1]),tolerance)
        target=reference['kappa_real'] if 'circular' in pol else 0.
        check('floquet_checks',pol,'M2_vs_perturbative',abs(by_cutoff[2][-1]-target),tolerance)
    assert solves==36
    save(WORK/'FLOQUET_COMPLETE.json',dict(status='PASS',finite_field_eigensolves=solves,utc=utc()))
    save(WORK/'metrics.json',dict(task_id=TASK,status='READY_FOR_REVIEW',primary_cases=24,
        floquet_eigensolves=solves,representation_kind='finite_sample_total',source_answer_consulted=False,
        numerical_only=True,bulk_formula_claim=False,regression_or_training=False))
    print('36 independent finite-field Floquet solves and all prescribed comparisons passed')


def main():
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['prepare','primary','floquet'])
    args=parser.parse_args()
    try:globals()[args.stage]()
    except Exception:
        out=Path(os.environ.get('QGEOM_OUTPUT_DIR',str(WORK)))
        (out/'failure_traceback.txt').write_text(traceback.format_exc(),encoding='utf-8')
        raise

if __name__=='__main__':main()
