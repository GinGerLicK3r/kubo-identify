"""Tiny accounted calibration; no discovery/fitting or final-answer comparison."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import traceback
import sys
from datetime import datetime, timezone
import numpy as np
from qgeom.core.model import PointState
from qgeom.core.quadrature import EnergyQuadrature
from qgeom.observables.nonlinear_dc import quadratic_dc_at_energy, retarded_green, spectral_density
from .models import controls, momentum_grid
from .observable import configured_observable

ROOT=Path(__file__).resolve().parents[4]
TASK='ULRICH_NLHE_KUBO_T001'


def save_json(path,value):
    path.write_text(json.dumps(value,indent=2)+'\n',encoding='utf-8')


def record(out,name,row):
    path=out/(name+'.csv')
    exists=path.exists()
    with path.open('a',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(row))
        if not exists: writer.writeheader()
        writer.writerow(row)


def require(passed,message):
    if not passed: raise RuntimeError(message)


def residual(u,v,rtol=1e-10,atol=1e-11):
    u,v=np.asarray(u),np.asarray(v)
    error=u-v
    rel=float(np.linalg.norm(error.ravel())/max(np.linalg.norm(u.ravel()),np.linalg.norm(v.ravel()),1e-11))
    absolute=float(np.max(np.abs(error)))
    return dict(relative_error=rel,absolute_error=absolute,passed=bool(rel<=rtol or absolute<=atol))


def vertices(model,k,b=0,c=0):
    return (model.hamiltonian(k,{}),model.derivative(k,1,{}),model.derivative(k,b,{}),
            model.derivative(k,c,{}),model.second_derivative(k,b,c,{}))


def eigenbasis_diagnostic(matrices,mu,gamma):
    """Independent scalar index sums and eigenprojector resolvent reconstruction."""
    shape=matrices[0].shape[:-2]
    flat=[m.reshape(-1,m.shape[-1],m.shape[-1]) for m in matrices]
    labels=[];resolvents=[]
    for h,ha,hb,hc,hbc in zip(*flat):
        eps,u=np.linalg.eigh(h)
        ha,hb,hc,hbc=[u.conj().T@m@u for m in (ha,hb,hc,hbc)]
        g=1/(mu-eps+1j*gamma)
        spectral=gamma/(np.pi*((mu-eps)**2+gamma**2))
        value=0j
        for i in range(len(eps)):
            for j in range(len(eps)):
                contact=hbc[j,i]
                for l in range(len(eps)):
                    contact+=hb[j,l]*g[l]*hc[l,i]+hc[j,l]*g[l]*hb[l,i]
                value+=spectral[i]*ha[i,j]*(-g[j]**2)*contact
        labels.append(value.real)
        resolvents.append(sum(g[i]*np.outer(u[:,i],u[:,i].conj()) for i in range(len(eps))))
    return np.asarray(labels).reshape(shape),np.asarray(resolvents).reshape(matrices[0].shape)


def check_derivative(out,model_id,name,truth,approximate,steps):
    previous=None
    for step in steps:
        actual=approximate(step)
        error=residual(actual,truth)
        norm=float(np.linalg.norm((actual-truth).ravel()))
        ratio=None if previous is None else previous/max(norm,1e-30)
        # The two fixed central differences must show second-order error decay.
        passed=bool(np.isfinite(norm) and (ratio is None or 2.8<=ratio<=5.2))
        record(out,'derivative_checks',dict(model=model_id,derivative=name,step=step,
            relative_error=error['relative_error'],absolute_error=error['absolute_error'],
            error_norm=norm,coarse_to_fine_ratio=ratio,passed=passed))
        require(passed,'G3: missing second-order trend '+model_id+' '+name)
        previous=norm


def pilot(config,freeze,out):
    models=controls(config)
    points=np.asarray(freeze['fixed_k_points'])
    gamma=config['base_gamma']
    mu_by_id={m['id']:m['mus'] for m in config['calibration_models']}
    mu_by_id['UI']=[config['inversion_null_model']['mu']]
    grids={}
    # Operator/eigensystem gates precede every response calculation.
    for name,model in models.items():
        for n in config['grid_N']:
            k=momentum_grid(n)
            h,hx,hy,hxx=(model.hamiltonian(k,{}),model.derivative(k,0,{}),model.derivative(k,1,{}),model.second_derivative(k,0,0,{}))
            herm=max(float(np.max(np.abs(a-a.swapaxes(-1,-2).conj()))) for a in (h,hx,hy,hxx))
            eps,u=np.linalg.eigh(h)
            eigen=float(np.max(np.abs(h@u-u*eps[...,None,:])))
            gap=float(np.min(eps[...,1]-eps[...,0]))
            passed=bool(herm<=1e-11 and eigen<=1e-10 and gap>0 and np.isfinite(gap))
            record(out,'operator_checks',dict(model=name,N=n,H_Hx_Hy_Hxx_hermiticity=herm,eigenpair_residual=eigen,minimum_gap=gap,passed=passed))
            require(passed,'G1 operator check failed '+name)
            grids[name,n]=(k,(h,hy,hx,hx,hxx),gap)
    for name,model in models.items():
        v=vertices(model,points)
        h,ha,hb,hc,hbc=v
        for mu in mu_by_id[name]:
            y=quadratic_dc_at_energy(*v,energy=0,chemical_potential=mu,gamma=gamma)
            reference,projector_gr=eigenbasis_diagnostic(v,mu,gamma)
            label_error=residual(y,reference)
            gr=retarded_green(h,0,mu,gamma)
            green_error=residual(gr,projector_gr)
            record(out,'matrix_backend_comparison',dict(model=name,mu=mu,gamma=gamma,component='y;xx',
                **label_error,resolvent_relative_error=green_error['relative_error'],resolvent_absolute_error=green_error['absolute_error']))
            require(label_error['passed'] and green_error['passed'],'G2 independent backend failed '+name)
            # Literal printed main spectral matrix is a diagnostic, never production.
            ga=np.linalg.inv((mu-1j*gamma)*np.eye(2)-h)
            literal=-np.pi*(gr-ga)/(2j)
            wrong_scale=np.trace(literal@ha@(-gr@gr)@(hb@gr@hc+hc@gr@hb+hbc),axis1=-2,axis2=-1).real
            scaling=residual(wrong_scale,np.pi**2*y)
            record(out,'normalization_diagnostic',dict(model=name,mu=mu,expected_factor=float(np.pi**2),
                normalized_norm=float(np.linalg.norm(y)),literal_norm=float(np.linalg.norm(wrong_scale)),**scaling))
            require(scaling['passed'],'G0 normalization scaling diagnostic failed')
        mu=mu_by_id[name][0]
        gr=retarded_green(h,0,mu,gamma)
        check_derivative(out,name,'dGR_depsilon',-gr@gr,
            lambda step:(retarded_green(h,step,mu,gamma)-retarded_green(h,-step,mu,gamma))/(2*step),freeze['epsilon_steps'])
        direction=np.array([1.,0.])
        check_derivative(out,name,'Hxx_from_Hx',hbc,
            lambda step:(model.derivative(points+step*direction,0,{})-model.derivative(points-step*direction,0,{}))/(2*step),freeze['momentum_steps'])
        # Distinct inputs and the repeated-input multiplicity are checked separately.
        xy=vertices(model,points,0,1)
        yx=vertices(model,points,1,0)
        kw=dict(energy=0,chemical_potential=mu,gamma=gamma)
        distinct=residual(quadratic_dc_at_energy(*xy,**kw),quadratic_dc_at_energy(*yx,**kw))
        record(out,'contact_exchange_tests',dict(model=name,control='distinct_x_y_exchange',**distinct))
        require(distinct['passed'],'G4 exchange failed')
        explicit=np.trace(spectral_density(gr)@ha@(-gr@gr)@(2*hb@gr@hb+hbc),axis1=-2,axis2=-1).real
        equal=residual(quadratic_dc_at_energy(*v,**kw),explicit)
        record(out,'contact_exchange_tests',dict(model=name,control='equal_x_x_factor_two_and_single_contact',**equal))
        require(equal['passed'],'G4 repeated-input multiplicity failed')
        # A fixed momentum-independent complex U(2), not a k-dependent basis gauge.
        u=np.asarray(freeze['unitary_real'])+1j*np.asarray(freeze['unitary_imag'])
        transformed=[u.conj().T@m@u for m in v]
        unitary=residual(quadratic_dc_at_energy(*v,**kw),quadratic_dc_at_energy(*transformed,**kw))
        shifted=[h+freeze['energy_zero_shift']*np.eye(2),ha,hb,hc,hbc]
        shifted_y=quadratic_dc_at_energy(*shifted,energy=0,chemical_potential=mu+freeze['energy_zero_shift'],gamma=gamma)
        energy_shift=residual(quadratic_dc_at_energy(*v,**kw),shifted_y)
        for control,result in [('constant_orbital_U2',unitary),('common_energy_zero_shift',energy_shift)]:
            record(out,'covariance_checks',dict(model=name,control=control,**result))
            require(result['passed'],'G5 covariance failed '+control)
    # Only after G1-G5 pass, evaluate the predeclared small BZ grids.
    stats=[];saved={};active_scale={}
    for name in ('U1','U2','UI'):
        model=models[name]
        for n in config['grid_N']:
            k,v,gap=grids[name,n]
            saved[f'k_N{n}']=k
            for mu in mu_by_id[name]:
                obs=configured_observable(config,mu)
                state=PointState(k,{},name,'calibration')
                y=obs.evaluate_pointwise(model,state,{})
                require(np.isfinite(y).all(),'Nonfinite BZ label')
                row=dict(model=name,N=n,mu=mu,gamma=gamma,T=0.,mean=float(y.mean()),maximum_absolute=float(np.max(np.abs(y))),
                         minimum=float(y.min()),maximum=float(y.max()),rms=float(np.sqrt(np.mean(y*y))),minimum_gap=gap)
                record(out,'raw_label_checks',row);stats.append(row)
                saved[f'{name}_N{n}_mu{mu}_g{gamma}']=y
                if name!='UI': active_scale[n]=max(active_scale.get(n,0.),row['maximum_absolute'])
                else:
                    bound=max(1e-11,1e-10*active_scale[n])
                    passed=bool(abs(row['mean'])<=bound)
                    record(out,'inversion_symmetry',dict(model=name,N=n,mean=row['mean'],pointwise_maximum=row['maximum_absolute'],
                        active_pointwise_scale=active_scale[n],normalized_integrated_residual=abs(row['mean'])/max(active_scale[n],1e-11),absolute_bound=bound,passed=passed))
                    require(passed,'G6 inversion-null failure')
    extra=config['extra_gamma_run'];name=extra['model_id'];n=extra['N'];mu=extra['mu'];g=extra['gamma']
    k,v,gap=grids[name,n]
    y=configured_observable(config,mu,gamma=g).evaluate_pointwise(models[name],PointState(k,{},name,'calibration'),{})
    row=dict(model=name,N=n,mu=mu,gamma=g,T=0.,mean=float(y.mean()),maximum_absolute=float(np.max(np.abs(y))),minimum=float(y.min()),
        maximum=float(y.max()),rms=float(np.sqrt(np.mean(y*y))),minimum_gap=gap)
    record(out,'raw_label_checks',row);stats.append(row);saved[f'{name}_N{n}_mu{mu}_g{g}']=y
    for name in ('U1','U2','UI'):
        for mu in mu_by_id[name]:
            first=next(r for r in stats if r['model']==name and r['mu']==mu and r['N']==12 and r['gamma']==gamma)
            second=next(r for r in stats if r['model']==name and r['mu']==mu and r['N']==20 and r['gamma']==gamma)
            record(out,'grid_diagnostics',dict(model=name,mu=mu,N_first=12,N_second=20,mean_first=first['mean'],mean_second=second['mean'],
                absolute_mean_change=abs(second['mean']-first['mean']),convergence_order_claimed=False))
    np.savez_compressed(out/'raw_labels.npz',**saved)
    save_json(out/'observable_metadata.json',configured_observable(config,-2.9).tensor_metadata())
    save_json(out/'results.json',dict(status='READY_FOR_REVIEW',scope='T0 raw-matrix correctness only',gates_G1_G6='PASSED',
        pilot_rows=len(stats),models_exposed=['U1','U2','UI'],no_geometric_answer_used=True,convergence_order_claimed=False))


def finite_temperature(config,freeze,out):
    prior=ROOT/'workflow/work'/TASK/'pilot-01/results.json'
    require(prior.exists() and json.loads(prior.read_text())['status']=='READY_FOR_REVIEW','T0 gates must pass first')
    p=config['finite_temperature_optional']
    model=controls(config)[p['model_id']]
    k=momentum_grid(p['N']);state=PointState(k,{},p['model_id'],'calibration')
    values={}
    for order in p['quadrature_orders']:
        q=EnergyQuadrature(order,*p['integral_range'])
        obs=configured_observable(config,p['mu'],gamma=p['gamma'],temperature=p['T'],quadrature=q)
        y=obs.evaluate_pointwise(model,state,{})
        require(np.isfinite(y).all(),'Nonfinite finite-T label')
        values[order]=y
        record(out,'finite_temperature_labels',dict(model=p['model_id'],N=p['N'],T=p['T'],mu=p['mu'],gamma=p['gamma'],order=order,
            mean=float(y.mean()),maximum_absolute=float(np.max(np.abs(y)))))
    result=None
    for a,b in [(64,96),(96,128)]:
        result=residual(values[a],values[b],rtol=1e-5,atol=1e-8)
        record(out,'finite_temperature_convergence',dict(order_first=a,order_second=b,**result))
    np.savez_compressed(out/'finite_temperature_labels.npz',**{f'GL{n}':a for n,a in values.items()})
    save_json(out/'results.json',dict(status='VALIDATED_FINITE_INTERVAL' if result['passed'] else 'FINITE_T_NOT_CONVERGED',
        required_comparison='GL96_vs_GL128',**result,
        interpretation='Finite T is not validated if convergence gate fails; retain T0 result and report limitation. No larger quadrature authorized.'))


def main():
    require(os.environ.get('QGEOM_TASK_ID')==TASK and bool(os.environ.get('QGEOM_ACCOUNTED_RUN')),'Use the accounted task runner')
    parser=argparse.ArgumentParser();parser.add_argument('phase',choices=['pilot','finite_temperature']);phase=parser.parse_args().phase
    out=Path(os.environ['QGEOM_OUTPUT_DIR'])
    save_json(out/'runtime_versions.json',dict(python=sys.version,numpy=np.__version__,executable=sys.executable))
    config_path=ROOT/'configs/ULRICH_NLHE_KUBO_T001.json'
    config=json.loads(config_path.read_text())
    freeze=json.loads((ROOT/'workflow/work'/TASK/'design_freeze.json').read_text())
    require(hashlib.sha256(config_path.read_bytes()).hexdigest()==freeze['config_sha256'],'Frozen config changed')
    for name,digest in freeze['executed_source_hashes'].items():
        require(hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,'Frozen executed source changed '+name)
    save_json(out/'exposure_register.json',dict(utc=datetime.now(timezone.utc).isoformat(),stage=phase,
        role='calibration_exposed',models=['U1','U2','UI'] if phase=='pilot' else ['U1'],new_final_holdouts=[],
        prior_final_holdouts_reused=False))
    try:
        {'pilot':pilot,'finite_temperature':finite_temperature}[phase](config,freeze,out)
    except Exception:
        save_json(out/'results.json',dict(status='FAILED',traceback=traceback.format_exc()))
        raise
    print((out/'results.json').read_text())


if __name__=='__main__': main()
