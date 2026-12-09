"""One frozen E3/E5 calibration; run only through the accounted task worker."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import sys
import numpy as np
import scipy
from qgeom.benchmarks.harmonic_models import hamiltonian_derivative, hamiltonian_jets
from qgeom.observables.harmonic_current import highest_harmonic_current, lehmann_highest_harmonics
from qgeom.validation.harmonic_floquet import finite_field_harmonics

ROOT=Path(__file__).resolve().parents[1]
TASK='QGEOM_EFIELD35_PILOT_20261022'
assert os.environ.get('QGEOM_TASK_ID')==TASK and os.environ.get('QGEOM_ACCOUNTED_RUN')
OUT=Path(os.environ['QGEOM_OUTPUT_DIR'])
CONFIG=ROOT/'configs'/f'{TASK}.json'
cfg=json.loads(CONFIG.read_text(encoding='utf-8'))
freeze=json.loads((ROOT/'workflow/work'/TASK/'PLAN_FREEZE.json').read_text(encoding='utf-8'))
assert hashlib.sha256(CONFIG.read_bytes()).hexdigest()==freeze['config_sha256']
gate=cfg['gates']
metrics=dict(task_id=TASK,status='RUNNING',checks=[],pointwise=[],bz=[],floquet=[],summary={},
             versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()))


def save(name,data):
    (OUT/name).write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def check(name,error,limit):
    error=float(error);limit=float(limit)
    passed=bool(np.isfinite(error) and error<=limit)
    metrics['checks'].append(dict(name=name,error=error,limit=limit,passed=passed))
    if not passed:
        metrics['status']='FAILED_REQUIRED_CHECK';save('metrics.json',metrics)
        save('STOP.json',metrics['checks'][-1])
        print('FAILED',metrics['checks'][-1],flush=True)
        raise SystemExit(1)


def pair(z):return [float(complex(z).real),float(complex(z).imag)]


def audit(result,label):
    for key,limit in [('equation_relative_residuals',gate['equation']),('trace_errors',gate['trace']),
                      ('projector_coefficient_errors',gate['purity'])]:
        check(label+'/'+key,np.max(result[key]),limit)


def reference(model,k,w,a,refined=False):
    options=cfg['floquet']
    r=finite_field_harmonics(lambda p:hamiltonian_derivative(model,p),
        lambda p:-hamiltonian_derivative(model,p,1),np.asarray([k]),w,a,
        cutoff=options['refined_cutoff' if refined else 'cutoff'],
        time_samples=options['refined_time_samples' if refined else 'time_samples'],
        harmonics=tuple(cfg['reported_harmonics']))
    record=dict(model=model['id'],k=k,frequency=w,amplitude=a,refined=refined,
      tracking_pass=r['tracking_pass'],occupied_overlap=r['occupied_overlap'],
      assignment_margin=r['assignment_margin'],eigen_residual=r['eigen_residual'],
      sideband_edge_weight=r['sideband_edge_weight'],norm_error=r['norm_error'],
      harmonics={str(n):pair(v) for n,v in (r['harmonics'] or {}).items()})
    metrics['floquet'].append(record)
    save('floquet_progress.json',metrics['floquet'])
    label=f"floquet/{model['id']}/{k}/{w}/{a}/{refined}"
    check(label+'/tracking',0 if r['tracking_pass'] else 1,0)
    for name,key in [('eigen_residual','floquet_eigen'),('sideband_edge_weight','floquet_edge'),('norm_error','floquet_norm')]:
        check(label+'/'+name,r[name],gate[key])
    return r['harmonics']


def main():
    cases=[];raw=[];currents=[];conductivities=[];sectors=[]
    u=np.asarray([[1,1j],[1j,1]])/np.sqrt(2)
    for model in cfg['models']:
        # A global lower bound uses d_z alone and holds for all k, not just samples.
        dz_lower=model['constant'][3]-sum(abs(t['cos'][3])+abs(t['sin'][3]) for t in model['terms'])
        check(model['id']+'/global_off_resonance',5*max(cfg['frequencies']),2*dz_lower-1e-8)
        for w in cfg['frequencies']:
            for k in cfg['anchors']:
                h=hamiltonian_jets(model,[k]);r=highest_harmonic_current(h,w)
                label=f"point/{model['id']}/{w}/{k}"
                audit(r,label)
                entry=lehmann_highest_harmonics(h,w)
                check(label+'/lehmann',np.max(abs(entry-r['vector_potential_coefficients'])),gate['lehmann_absolute'])
                rotated=highest_harmonic_current(np.asarray([u@v@u.conj().T for v in h]),w)
                check(label+'/unitary',np.max(abs(rotated['conductivity']-r['conductivity'])),
                      gate['unitary_absolute']+gate['unitary_relative']*np.max(abs(r['conductivity'])))
                metrics['pointwise'].append(dict(model=model['id'],frequency=w,k=k,gap=r['gap'],
                  A_coefficients=[pair(v) for v in r['vector_potential_coefficients']],
                  conductivity=[pair(v) for v in r['conductivity']]))
                cases.append((model,k,w,r));raw.append(h);currents.append(r['vector_potential_coefficients'])
                conductivities.append(r['conductivity']);sectors.append(r['current_contact_sectors'])
    np.savez_compressed(OUT/'pointwise_predictions.npz',hamiltonian_derivatives=raw,
      vector_potential_coefficients=currents,conductivity=conductivities,current_contact_sectors=sectors)
    save('prediction_freeze.json',dict(config_sha256=freeze['config_sha256'],
      predictions_sha256=hashlib.sha256((OUT/'pointwise_predictions.npz').read_bytes()).hexdigest(),
      all_pointwise_predictions_saved_before_finite_field_reference=True))
    print('Frozen 12 pointwise predictions; primary algebraic checks passed.',flush=True)

    bz_values={};bz_raw={}
    for model in cfg['models']:
        for w in cfg['frequencies']:
            for ngrid in cfg['bz_grids']:
                ks=2*np.pi*np.arange(ngrid)/ngrid-np.pi
                responses=[]
                for k in ks:
                    r=highest_harmonic_current(hamiltonian_jets(model,[k]),w)
                    responses.append(r['conductivity'])
                responses=np.asarray(responses)
                value=responses.mean(axis=0)
                key=f"{model['id']}_{w}_{ngrid}";bz_raw[key]=responses
                bz_values[(model['id'],w,ngrid)]=value
                metrics['bz'].append(dict(model=model['id'],frequency=w,grid=ngrid,
                  conductivity=[pair(z) for z in value]))
                if model['inversion']:
                    check(key+'/inversion_even',np.max(abs(value[[1,3]])),gate['inversion_even'])
            coarse=bz_values[(model['id'],w,cfg['bz_grids'][0])]
            fine=bz_values[(model['id'],w,cfg['bz_grids'][1])]
            for n in cfg['reported_harmonics']:
                check(f"bz/{model['id']}/{w}/n{n}",abs(coarse[n-1]-fine[n-1]),
                      gate['bz_absolute']+gate['bz_relative']*abs(fine[n-1]))
        # Static uniform A is a shift of an entirely filled periodic band.
        for shift in [0.,.17]:
            values=[]
            for k in 2*np.pi*np.arange(64)/64-np.pi+shift:
                h=hamiltonian_derivative(model,[k]);_,v=np.linalg.eigh(h)
                values.append(-np.vdot(v[:,0],hamiltonian_derivative(model,[k],1)@v[:,0]))
            check(f"static/{model['id']}/{shift}",abs(np.mean(values)),gate['static_current'])
    np.savez_compressed(OUT/'bz_responses.npz',**bz_raw)
    for n in [3,5]:
        magnitude=max(abs(v[n-1]) for (m,w,g),v in bz_values.items() if g==64)
        check(f'nonzero_BZ_n{n}',gate['nonzero_conductivity'],magnitude)
    print('32/64-point BZ, nonzero odd signals and symmetry controls passed.',flush=True)

    amplitude_errors={n:[] for n in cfg['reported_harmonics']}
    extrap_errors={n:[] for n in cfg['reported_harmonics']}
    refinements={n:[] for n in cfg['reported_harmonics']}
    for index,(model,k,w,prediction) in enumerate(cases):
        measured=[reference(model,k,w,a) for a in cfg['amplitudes']]
        # A separate larger sideband/time-grid check at the smallest amplitude.
        small=cfg['amplitudes'][-1]
        refined=reference(model,k,w,small,refined=True)
        amplitudes=np.asarray(cfg['amplitudes'])
        for n in cfg['reported_harmonics']:
            ratios=np.asarray([r[n]/a**n for r,a in zip(measured,amplitudes)])
            truth=prediction['vector_potential_coefficients'][n]
            scale=max(abs(truth),gate['floquet_absolute'])
            errors=abs(ratios-truth)/scale
            amplitude_errors[n].append(errors)
            # Rescale abscissa for the fixed three-point polynomial solve.
            x=(amplitudes/amplitudes.max())**2
            intercept=np.linalg.solve(np.stack([np.ones(3),x,x*x],axis=1),ratios)[0]
            err=abs(intercept-truth)
            extrap_errors[n].append(float(err/scale))
            check(f'finite_field/{index}/n{n}',err,
                  gate['floquet_absolute']+gate['floquet_relative'][str(n)]*abs(truth))
            refinement=abs(refined[n]/small**n-ratios[-1])
            refinements[n].append(float(refinement/scale))
            check(f'floquet_refinement/{index}/n{n}',refinement,
                  gate['refinement_absolute']+gate['refinement_relative']*abs(truth))
            metrics['pointwise'][index].setdefault('finite_field_comparison',{})[str(n)]=dict(
              extrapolated_A_coefficient=pair(intercept),absolute_error=float(err),
              relative_with_absolute_floor=float(err/scale),
              amplitude_ratios=[pair(z) for z in ratios],refinement_absolute=float(refinement))
        save('metrics_progress.json',metrics)
        print(f'Finite-field case {index+1}/{len(cases)} passed.',flush=True)

    metrics['summary']=dict(pointwise_cases=len(cases),floquet_eigensolves=len(metrics['floquet']),
      bz_blocks=len(metrics['bz']),
      worst_extrapolated_relative_with_absolute_floor={str(n):max(extrap_errors[n]) for n in extrap_errors},
      worst_floquet_refinement_relative_with_absolute_floor={str(n):max(refinements[n]) for n in refinements},
      max_BZ_conductivity={str(n):float(max(abs(v[n-1]) for (m,w,g),v in bz_values.items() if g==64)) for n in [3,5]},
      geometry_formula_learned=False)
    metrics['status']='PASS';save('metrics.json',metrics)
    save('source_manifest.json',{name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in freeze['source_sha256']})
    if importlib.util.find_spec('matplotlib') is not None:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        metrics['versions']['matplotlib']=matplotlib.__version__
        fig,axes=plt.subplots(1,2,figsize=(10,4))
        for n,color in [(3,'#2676b8'),(5,'#ce7134')]:
            y=np.max(np.asarray(amplitude_errors[n]),axis=0)
            axes[0].loglog(cfg['amplitudes'],y,'o-',label=f'{n}th harmonic',color=color)
            vals=[abs(bz_values[(m['id'],.31,64)][n-1]) for m in cfg['models']]
            axes[1].plot(range(3),vals,'o-',label=f'order E^{n}',color=color)
        axes[0].set(xlabel='Positive-frequency A amplitude a',ylabel='Worst normalized coefficient error',
                    title='Direct finite field vs leading coefficient')
        axes[1].set(xticks=range(3),xticklabels=['F1','F2','F3'],yscale='log',
                    ylabel='|BZ-averaged conductivity| (natural units)',title='Nonzero optical response at omega=0.31')
        for ax in axes:ax.legend();ax.grid(True,alpha=.25)
        fig.tight_layout();fig.savefig(OUT/'harmonic_validation.png',dpi=180);fig.savefig(OUT/'harmonic_validation.pdf')
        plt.close(fig)
    save('metrics.json',metrics)
    print(json.dumps(dict(status=metrics['status'],checks=len(metrics['checks']),summary=metrics['summary']),indent=2),flush=True)


if __name__=='__main__':main()
