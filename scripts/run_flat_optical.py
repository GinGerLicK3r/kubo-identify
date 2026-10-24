"""Frozen construction-informed E3/E5 geometry regression; all numerics accounted."""
import hashlib
import json
import os
from pathlib import Path
import platform
from fractions import Fraction
import numpy as np
from qgeom.benchmarks.flat_optical_geometry import (
    flat_hamiltonian,flat_current,flat_hamiltonian_jets,projector_geometry_from_jets)
from qgeom.observables.harmonic_current import highest_harmonic_current
from qgeom.validation.harmonic_floquet import finite_field_harmonics

TASK='QGEOM_FLAT_E5_DISCOVERY_20261023'
ROOT=Path(__file__).resolve().parents[1]
assert os.environ.get('QGEOM_TASK_ID')==TASK and os.environ.get('QGEOM_ACCOUNTED_RUN')
OUT=Path(os.environ['QGEOM_OUTPUT_DIR'])
CONFIG=json.loads((ROOT/'configs'/f'{TASK}.json').read_text(encoding='utf-8'))
CHECKS=[]
RECORDS=[]

def save(name,value):
    (OUT/name).write_text(json.dumps(value,indent=2,allow_nan=False,default=lambda x:x.tolist())+'\n',encoding='utf-8')

def check(name,value,limit):
    CHECKS.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(value<=limit)))

def error(actual,predicted,floor=1e-8):
    return float(np.linalg.norm(actual-predicted)/max(np.linalg.norm(actual),floor))

def sample(model,ratios,grid,tag=None,gap=None):
    gap=model['gap'] if gap is None else gap
    k=-np.pi+2*np.pi*np.arange(grid)/grid
    jets=flat_hamiltonian_jets(model,k[:,None],gap)
    geo=[projector_geometry_from_jets(jets[:,j]) for j in range(grid)]
    g=np.array([x['g'] for x in geo]);q=np.array([x['Q'] for x in geo])
    r=np.array([x['R'] for x in geo]);gp=np.array([x['gprime'] for x in geo])
    features={3:np.mean([g*g,q],axis=1),5:np.mean([g**3,g*q,gp*gp,r],axis=1)}
    sigma=[];residual=0.;purity=0.;traces=0.
    for ratio in ratios:
        responses=[]
        for j in range(grid):
            result=highest_harmonic_current(jets[:,j],gap*ratio)
            responses.append(result['conductivity'])
            residual=max(residual,float(np.max(result['equation_relative_residuals'])))
            purity=max(purity,float(np.max(result['projector_coefficient_errors'])))
            traces=max(traces,float(np.max(result['trace_errors'])))
        sigma.append(np.mean(responses,axis=0))
    sigma=np.asarray(sigma)
    identifier=tag or model['id']
    np.savez_compressed(OUT/f'{identifier}_N{grid}.npz',k=k,geometry=np.array([[x[v] for v in
        ['g','Q','R','gprime','pseudoscalar']] for x in geo]),ratios=ratios,gap=gap,
        conductivity=sigma,geometry3=features[3],geometry5=features[5])
    record=dict(model=identifier,grid=grid,gap=gap,ratios=ratios,
        geometry3=features[3].tolist(),geometry5=features[5].tolist(),
        mean_pseudoscalar=float(np.mean([x['pseudoscalar'] for x in geo])),
        conductivity=[[[float(z.real),float(z.imag)] for z in row] for row in sigma])
    RECORDS.append(record);save('progress_records.json',RECORDS)
    check(identifier+':equation',residual,CONFIG['gates']['equation'])
    check(identifier+':purity',purity,CONFIG['gates']['purity'])
    check(identifier+':trace',traces,CONFIG['gates']['trace'])
    check(identifier+':E3 real leakage',error(sigma[:,2],1j*sigma[:,2].imag),CONFIG['gates']['response'])
    print('saved',identifier,grid,flush=True)
    return dict(features=features,sigma=sigma,ratios=np.array(ratios),gap=gap,id=identifier,
                chi=record['mean_pseudoscalar'])

def design(data,n):
    rows=[];labels=[]
    for item in data:
        for j,ratio in enumerate(item['ratios']):
            denominator=np.prod([1-(l*ratio)**2 for l in range(1,n+1)])
            spectral=np.array([ratio**(2*p+1)/denominator for p in range((n+1)//2)])
            rows.append(np.outer(item['features'][n],spectral).ravel())
            labels.append(item['sigma'][j,n-1].imag*item['gap']**(n-1))
    return np.array(rows),np.array(labels)

def fit(x,y):
    scale=np.sqrt(np.mean(x*x,axis=0));z=x/scale
    a,_,rank,s=np.linalg.lstsq(z,y,rcond=1e-12)
    return a/scale,dict(rank=int(rank),columns=x.shape[1],condition=float(s[0]/s[-1]),singular_values=s.tolist())

def chirality_design(data):
    x=[];y=[];normalization=[]
    for item in data:
        for j,r in enumerate(item['ratios']):
            denominator=np.prod([1-(l*r)**2 for l in range(1,6)])
            x.append([item['chi']*r**(2*p)/denominator for p in range(3)])
            y.append(item['sigma'][j,4].real*item['gap']**4)
            normalization.append(abs(item['sigma'][j,4])*item['gap']**4)
    return np.array(x),np.array(y),np.array(normalization)

def main():
    train=[sample(m,CONFIG['ratios']['train'],64) for m in CONFIG['models'] if m['split']=='train']
    val=[sample(m,CONFIG['ratios']['validation'],64) for m in CONFIG['models'] if m['split']=='validation']
    fits={};coefficients={};restricted={}
    for n in (3,5):
        x,y=design(train,n);v,vy=design(val,n)
        coef,diagnostic=fit(x,y)
        rational=np.array([float(Fraction(float(c)).limit_denominator(16)) for c in coef])
        rational_ok=bool(np.max(abs(coef-rational))<CONFIG['gates']['rational_distance'] and
                         error(vy,v@rational)<=CONFIG['gates']['response'])
        selected=rational if rational_ok else coef
        coefficients[n]=selected
        # The nested ablation omits the metric-gradient term at fifth order;
        # the third-order ablation keeps the metric square only.
        keep=[0,1] if n==3 else [0,1,2,3,4,5,9,10,11]
        small,small_diag=fit(x[:,keep],y)
        ablated=np.zeros_like(coef);ablated[keep]=small;restricted[n]=ablated
        fits[str(n)]=dict(full=diagnostic,coefficients_raw=coef.reshape(-1,(n+1)//2).tolist(),
            coefficients_frozen=selected.reshape(-1,(n+1)//2).tolist(),
            rationalized=rational_ok,rational_distance=float(np.max(abs(coef-rational))),
            train_relative=error(y,x@selected),validation_relative=error(vy,v@selected),
            ablation_train_relative=error(y,x@ablated),ablation_validation_relative=error(vy,v@ablated),
            ablation_coefficients=ablated.tolist(),ablation_diagnostics=small_diag)
        check(f'E{n}:rank deficiency',x.shape[1]-diagnostic['rank'],0)
        check(f'E{n}:condition',diagnostic['condition'],CONFIG['gates']['condition'])
        check(f'E{n}:training',error(y,x@selected),CONFIG['gates']['response'])
        check(f'E{n}:validation',error(vy,v@selected),CONFIG['gates']['response'])
    cx,cy,cn=chirality_design(train);cv,cvy,cvn=chirality_design(val)
    chirality,cdiag=fit(cx,cy)
    crational=np.array([float(Fraction(float(c)).limit_denominator(16)) for c in chirality])
    cerror=lambda y,p,n:float(np.linalg.norm(y-p)/max(np.linalg.norm(n),1e-8))
    crational_ok=bool(np.max(abs(chirality-crational))<CONFIG['gates']['rational_distance'] and
        cerror(cvy,cv@crational,cvn)<=CONFIG['gates']['response'])
    craw=chirality.copy()
    if crational_ok:chirality=crational
    fits['chirality']=dict(coefficients_raw=craw.tolist(),coefficients_frozen=chirality.tolist(),
        rationalized=crational_ok,diagnostics=cdiag,train_relative=cerror(cy,cx@chirality,cn),
        validation_relative=cerror(cvy,cv@chirality,cvn),
        validation_real_fraction=float(np.linalg.norm(cvy)/max(np.linalg.norm(cvn),1e-8)))
    check('chirality:rank deficiency',3-cdiag['rank'],0)
    check('chirality:training',cerror(cy,cx@chirality,cn),CONFIG['gates']['response'])
    check('chirality:validation',cerror(cvy,cv@chirality,cvn),CONFIG['gates']['response'])
    # This file is written BEFORE evaluating any held-out response.
    save('FIT_FREEZE_BEFORE_HELDOUT.json',dict(fits=fits,coefficient_source='train only; validation checks fixed rationalization',
         heldout_labels_evaluated=False,config_sha256=hashlib.sha256((ROOT/'configs'/f'{TASK}.json').read_bytes()).hexdigest()))
    held_models=[m for m in CONFIG['models'] if m['split']=='test']
    held=[sample(m,CONFIG['ratios']['test'],64) for m in held_models]
    fine=[sample(m,CONFIG['ratios']['test'],128) for m in held_models]
    cx,cy,cn=chirality_design(fine)
    fits['chirality'].update(test_relative=cerror(cy,cx@chirality,cn),
        test_real_fraction=float(np.linalg.norm(cy)/max(np.linalg.norm(cn),1e-8)))
    check('chirality:heldout',cerror(cy,cx@chirality,cn),CONFIG['gates']['response'])
    for n in (3,5):
        x,y=design(held,n);xf,yf=design(fine,n)
        fits[str(n)].update(test_relative=error(y,x@coefficients[n]),
            test_refined_relative=error(yf,xf@coefficients[n]),
            test_worst_case_relative=float(np.max(abs(yf-xf@coefficients[n])/np.maximum(abs(yf),1e-8))),
            ablation_test_relative=error(yf,xf@restricted[n]),grid_relative=error(yf,y))
        check(f'E{n}:heldout',error(yf,xf@coefficients[n]),CONFIG['gates']['response'])
        check(f'E{n}:grid',error(yf,y),CONFIG['gates']['grid'])
    # Fixed gap-scaling and complex-conjugation controls on one held-out model.
    base=held[0];model=held_models[0]
    scaled=sample(model,CONFIG['ratios']['test'],64,tag='gap_scaled',gap=2*model['gap'])
    mirror=dict(model,phi0=-model.get('phi0',0),winding=-model['winding'],
        phi_cos=[-x for x in model.get('phi_cos',[])],phi_sin=[-x for x in model.get('phi_sin',[])])
    reflected=sample(mirror,CONFIG['ratios']['test'],64,tag='complex_conjugated')
    for n in (3,5):
        check(f'E{n}:gap scaling',error(base['sigma'][:,n-1],scaled['sigma'][:,n-1]*2**(n-1)),CONFIG['gates']['response'])
        check(f'E{n}:complex conjugation',error(-base['sigma'][:,n-1].conj(),reflected['sigma'][:,n-1]),CONFIG['gates']['response'])
    # Direct finite-field callbacks are independent of Taylor-jet arithmetic.
    floquet=[]
    for model in held_models:
        gap=model['gap'];omega=gap*CONFIG['floquet']['ratio'];k=CONFIG['floquet']['k']
        target=highest_harmonic_current(flat_hamiltonian_jets(model,k,gap),omega)['vector_potential_coefficients']
        estimates={3:[],5:[]}
        for amplitude in CONFIG['floquet']['amplitudes']:
            f=finite_field_harmonics(lambda p:flat_hamiltonian(model,p,gap),lambda p:flat_current(model,p,gap),
                np.array([k]),omega,amplitude,cutoff=9,time_samples=192,harmonics=(3,5))
            row=dict(model=model['id'],amplitude=amplitude,
                     diagnostics={key:value for key,value in f.items() if key!='harmonics'})
            check(model['id']+':Floquet tracking',int(not f['tracking_pass']),0)
            for key,limit in [('eigen_residual',1e-11),('norm_error',1e-7),('sideband_edge_weight',1e-10)]:
                check(model['id']+':Floquet '+key,f[key],limit)
            if not f['tracking_pass']:
                floquet.append(row)
                continue
            for n in (3,5):
                value=f['harmonics'][n]/amplitude**n
                estimates[n].append(value);row[str(n)]=[float(value.real),float(value.imag)]
            floquet.append(row)
        refined=finite_field_harmonics(lambda p:flat_hamiltonian(model,p,gap),lambda p:flat_current(model,p,gap),
            np.array([k]),omega,CONFIG['floquet']['amplitudes'][-1],cutoff=11,time_samples=256,harmonics=(3,5))
        check(model['id']+':refined Floquet tracking',int(not refined['tracking_pass']),0)
        for n in (3,5):
            if len(estimates[n])!=3 or not refined['tracking_pass']:continue
            refined_value=refined['harmonics'][n]/CONFIG['floquet']['amplitudes'][-1]**n
            check(model['id']+f':Floquet refinement E{n}',abs(refined_value-estimates[n][-1])/max(abs(refined_value),2e-7),1e-4)
            floquet.append(dict(model=model['id'],order=n,refined_value=[float(refined_value.real),float(refined_value.imag)],
                refined_diagnostics={key:value for key,value in refined.items() if key!='harmonics'}))
            extrap=np.polynomial.polynomial.polyfit(np.array(CONFIG['floquet']['amplitudes'])**2,estimates[n],2)[0]
            relative=abs(extrap-target[n])/max(abs(target[n]),2e-7)
            check(model['id']+f':Floquet E{n}',relative,CONFIG['gates']['floquet'])
            floquet.append(dict(model=model['id'],order=n,target=[float(target[n].real),float(target[n].imag)],
                extrapolated=[float(extrap.real),float(extrap.imag)],relative=float(relative)))
    # Plot only with the already installed dependency.
    plot_error=None
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig,axes=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
        for ax,n in zip(axes,(3,5)):
            x,y=design(fine,n);pred=x@coefficients[n]
            ax.scatter(y,pred,label='Full geometric basis',s=42)
            ax.scatter(y,x@restricted[n],marker='x',label='Restricted basis',s=42)
            lo=min(y.min(),pred.min());hi=max(y.max(),pred.max())
            ax.plot([lo,hi],[lo,hi],'k--',lw=1)
            ax.set(xlabel='Independent response',ylabel='Frozen prediction',title=f'E{n}: held-out textures / frequencies')
            ax.legend(fontsize=8)
        fig.suptitle('Dimensionless integrated conductivity: gap^(n-1) Im(sigma_n)')
        fig.savefig(OUT/'heldout_prediction.png',dpi=160);fig.savefig(OUT/'heldout_prediction.pdf');plt.close(fig)
    except ImportError as exc:plot_error=str(exc)
    save('floquet.json',floquet)
    metrics=dict(task_id=TASK,status='PASS' if all(x['passed'] for x in CHECKS) else 'FAIL',
        fits=fits,checks=CHECKS,failed_checks=[x for x in CHECKS if not x['passed']],
        records=RECORDS,versions=dict(python=platform.python_version(),numpy=np.__version__),
        plot_error=plot_error,information_regime='construction-informed finite-dictionary least squares; no neural training',
        heldout_freeze_sha256=hashlib.sha256((OUT/'FIT_FREEZE_BEFORE_HELDOUT.json').read_bytes()).hexdigest())
    save('metrics.json',metrics)
    print(json.dumps(dict(status=metrics['status'],fits=fits,failed_checks=metrics['failed_checks']),indent=2),flush=True)
    return 0 if metrics['status']=='PASS' else 1

if __name__=='__main__':raise SystemExit(main())
