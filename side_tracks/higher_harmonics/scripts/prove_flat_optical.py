"""Accounted exact proof, with prior numerical fit read only after derivation."""
import hashlib
import json
import os
from pathlib import Path
import platform
import sympy as sp
from qgeom.discovery.curve_algebra import CurveAlgebra

TASK='QGEOM_FLAT_E5_ALGEBRA_20261024'
ROOT=Path(__file__).resolve().parents[1]
assert os.environ.get('QGEOM_TASK_ID')==TASK and os.environ.get('QGEOM_ACCOUNTED_RUN')
OUT=Path(os.environ['QGEOM_OUTPUT_DIR'])

def save(name,value):
    (OUT/name).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def main():
    a=CurveAlgebra();inv=a.invariants();currents,recurrence_checks=a.responses()
    checks=[dict(name=f'recurrence order {x["order"]}',passed=x['exact_zero']) for x in recurrence_checks]
    v,vp,vpp=a.symbols[:3];u,up=a.symbols[6:8]
    sx=sp.Matrix([[0,1],[1,0]]);sy=sp.Matrix([[0,-sp.I],[sp.I,0]]);sz=sp.diag(1,-1)
    p1=-v*sx/2
    p2=-(vp*sx+v*u*sy-v*v*sz)/2
    p3=-((vpp-v**3-v*u**2)*sx+(2*vp*u+v*up)*sy-3*v*vp*sz)/2
    direct=dict(g=sp.trace(p1*p1)/2,Q=sp.trace(p2*p2)/2,R=sp.trace(p3*p3)/2,
                gprime=sp.trace(p1*p2),chi=sp.im(sp.trace(p1*p2*p3)))
    checks.extend(dict(name='Pauli projector geometry '+name,passed=sp.expand(expr-a.expression(inv[name]))==0)
                  for name,expr in direct.items())
    bend=a.mul(a.power(a.variable(0),2),a.variable(6))
    regular_identity=a.add(inv['chi'],a.mul(inv['g'],a.derivative(bend)),
                          a.scale(a.mul(inv['gprime'],bend),-a.field(3)/2))
    checks.append(dict(name='division-free chirality identity',passed=not regular_identity))
    bases={3:{'g^2':a.power(inv['g'],2),'Q':inv['Q']},
           5:{'g^3':a.power(inv['g'],3),'g Q':a.mul(inv['g'],inv['Q']),
              '(gprime)^2':a.power(inv['gprime'],2),'R':inv['R'],'chi':inv['chi']}}
    results={}
    derived={}
    for n,basis in bases.items():
        result=a.decompose(currents[n],basis,n+1)
        derived[n]=result['coefficients']
        checks.append(dict(name=f'exact integrated response E{n}',passed=result['passed']))
        results[str(n)]=dict(coefficients={k:sp.sstr(v) for k,v in result['coefficients'].items()},
            coefficients_latex={k:sp.latex(v) for k,v in result['coefficients'].items()},
            local_current=sp.sstr(a.expression(currents[n])),
            total_derivative_certificate=sp.sstr(result['certificate']),
            certificate_convention='local current - geometric combination = d/dk(certificate)',
            normal_remainder=sp.sstr(result['normal_remainder']),
            certificate_remainder=sp.sstr(result['certificate_remainder']),diagnostics=result['diagnostics'])
        print('derived and certified order',n,flush=True)
    # No fit or response-data file has been opened before this saved derivation.
    save('DERIVATION_BEFORE_FIT_COMPARISON.json',dict(task_id=TASK,results=results,checks=checks,
         numerical_fit_read=False,arithmetic='exact Q(i)(r); formal differential jets; rational RREF'))
    old=ROOT/'workflow/outbox/QGEOM_FLAT_E5_DISCOVERY_20261023/metrics.json'
    prior=json.loads(old.read_text(encoding='utf-8'));r=a.r_symbol
    for n in (3,5):
        denominator=sp.prod(1-j*j*r*r for j in range(1,n+1))
        names=list(bases[n])[:2 if n==3 else 4]
        for name,row in zip(names,prior['fits'][str(n)]['coefficients_frozen']):
            expected=sp.I*sum(sp.Rational(str(c))*r**(2*j+1) for j,c in enumerate(row))/denominator
            checks.append(dict(name=f'posterior comparison E{n} {name}',passed=sp.cancel(derived[n][name]-expected)==0))
    expected=sum(sp.Rational(str(c))*r**(2*j) for j,c in enumerate(prior['fits']['chirality']['coefficients_frozen']))/sp.prod(1-j*j*r*r for j in range(1,6))
    checks.append(dict(name='posterior comparison E5 chi',passed=sp.cancel(derived[5]['chi']-expected)==0))
    metrics=dict(task_id=TASK,status='PASS' if all(x['passed'] for x in checks) else 'FAIL',checks=checks,
        failed_checks=[x for x in checks if not x['passed']],results=results,
        versions=dict(python=platform.python_version(),sympy=sp.__version__),
        derivation_sha256=hashlib.sha256((OUT/'DERIVATION_BEFORE_FIT_COMPARISON.json').read_bytes()).hexdigest(),
        prior_fit_sha256=hashlib.sha256(old.read_bytes()).hexdigest(),
        numerical_samples_generated=0,fitting_performed=False)
    save('metrics.json',metrics)
    print(json.dumps(dict(status=metrics['status'],checks=len(checks),failed_checks=metrics['failed_checks'],
        coefficients={str(n):results[str(n)]['coefficients'] for n in (3,5)}),indent=2),flush=True)
    return 0 if metrics['status']=='PASS' else 1

if __name__=='__main__':raise SystemExit(main())
