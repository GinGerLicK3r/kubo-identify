"""Read-only reproduction of the submitted Phu branch; run through accounted runner.

No training, refitting, regenerated splits or writes to the submitted checkout.
Scientific output goes only to QGEOM_OUTPUT_DIR.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
CHECKOUT = ROOT / 'tmp/colleague-phu-phase2-8260166'
COMMIT = '82601666d111b70e87805df7a5553cbe5b177708'
TASK = 'QGEOM_PHU_REPRO_20261022'


def read(p):
    return json.loads(p.read_text(encoding='utf-8'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase', choices=('tests', 'hall', 'intraband', 'independent', 'finiteq_audit'))
    parser.add_argument('--case', type=int, choices=range(6))
    args = parser.parse_args()
    assert os.environ.get('QGEOM_TASK_ID') == TASK and os.environ.get('QGEOM_ACCOUNTED_RUN')
    output = Path(os.environ['QGEOM_OUTPUT_DIR'])
    # The accounted Windows job permits one process: inspect Git metadata directly.
    gitdir = Path((CHECKOUT/'.git').read_text().strip().removeprefix('gitdir: '))
    ref = (gitdir/'HEAD').read_text().strip()
    assert ref == 'ref: refs/heads/review/phu-q-expansion-2026-10-22'
    head = (ROOT/'.git'/ref.removeprefix('ref: ')).read_text().strip()
    assert head == COMMIT, head
    sys.path.insert(0, str(CHECKOUT/'src'))
    sys.path.insert(0, str(CHECKOUT/'studies/phu/common'))
    import numpy as np
    import qgeom
    assert Path(qgeom.__file__).resolve().is_relative_to(CHECKOUT)
    from s2_family import S2Model, grid
    from general_two_band import GeneralTwoBand
    import qgeom.observables.q_kernel as qk
    import qgeom.observables.intraband_kernel as ik
    from qgeom.geometry.projector_jets import model_jets, multi_indices
    from qgeom.geometry.library_generator import generate_library, library_context
    from qgeom.geometry.intraband_library import generate_intraband_library, intraband_context

    result = dict(task=TASK, phase=args.phase, commit=head, case=args.case,
                  python=platform.python_version(), numpy=np.__version__, platform=platform.platform(),
                  checkout=str(CHECKOUT), refitted=False, original_selection_limit=1e-8)
    start = time.perf_counter()

    def write():
        result['driver_seconds'] = time.perf_counter()-start
        (output/'metrics.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8')

    def rel(a, b):
        return float(np.linalg.norm(np.ravel(a-b))/max(np.linalg.norm(np.ravel(b)), 1e-300))

    def predict(names, beta, pool, context):
        # Evaluate every nonzero frozen coefficient, including tiny retained terms.
        active = [(pool[n], b) for n, b in zip(names, beta) if b != 0]
        assert active
        out = np.zeros_like(active[0][0].evaluate(context), dtype=float)
        for col, b in active:
            out += b*col.evaluate(context)
        return out

    if args.phase == 'tests':
        import unittest
        suite = unittest.defaultTestLoader.discover(str(CHECKOUT/'tests'), pattern='test_phu_*.py')
        run = unittest.TextTestRunner(verbosity=2).run(suite)
        result.update(tests=run.testsRun, failures=len(run.failures), errors=len(run.errors), passed=run.wasSuccessful())
        write()
        return 0 if run.wasSuccessful() else 1

    if args.phase == 'finiteq_audit':
        # Diagnose the failed original test on the identical nodes and step.
        # Integer polynomial arithmetic supplies the same interpolation functional
        # without inverting a Vandermonde matrix containing tiny powers of h.
        from fractions import Fraction
        nodes=list(range(-6,7)); h=.04
        weights=[]
        for j in nodes:
            poly=[1]; denominator=1
            for m in nodes:
                if m==j:
                    continue
                product=[0]*(len(poly)+1)
                for degree,value in enumerate(poly):
                    product[degree]-=m*value
                    product[degree+1]+=value
                poly=product; denominator*=j-m
            weights.append([float(Fraction(poly[n],denominator))/h**n for n in range(5)])
        weights=np.asarray(weights).T
        old_inverse=np.linalg.inv(np.vander(h*np.asarray(nodes),13,increasing=True))
        result['original_vandermonde_condition']=float(np.linalg.cond(np.vander(h*np.asarray(nodes),13,increasing=True)))
        rows={}; k=grid(20)
        for p in read(CHECKOUT/'configs/Q1_2B_T005.json')['models']:
            model=S2Model(p)
            labels=ik.taylor_coefficients(model,k,(1,0),order=4)
            samples=[ik.correlator(model,k,(j*h,0.)) for j in nodes]
            errors={}
            for name,w in [('submitted_inverse',old_inverse),('exact_stencil',weights)]:
                errors[name]={}
                for n in range(5):
                    errors[name][str(n)]=max(rel(np.einsum('j,...j->...',w[n],np.stack([s[key] for s in samples],axis=-1)),labels[key][n]) for key in ('xx','xy','yx','yy'))
            rows[p['case_id']]=errors
            print(p['case_id'],json.dumps(errors),flush=True)
        result.update(rows=rows,passed=None,note='Diagnosis only: original samples, h=.04, N20, degree12 unchanged. Submitted source and failed tests remain unchanged.')

    if args.phase == 'hall':
        here = CHECKOUT/'studies/phu/q2_hall'
        freeze = read(here/'results/selection_freeze_main.json')
        pool = {c.name:c for c in generate_library((0,0,0,1))}
        models = read(here/'heldout.json')['models']
        k = grid(read(here/'config.json')['N_heldout']).reshape(-1,2)
        rows = {}
        for p in models:
            model = S2Model(p)
            error2 = norm2 = 0.
            for first in range(0, len(k), 4096):
                points = k[first:first+4096]
                jets = model_jets(model, points, {}, multi_indices(2,3))
                e,u = np.linalg.eigh(jets[()])
                context = library_context(e,u,jets,projector_order=3)
                prediction = predict(freeze['names'], freeze['beta'], pool, context)
                y = qk.taylor_coefficients(model,points,(1,0),order=2)['A'][2]
                error2 += float(np.sum(np.abs(prediction-y)**2))
                norm2 += float(np.sum(np.abs(y)**2))
            rows[p['case_id']] = float(np.sqrt(error2/norm2))
            result.update(grid=256, rows=rows)
            write()
            print(p['case_id'], rows[p['case_id']], flush=True)
        result.update(passed=max(rows.values())<1e-8, maximum_relative_l2=max(rows.values()))

    if args.phase == 'intraband':
        assert args.case is not None, 'Specify one fixed held-out model per accounted command'
        here = CHECKOUT/'studies/phu/intraband'
        config = read(here/'config.json')
        p = read(here/'heldout.json')['models'][args.case]
        model = GeneralTwoBand(p)
        frozen_libs = read(here/'library_frozen.json')['libraries']
        pools = {name:{c.name:c for c in generate_intraband_library(tuple(lib['target']))}
                 for name,lib in frozen_libs.items()}
        freezes = {}
        for name,spec in config['targets'].items():
            path = here/'results'/f'selection_freeze_{name}_main.json'
            if name == 'n0_xy_im':
                assert not path.exists(), 'The only expected exact-zero target changed'
                continue
            freezes[name] = read(path)  # Missing predictors must fail, never become zeros.
            assert freezes[name]['beta'] is not None
        k = grid(config['N_heldout']).reshape(-1,2)
        sums = {f'{name}|{variant}':[0.,0.] for name in freezes for variant in ('beta','pruned_beta')}
        for first in range(0,len(k),4096):
            points = k[first:first+4096]
            series = ik.taylor_coefficients(model,points,(1,0),order=4)
            jets = model_jets(model,points,{},multi_indices(2,5))
            e,u = np.linalg.eigh(jets[()])
            context = intraband_context(e,u,jets)
            for name,fr in freezes.items():
                spec = config['targets'][name]
                y = series[spec['component']][spec['n']]
                y = y.imag if spec['part']=='imag' else y.real
                for variant in ('beta','pruned_beta'):
                    prediction = predict(fr['names'], fr[variant], pools[spec['library']], context)
                    sums[f'{name}|{variant}'][0] += float(np.sum((prediction-y)**2))
                    sums[f'{name}|{variant}'][1] += float(np.sum(y*y))
        errors = {name:float(np.sqrt(a/b)) for name,(a,b) in sums.items()}
        result.update(model=p['case_id'],grid=config['N_heldout'],relative_l2=errors,
                      maximum_relative_l2=max(errors.values()),passed=max(errors.values())<1e-8)
        print(p['case_id'],json.dumps(errors),flush=True)

    if args.phase == 'independent':
        # Independent two-band spectral projectors, without eigensystem or jet recursion.
        def bands(h):
            center=np.trace(h,axis1=-2,axis2=-1).real/2
            traceless=h-center[...,None,None]*np.eye(2)
            radius=np.sqrt(np.trace(traceless@traceless,axis1=-2,axis2=-1).real/2)
            pv=(np.eye(2)-traceless/radius[...,None,None])/2
            return center-radius,center+radius,pv,np.eye(2)-pv

        def raw(model,k,t,inter=False):
            ev,_,pv,_=bands(model.hamiltonian(k))
            eqv,eqc,pvq,pcq=bands(model.hamiltonian(k+np.array([t,0.])))
            j=[model.derivative(k+np.array([t/2,0.]),a) for a in range(2)]
            target=pcq if inter else pvq
            f={a+b:np.trace(pv@j[i]@target@j[l],axis1=-2,axis2=-1)
               for i,a in enumerate('xy') for l,b in enumerate('xy')}
            if inter:
                f={key:value/(ev-eqc)**2 for key,value in f.items()}
            return f

        models=read(CHECKOUT/'studies/phu/intraband/heldout.json')['models']
        rows={}
        for p in [models[0],models[2]]:
            model=GeneralTwoBand(p)
            k=grid(32).reshape(-1,2)
            e=np.linalg.eigvalsh(model.hamiltonian(k))
            gap=float(np.min(e[:,1]-e[:,0]))
            series=ik.taylor_coefficients(model,k,(1,0),order=4)
            checks={}
            for t in (.01,-.01):
                direct=raw(model,k,t)
                saved=ik.correlator(model,k,(t,0))
                checks[f'raw_projector_t{t}']=max(rel(direct[key],saved[key]) for key in direct)
            # A dimensionless interpolation matrix avoids powers of a tiny h in the solve.
            nodes=np.linspace(-1,1,13)
            weights=np.linalg.solve(np.vander(nodes,13,increasing=True),np.eye(13))
            for factor in (1.,.5,.25):
                h=.04*min(1.,gap/2)*factor
                samples=[raw(model,k,6*h*t) for t in nodes]
                checks[f'finite_q_h_{h:.8g}']={}
                for order in (0,1,2,3,4):
                    errors=[]
                    for key in ('xx','xy','yx','yy'):
                        c=sum(weights[order,j]*samples[j][key] for j in range(13))/(6*h)**order
                        errors.append(rel(c,series[key][order]))
                    checks[f'finite_q_h_{h:.8g}'][str(order)]=max(errors)
            # Hall q2 from independent literal spectral-projector kernels, Richardson in q^2.
            def hall(t):
                gp,gm=raw(model,k,t,True),raw(model,k,-t,True)
                return -.5j*(gp['xy']-gm['yx']-gp['yx']+gm['xy'])
            h=.02*min(1.,gap/2)
            zero=hall(0.)
            differences=[(hall(h/2**i)-zero)/(h/2**i)**2 for i in range(3)]
            first=[(4*differences[i+1]-differences[i])/3 for i in range(2)]
            extracted=(16*first[1]-first[0])/15
            checks['interband_q2_independent_relative_l2']=rel(extracted,qk.taylor_coefficients(model,k,(1,0),order=2)['A'][2])
            # Assemble q2 Hall from the F series with separately written scalar division.
            # Diagnostic on existing exposed models; mask identical to original convention.
            extended=ik.taylor_coefficients(model,k,(1,0),order=5)
            ev=extended['epsV']; v=ev[1]; mask=np.abs(v)>.05*np.median(np.abs(v))
            a=[extended['xy'][n].imag for n in range(5)]
            d=[sum(ev[j+1]*ev[n-j+1] for j in range(n+1)) for n in range(4)]
            b=[1/d[0]]
            for n in range(1,4):
                b.append(-sum(d[j]*b[n-j] for j in range(1,n+1))/d[0])
            assembled=2*sum(a[n]*b[4-n] for n in range(1,5))
            ref=ik.kernel_laurent_series(model,k,(1,0),max_power=2)['A'][2]
            checks['assembly_series_relative_l2']=rel(assembled[mask],ref[mask])
            checks['masked_fraction']=float(1-mask.mean())
            rows[p['case_id']]=checks
            result.update(rows=rows,grid=32,passed=None,note='Finite-q errors are diagnostics, not a tightened fitted-formula acceptance gate.')
            write()
            print(p['case_id'],json.dumps(checks),flush=True)
    write()
    return 0 if result.get('passed') is not False else 1


if __name__=='__main__':
    raise SystemExit(main())
