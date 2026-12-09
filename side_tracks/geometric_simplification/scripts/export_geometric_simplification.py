"""Finish the same exact reductions for all three saved nonlinear q sectors.

Export scalar weights using reversible gap coordinates and manuscript Q/C signs.
No new training or Kubo evaluations are performed.
"""
from collections import defaultdict
from fractions import Fraction
import json
import os
from pathlib import Path
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'tmp/pse_deps'),str(ROOT/'tmp/neural_sr_deps')]
import sympy as s
import geometric_simplify_nonlinear as base
import geometric_simplify_derivatives as deriv
import geometric_simplify_connection as conn
from geometric_simplify_policy import _state_from_edges,_move_from_factor,_after,_optimal


def optimal_policy(candidates,edges):
    state=_state_from_edges(edges)
    return min(range(len(candidates)),key=lambda i:(1+_optimal(_after(state,_move_from_factor(candidates[i]))),i))


def paper_factor(f):
    kind,data=f
    if kind in ('Q','dQ'):
        a,b,i,j,*rest=data
        return ('partial_'+rest[0]+' ' if kind=='dQ' else '')+f'Qpaper_{{{i}{j}}}^{{{b}{a}}}'
    if kind=='C':
        a,b,i,k,j=data
        return f'Cpaper_{{{i},{k}{j}}}^{{{b}{a}}}'
    return conn.format_factor((kind,tuple(data)))


def compact_export(source,out):
    source=Path(source);out.mkdir(parents=True,exist_ok=True)
    groups=json.loads(source.read_text(encoding='utf-8'))
    result=[];before_ops=after_ops=0
    for index,g in enumerate(groups,1):
        evars={};wvars={};before=s.Integer(0)
        for term in g['exact_scalar_terms']:
            first,wu,wv,a,b,phase,band,d=term['scalar_key']
            ek=(str(band),d)
            evars.setdefault(ek,s.Symbol('E'+str(band)+('_'+d if d else ''),real=True))
            wk=(first,wu,wv,a,b)
            wvars.setdefault(wk,s.Symbol(f'W_{wu}{wv}_{a}{b}_{first}'))
            c=Fraction(term['coefficient'])
            before+=s.Rational(c.numerator,c.denominator)*(s.I if phase=='i' else 1)*evars[ek]*wvars[wk]
        forward={};backward={};energy=[]
        for d in sorted({k[1] for k in evars}):
            e0=s.Symbol('E0'+('_'+d if d else ''),real=True);energy.append(e0)
            for band in ('1','2'):
                eb=s.Symbol('E'+band+('_'+d if d else ''),real=True)
                delta=s.Symbol('Delta'+band+'0'+('_'+d if d else ''),real=True)
                forward[eb]=e0+delta;backward[delta]=eb-e0;energy.append(delta)
        sign=g['manuscript_QC_prefactor_sign']
        shifted=s.expand(sign*before.subs(forward,simultaneous=True))
        poly=s.Poly(shifted,*energy)
        pieces=[]
        for powers,coefficient in poly.terms():
            atom=s.prod(v**n for v,n in zip(energy,powers))
            pieces.append(s.Mul(atom,s.factor_terms(coefficient),evaluate=False))
        after=s.Add(*pieces,evaluate=False)
        residual=s.expand(before-sign*after.subs(backward,simultaneous=True))
        assert residual==0
        before_ops+=int(s.count_ops(before));after_ops+=int(s.count_ops(after))
        result.append(dict(number=index,bands=g['bands'],
            geometry=' * '.join(paper_factor(f) for f in g['factors']) or '1',
            coefficient=str(after),coefficient_latex=s.latex(after),
            fully_named_geometry=g['fully_named_geometry'],
            remaining_individual_derivative_edges=g['residual_covariant_edges'],
            scalar_change_exact_residual='0',
            source_dipole_to_manuscript_sign=sign))
    definitions='''Compact nonlinear chart, manuscript Q/C conventions.
E0,E1,E2 denote local band energies. Delta10=E1-E0, Delta20=E2-E0.
A suffix _uv or _uuv denotes the corresponding ordered momentum derivatives;
energy derivatives commute. W_ij_ab_u/v retains the exact scalar Taylor weight
and input ordering of the saved chart. Its kernel is not newly approximated.

Qpaper_ij^{ab} = g_ij^{ab} - i Omega_ij^{ab}/2.
Cpaper_i,kj^{ab} = Gamma_i,kj^{ab} + i(T_ikj^{ab}+Gammatilde_i,kj^{ab}/2) + K_i,kj^{ab}.
Gamma_i,kj = (partial_k g_ij + partial_j g_ik - partial_i g_kj)/2.
Gammatilde_i,kj = -(partial_k Omega_ij + partial_j Omega_ik)/3.
K_i,kj = tau_i,kj/2 - Re(tau_k,ji+tau_j,ki)/2 + i Im(tau_k,ji+tau_j,ki)/6.
T is symmetric, tau is torsion; J is an ordered dipole triangle, not T.
Cross-band Qpaper and Cpaper carry the supplied manuscript convention.
Their minus signs and band reversals relative to the positive dipole chart
are already incorporated into the displayed scalar coefficients.

All groups below are retained, including unresolved individual derivative edges.
The named forms do not constitute a proven minimal independent basis.
'''
    (out/'all_expressions.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    (out/'all_expressions.txt').write_text(definitions+'\n'+'\n\n'.join(
        str(g['number'])+'. '+g['geometry']+'\n  * ['+g['coefficient']+']'+
        ('\n  [Contains unresolved higher derivative edges]' if not g['fully_named_geometry'] else '')
        for g in result),encoding='utf-8')
    return dict(groups=len(result),scalar_weight_ops_before=before_ops,
        scalar_weight_ops_after=after_ops,exact_scalar_checks=len(result),
        source=str(source),output=str(out/'all_expressions.txt'))


def main():
    assert os.environ.get('QGEOM_ACCOUNTED_RUN')
    out=Path(os.environ['QGEOM_OUTPUT_DIR']);all_results={}
    mixed=ROOT/'workflow/work/GEOMETRIC_COMPLETE/complete-01/connection_reduction/all_expressions.json'
    all_results['q1_q2']=dict(export=compact_export(mixed,out/'q1_q2'))
    for sector in ('q1_squared','q2_squared'):
        base.SOURCE=ROOT/f'docs/dc_qpair_chart/{sector}_reduced.csv'
        folder=out/sector
        r=base.run(folder/'pair_triangle',optimal_policy)
        deriv.SOURCE=folder/'pair_triangle/all_expressions.json'
        d=deriv.run(folder/'derivatives')
        c=conn.run(folder/'connections',source_json=folder/'derivatives/all_expressions.json')
        e=compact_export(folder/'connections/all_expressions.json',folder/'compact')
        all_results[sector]=dict(pair_triangle=r,derivatives=d,connections=c,export=e)
        print('Exact full-sector export passed:',sector,flush=True)
        (out/'progress.json').write_text(json.dumps(all_results,indent=2))
    (out/'results.json').write_text(json.dumps(all_results,indent=2),encoding='utf-8')
    print(json.dumps({name:{'export':r['export'],
        'connections':{k:v for k,v in r.get('connections',{}).items() if k in ('fully_named_geometry_groups','groups_with_residual_covariant_edges','output_geometry_groups')}
        } for name,r in all_results.items()},indent=2))


if __name__=='__main__':main()
