"""Post-freeze audit/report: no candidate selection or refitting."""
import os,json,csv,shutil
from pathlib import Path
from fractions import Fraction
import numpy as np
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1];OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
RUN=ROOT/'workflow/work/PSE_Q2_COMPARE/compare-01'
d=json.loads((RUN/'results.json').read_text())
prior=json.loads((ROOT/'workflow/work/Q2_PHYSO_VALIDATE/validate-01/hybrid/all_formulas.json').read_text())
X=sp.symbols('x0:5');raw=sp.symbols('Enu Egamma Emu E3 E4')

def canonical(expr):
    e=sp.sympify(expr)
    # Integral float exponents are formatting artifacts of the upstream optimizer.
    e=e.replace(lambda q:q.is_Pow and q.exp.is_Float and abs(float(q.exp)-round(float(q.exp)))<1e-12,
                lambda q:q.base**int(round(float(q.exp))))
    n,z=sp.fraction(sp.cancel(e));pn,pz=sp.Poly(n,*X),sp.Poly(z,*X)
    scale=max(pz.coeffs(),key=lambda q:abs(float(q)))
    def poly(p):
        return sum(sp.Rational(Fraction(float(a/scale)).limit_denominator(4096))*sp.prod(v**i for v,i in zip(X,powers)) for powers,a in p.terms())
    return sp.cancel(poly(pn)/poly(pz))

rows=[]
for r in d['runs']:
    ref=next(t for t in prior if t['kind']==r['kind'] and t['column']==r['representative'])
    expected=sp.sympify(ref['energy_weight']).subs(dict(zip(raw,X)))
    cand=r['selected'];canon=None;equal=False
    if cand is not None:
        try:
            canon=canonical(cand['expression']);equal=bool(sp.cancel(canon-expected)==0)
        except Exception:pass
    rows.append({**r,'geometric_object':ref['object'],'postfreeze_rationalized':str(canon) if canon is not None else None,
                 'rationalized_matches_previous_formula':equal,'previous_formula':ref['energy_weight']})
summary=[]
for case in range(4):
    rr=[r for r in rows if r['case']==case]
    errors=[r['selected']['heldout_rel'] for r in rr if r['selected'] is not None]
    summary.append({'case':case,'kind':rr[0]['kind'],'representative':rr[0]['representative'],
      'numerical_passes':sum(r['selected'] is not None and r['selected']['recovered_gate'] for r in rr),
      'symbolic_matches':sum(r['rationalized_matches_previous_formula'] for r in rr),
      'heldout_min':min(errors),'heldout_median':float(np.median(errors)),'heldout_max':max(errors),
      'baseline_heldout':rr[0]['baseline']['heldout_rel'],'baseline_seconds':rr[0]['baseline']['seconds'],
      'PSE_mean_seconds':float(np.mean([r['official_seconds'] for r in rr])),
      'PSE_mean_refit_seconds':float(np.mean([r['refit_seconds'] for r in rr])),
      'previous_formula':rr[0]['previous_formula']})
out={'summary':summary,'runs':rows,'geometry_checks':d['geometry_checks'],
 'scope':d['scope'],'SymQ_status':d['SymQ_status'],'rationalization_note':'Postfreeze normalized-polynomial rationalization for comparison only; frozen predictions/errors unchanged; not a proof of microscopic identity.'}
(OUT/'results.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
for filename in ['metadata_summary.json','supplementary_audit.json','cfg_3var.yaml']:
    shutil.copyfile(ROOT/'tmp/symq_audit'/filename,OUT/('SymQ_'+filename))
with (OUT/'all_trials.tsv').open('w',encoding='utf-8',newline='') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['case','seed','PSE_expression','heldout_rel','shifted_rel','rationalized_formula','symbolic_match','PSE_seconds','refit_seconds'])
    for r in rows:
        c=r['selected'] or {};w.writerow([r['case'],r['seed'],c.get('expression'),c.get('heldout_rel'),c.get('large_shift_rel'),r['postfreeze_rationalized'],r['rationalized_matches_previous_formula'],r['official_seconds'],r['refit_seconds']])
fig,ax=plt.subplots(figsize=(8.4,4.4))
for i,s in enumerate(summary):
    es=[r['selected']['heldout_rel'] for r in rows if r['case']==i and r['selected'] is not None]
    ax.scatter(np.array([i-.12]*len(es))+np.linspace(-.04,.04,len(es)),np.maximum(es,1e-15),color='#267ca5',s=45,label='PSE + constant refit (3 trials)' if i==0 else None)
    ax.scatter(i+.14,max(s['baseline_heldout'],1e-15),marker='D',color='#c7822a',s=42,label='Affine/affine rational baseline' if i==0 else None)
ax.set_yscale('log');ax.set_ylim(4e-16,10);ax.set_xticks(range(4),['Inverse-gap A','Inverse-gap B','Multiband A','Multiband B'])
ax.set_ylabel('Held-out coefficient relative L2 error');ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False)
ax.set_title('PSE finds simple gap weights; harder coefficients remain approximate')
ax.legend(loc='center left',fontsize=9)
fig.text(.5,.025,'Raw five-band energies; official PSE on CPU, 15-second search budget per trial.\nIndependent larger gaps and offsets; errors below 1e-15 clipped. Sym-Q was not evaluated: trained checkpoint unavailable.',ha='center',fontsize=8)
fig.tight_layout(rect=[0,.10,1,1]);fig.savefig(OUT/'comparison.png',dpi=170);fig.savefig(OUT/'comparison.pdf');plt.close(fig)
lines=['PSE / Sym-Q pilot - 2026-12-01 (America/New_York)','',
'PSE was executed using the official unmodified source, commit7105caba63e754150dd3b160443984456ec99cd7.',
'Sym-Q was NOT evaluated: no trained policy checkpoint was found in the official repositories, release, or latest Zenodo15105239 archive. This is a distribution blocker, not a negative accuracy result.',
'', 'PSE findings (three seeds each):']
for s in summary:
    lines.append(f"Case{s['case']} {s['kind']}: numerical passes{s['numerical_passes']}/3; post-fit rationalized symbolic matches{s['symbolic_matches']}/3; heldout range[{s['heldout_min']:.6g},{s['heldout_max']:.6g}], median{s['heldout_median']:.6g}; baseline{s['baseline_heldout']:.6g}.")
    lines.append('Previous coefficient formula: '+s['previous_formula'])
lines += ['', 'Interpretation and scope',
'Four separated energy-coefficient groups extracted from independent local five-band Q2 current-pair labels. These are not the full47 terms, a complete conductivity, or a finite-q/BZ validation. Geometry and tensor roles are supplied; no final energy formula or gap feature is supplied to PSE.',
'100 stored training spectra,80 stored validation spectra;120 newly generated test spectra after every model freezes. Training gap range .35..2.7; test2.8..4.5 with shifts[-5,5] and additional common+11. The selected groups and older test sets were already exposed; new tests are disjoint.',
'PSE: GP token generator + two PSRN layers, arithmetic only, all5raw energies and one additional input slot, constants enabled, no duplicate-removal mask, 32points/forward, top5, CPU2threads. Stage timer15seconds checked between iterations. CPU pilot is not a reproduction of published GPU speed claims.',
'The upstream search uses float32. We separately refit proposed numerical constants in float64 on training data, choose on validation, and accept simple rationalization only under the frozen validation rule. All reported heldout errors use these frozen predictions.',
'Reference formulas were excluded from fitting and selection. Postfreeze symbolic comparison canonicalizes rational coefficients and compares with previous frozen hybrid formulas; this is symbolic equality to a previous expression, not an analytic proof of the microscopic response.',
'The baseline SVD fits an affine numerator divided by an affine denominator directly from raw energies. This supplies a narrower functional family than PSE and happens to contain these targets; it is a strong structured baseline, not open-ended symbolic discovery.',
'A numerical pass requires both fresh-gap and common-shift coefficient errors<1e-6. Full coefficient-table reconstruction on fresh geometries checks the labels, not a whole response constructed from the four selected predictions.',
'The source distribution for Sym-Q provides code for training and a link to NeSymReS encoder initialization. That encoder is not a trained Sym-Q policy. No random-policy or substitute-model result is presented as a Sym-Q test.',
'', 'Runtime (per case):']
for s in summary:lines.append(f"Case{s['case']}: PSEmean{s['PSE_mean_seconds']:.4f}s plus constant-refit{s['PSE_mean_refit_seconds']:.4f}s; rationalbaseline{s['baseline_seconds']:.4f}s.")
lines += ['', 'Scientific timing including failed imports is preserved in workflow/budget_ledger.csv. Dependency downloads/setup are not a measured end-to-end benchmark. No claim of faster PSE on this hardware. Slides unchanged.',
'Sources: https://github.com/intell-sci-comput/PSE ; https://www.nature.com/articles/s43588-025-00904-8 ; https://github.com/EPFL-IMOS/Sym-Q ; https://zenodo.org/records/15105239',
'Evidence: workflow/work/PSE_Q2_COMPARE/PLAN_FREEZE.json and compare-01/{frozen.json,results.json,case*.json,case*.log}; accompanying SymQ_* audit files.']
(OUT/'report.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
print(json.dumps(summary,indent=2))
