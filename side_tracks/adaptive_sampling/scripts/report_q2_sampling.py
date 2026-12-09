"""Summarize saved Q2 sampling results; no new labels or fits."""
import json, os, csv
from pathlib import Path
from fractions import Fraction
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
OUT=Path(os.environ['QGEOM_OUTPUT_DIR']); OUT.mkdir(parents=True,exist_ok=True)
data=json.loads((ROOT/'workflow/work/ADAPTIVE_Q2_L1/compare-01/results.json').read_text())
methods=['random','geometry','adaptive','full_feature_dopt']
names=['Random','Geometry only','Adaptive committee','Energy + geometry D-optimal']
colors=['#747e8e','#c88528','#237cab','#439369']
fig,axes=plt.subplots(2,2,figsize=(10.5,7),sharex=True,sharey=True)
for col,(regime,title) in enumerate([('broad','Broadly varied gaps'),('redundant','90% repeated-gap pool')]):
    for method,name,color in zip(methods,names,colors):
        runs=[r for r in data['runs'] if r['regime']==regime and r['strategy']==method]
        x=[h['labels'] for h in runs[0]['history']]
        for row,metric in enumerate(['response_rel','coefficient_rel']):
            a=np.array([[h[metric] for h in r['history']] for r in runs])
            axes[row,col].plot(x,np.maximum(np.median(a,axis=0),1e-15),'-o',ms=3,label=name,color=color)
            axes[row,col].fill_between(x,np.maximum(a.min(axis=0),1e-15),np.maximum(a.max(axis=0),1e-15),color=color,alpha=.09)
    axes[0,col].set_title(title,fontsize=11)
    axes[1,col].set_xlabel('Acquired scalar Kubo labels')
for row,label in enumerate(['Held-out response error','Coefficient error']):
    axes[row,0].set_ylabel(label+' (relative L2)')
for ax in axes.flat:
    ax.set_yscale('log');ax.set_ylim(5e-16,30);ax.set_xticks([32,96,160,224,256]);ax.grid(alpha=.2);ax.spines[['top','right']].set_visible(False)
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',ncol=2,bbox_to_anchor=(.5,.955),frameon=False,fontsize=9)
fig.suptitle('Q2 sampling: modest adaptive benefit, no consistent advantage',fontsize=13)
fig.text(.5,.015,'Five-band zero-energy-derivative sector: 451 candidates, 27 nonzero coefficients.\nFour paired trials; median and full range. Errors below 1e-15 clipped for display. Same minimum-L1 fitter in every arm.',ha='center',fontsize=8)
fig.tight_layout(rect=[0,.07,1,.88]);fig.savefig(OUT/'comparison.png',dpi=170);fig.savefig(OUT/'comparison.pdf');plt.close(fig)

selected=next(r for r in data['runs'] if r['regime']=='broad' and r['replicate']==0 and r['strategy']=='adaptive')
w=np.array(selected['history'][-1]['coefficients'])
library=json.loads((ROOT/'third_party/phu_phase5/snapshot/studies/phu/phase5/f_library_frozen.json').read_text())
cols=[(b,n) for b in [0,1] for n in library['blocks'][b]['kept_columns']]
assert len(cols)==451
with (OUT/'recovered_terms.tsv').open('w',encoding='utf-8',newline='') as f:
    writer=csv.writer(f,delimiter='\t');writer.writerow(['index','energy_factor','geometric_object','fitted_coefficient','rationalized_coefficient'])
    for i in np.flatnonzero(w):
        b,name=cols[i];writer.writerow([i,'1' if b==0 else '(E_mu-E_nu)/(E_gamma-E_nu), sum mu != nu,gamma',name,format(w[i],'.17g'),str(Fraction(float(w[i])).limit_denominator(10000))])

rows=[]
for s in data['summary']:
    n=s['recovery_labels']
    rows.append(f"{s['regime']:10s} {s['strategy']:18s} counts={n}; mean={np.mean(n):g}; response={s['median_final_response_rel']:.4g}; coefficient={s['median_final_coefficient_rel']:.4g}")
worst_response=max(r['history'][-1]['response_rel'] for r in data['runs'])
worst_coefficient=max(r['history'][-1]['coefficient_rel'] for r in data['runs'])
report='''Q2 adaptive-sampling comparison - 2026-12-01 (America/New_York)

Outcome
All four selection methods recovered all 27 reference nonzero coefficients by
256 labels in every trial using minimum-L1 fitting and least-squares refitting.
Broad-pool mean checkpoint count: random 232, geometry 232, adaptive 216,
energy-plus-geometry D-optimal 224. Adaptive saves about 7% versus random here.
Repeated-gap mean count: random 240, geometry 256, adaptive 240, D-optimal 232.
No consistent adaptive advantage over random or label-blind full-feature design.
Four paired trials and 32-label checkpoints do not establish statistical superiority.

Scope and formula
Five-band local polarized static interband Hall q^2 base sector, one ordered
external band pair, zero first and second energy derivatives. This is 451
supplied candidate columns (118 + 333), 27 active terms (13 + 14), not the
complete 655-column/47-term result, a BZ conductivity, or a new finite-q validation.
The independently evaluated microscopic current-pair target is not generated
from the fitted geometric formula.

The recovered form is
  Y = A_ij S_hk [sum_a c_a G0_a
      + sum_{mu != nu,gamma} (E_mu-E_nu)/(E_gamma-E_nu) sum_b d_b G1_b(mu)].
A_ij antisymmetrizes i,j; S_hk symmetrizes h,k; together they use a 1/4 average.
All 27 fitted coefficients and named geometric objects are in recovered_terms.tsv.
Fractions there are post-fit rationalizations, not an analytic proof.
The known energy-ratio family is supplied. This tests acquisition and sparse
coefficient recovery; it does not discover an unrestricted energy function.

Design
Each pool has 512 local Hamiltonian/spectrum points. All arms share the same
32 initial labels; budget checkpoints are 32,64,96,128,160,192,224,256.
Four paired fresh pools per regime. Broad training adjacent gaps range .35..2.7.
The stress pool assigns all adjacent gaps=1 to approximately 90% of points.
Adaptive: disagreement among six fits on 80% subsamples of acquired labels,
multiplied by a weak D-optimal diversity factor (power 1/4). It is a combined
criterion, not pure uncertainty sampling or a neural-network method.
Geometry selection uses only geometric columns. Full-feature D-optimal uses
the energy-weighted geometry columns and no response labels.
All fitting normalizes acquired columns, solves min ||z||_1 subject to Zz=y,
prunes at relative coefficient threshold 1e-7, and refits by least squares.
Reference coefficients are not supplied to acquisition, fitting, or pruning.
Every sequence and fit is frozen before reference comparison and fresh tests.
Fresh tests: 128 independent local jets, adjacent gaps 2.8..4.5, offsets -4..4.

Recovery means exact reference support, coefficient relative L2 <1e-5 and
held-out response relative L2 <1e-6, maintained at all later checkpoints.
These are retrospective recovery counts. Every arm actually ran to256;
this study does not establish an online stopping rule or realized cost savings.
Each label is one polarized scalar current-pair value, not a full BZ calculation.
Geometry preprocessing and test labels are not included in checkpoint counts.
Label caches share identical evaluations across arms, never unacquired information.
If all committee variances vanish, the current acquisition implementation has
no explicit uncertainty fallback; zero-score ties follow candidate ordering.

Fitting diagnostic retained
The initial greedy OMP fit recovered none of the27-term formulas by256 labels.
Minimum-L1 refitting recovered them on all the same frozen datasets.
The final comparison then used fresh pools and minimum-L1 within both committee
and final fits for every arm. The large improvement came from changing the sparse
solver; sampling made a smaller, pool-dependent difference.

Final comparison (means of four trials; errors at256 labels)
'''+ '\n'.join(rows)+f'''

Reference assembly relative error on final fresh tests: {data['reference_heldout_rel']:.17g}
Worst final held-out response error across all32 runs: {worst_response:.17g}
Worst final coefficient error across all32 runs: {worst_coefficient:.17g}
Unique training labels actually evaluated in final comparison: {data['actual_cached_train_labels']}
Additional fresh validation labels: {data['test_labels']}

Evidence
workflow/work/ADAPTIVE_Q2_SAMPLING/compare-01/results.json (original OMP failure)
workflow/work/Q2_SAMPLING_L1_DIAGNOSTIC/refit-01/results.json (frozen-data refit)
workflow/work/ADAPTIVE_Q2_L1/compare-01/frozen.json (pre-evaluation freeze)
workflow/work/ADAPTIVE_Q2_L1/compare-01/results.json (final comparison)
The three calculation runs used182.11355809995438 accounted subprocess seconds.
Plot/report generation is separately recorded in workflow/budget_ledger.csv.
Slides unchanged. No universal or novelty claim is made.
'''
(OUT/'report.txt').write_text(report,encoding='utf-8')
(OUT/'summary.json').write_text(json.dumps({'worst_final_response_rel':worst_response,'worst_final_coefficient_rel':worst_coefficient,'summary':data['summary']},indent=2))
print(json.dumps({'report':str(OUT/'report.txt'),'plot':str(OUT/'comparison.png'),'worst_response':worst_response,'worst_coefficient':worst_coefficient}))
