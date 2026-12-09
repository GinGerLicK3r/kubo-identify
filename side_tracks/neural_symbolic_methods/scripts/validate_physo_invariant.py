"""Held-out evaluation only after freezing all selected symbolic coefficients."""
import os,json,hashlib
from pathlib import Path
import numpy as np
import sympy as sp
from fractions import Fraction
from prepare_physo_separated import pjets,labels
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'workflow/work/Q2_PHYSO_SEPARATE/separate-01'
FROZEN=ROOT/'workflow/work/Q2_PHYSO_INVARIANT/train-02/frozen.json'
OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-30))
def main():
    rows=json.loads(FROZEN.read_text());assert len(rows)==4
    output=[]
    for row in rows:
        d=np.load(DATA/(row['kind']+'.npz'));j=row['representative'];ev=d['ev'];ex=d['ex']
        expr=sp.sympify(row['expression_normalized']);func=sp.lambdify(sp.symbols('znu zgamma zmu z3 z4'),expr,'numpy')
        def predict(e):
            z=e-e.mean(axis=0)
            return row['scale']*np.broadcast_to(func(*z),(e.shape[1],))
        # Disjoint shared shifts, while keeping original validation gaps.
        shifts=np.linspace(-8,8,ev.shape[1]);shifted=ev+shifts
        # Same held-out gaps, but bring the lowest energy into the training offset range.
        gaponly=ex-ex[0]+np.linspace(-.8,.8,ex.shape[1])
        pred=predict(ex);true=d['CX'][j]
        ids=[a for a,b in row['members']];multipliers=np.array([b for a,b in row['members']])
        geom=d['Xtest'][:,ids]
        selected_pred=geom@(multipliers[:,None]*pred)
        selected_true=geom@d['CX'][ids]
        # Independent microscopic check that the common shift leaves the target unchanged.
        P=pjets(7,992100+row['group'])
        shiftlabel=rel(labels(P,shifted,row['kind']),labels(P,ev,row['kind']))
        rec={**row,'gap_only_rel':rel(predict(gaponly),true),'shift_only_rel':rel(predict(shifted),d['CV'][j]),
             'combined_rel':rel(pred,true),'shift_prediction_change_rel':rel(predict(shifted),predict(ev)),
             'independent_label_shift_rel':shiftlabel,
             'selected_contribution_new_geometry_rel':rel(selected_pred,selected_true),
             'coefficient_group_closure_rel':rel(multipliers[:,None]*true,d['CX'][ids])}
        if row['validation_rel']<1e-8:
            physical=sp.simplify(row['scale']*expr)
            rounded=sp.simplify(physical.xreplace({v:sp.Rational(Fraction(float(v)).limit_denominator(4000)) for v in physical.atoms(sp.Float)}))
            rf=sp.lambdify(sp.symbols('znu zgamma zmu z3 z4'),rounded,'numpy')
            rec['rounded_physical_formula']=str(rounded)
            rec['rounded_combined_rel']=rel(np.broadcast_to(rf(*(ex-ex.mean(axis=0))),true.shape),true)
        output.append(rec)
    dec=json.loads((DATA/'decomposition.json').read_text())
    for r in output:
        block=next(x for x in dec if x['kind']==r['kind'])
        r['geometric_object']=block['names'][r['representative']]
        r['member_objects']=[{'object':block['names'][j],'relative_factor':a} for j,a in r['members']]
    result={'frozen_sha256':hashlib.sha256(FROZEN.read_bytes()).hexdigest(),'results':output,
            'scope':'four selected coefficient groups, not full response or all47; no held-out refitting',
            'geometry_tomography':[{'kind':x['kind'],'rank':x['rank'],'active':x['active'],'groups':len(x['groups']),'heldout_reconstruction_rel':x['geometry_test_rel']} for x in dec]}
    (OUT/'results.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    for r in output:print(r['kind'],r['expression_normalized'],r['combined_rel'],flush=True)
if __name__=='__main__':
    import hybrid_physo_coefficients as hybrid
    hybrid.OUT=OUT/'hybrid';hybrid.OUT.mkdir(parents=True,exist_ok=True)
    hybrid.main()
    main()
