"""Test a shared PhySO-discovered denominator and invariant linear numerators."""
import os,json
from pathlib import Path
from fractions import Fraction
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1];OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
DATA=ROOT/'workflow/work/Q2_PHYSO_SEPARATE/separate-01'
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-30))
def main():
    rows=json.loads((ROOT/'workflow/work/Q2_PHYSO_INVARIANT/train-02/frozen.json').read_text());r=rows[0]
    assert r['validation_rel']<1e-8
    z=sp.symbols('znu zgamma zmu z3 z4')
    formula=sp.factor(r['scale']*sp.sympify(r['expression_normalized']))
    den=sp.denom(sp.together(formula));den=sp.expand(den)
    # Normalize by gamma coefficient, a scale convention only.
    den=sp.simplify(den/den.coeff(z[1]));df=sp.lambdify(z,den,'numpy')
    dec=json.loads((DATA/'decomposition.json').read_text());frozen=[]
    for block in dec:
        data=np.load(DATA/(block['kind']+'.npz'));et=data['et'];ev=data['ev']
        def design(e):
            zz=e-e.mean(axis=0);d=df(*zz)
            return (np.vstack([np.ones(e.shape[1]),zz])/d).T
        A=design(et);w=np.linalg.lstsq(A,data['C'].T,rcond=1e-12)[0]
        validation=rel(design(ev)@w,data['CV'].T)
        # Uniform rationalization, decided before held-out access.
        wr=np.array([[float(Fraction(float(a)).limit_denominator(4000)) for a in row] for row in w])
        frozen.append({'kind':block['kind'],'denominator':str(den),'weights':w.tolist(),'rational_weights':wr.tolist(),'validation_rel':validation,'names':block['names'],'train_rel':rel(A@w,data['C'].T)})
    (OUT/'frozen.json').write_text(json.dumps(frozen,indent=2),encoding='utf-8')
    reports=[];allformulas=[]
    for b in frozen:
        data=np.load(DATA/(b['kind']+'.npz'));ex=data['ex'];ev=data['ev'];w=np.array(b['weights']);wr=np.array(b['rational_weights'])
        zz=ex-ex.mean(axis=0);A=(np.vstack([np.ones(ex.shape[1]),zz])/df(*zz)).T
        pred=(A@w).T;pr=(A@wr).T
        shifted=ev+np.linspace(-8,8,ev.shape[1]);zs=shifted-shifted.mean(axis=0)
        ps=((np.vstack([np.ones(ev.shape[1]),zs])/df(*zs)).T@w).T
        row={'kind':b['kind'],'train_rel':b['train_rel'],'validation_rel':b['validation_rel'],
             'heldout_coefficient_rel':rel(pred,data['CX']), 'rounded_coefficient_rel':rel(pr,data['CX']),
             'new_geometry_response_rel':rel(data['Xtest']@pred,data['Ytest']),
             'rounded_new_geometry_response_rel':rel(data['Xtest']@pr,data['Ytest']),
             'shift_only_rel':rel(ps,data['CV']), 'nonzero_coefficients':int(np.sum(np.any(wr!=0,axis=0)))}
        reports.append(row)
        for j,name in enumerate(b['names']):
            if not np.any(wr[:,j]):continue
            numerator=sum(sp.Rational(Fraction(float(a)).limit_denominator(4000))*v for a,v in zip(wr[:,j],[1,*z]))
            # Sum(z)=0: convert to a raw-energy expression using the exact centering map.
            E=sp.symbols('Enu Egamma Emu E3 E4');mean=sum(E)/5
            expr=sp.factor((numerator/den).subs(dict(zip(z,[e-mean for e in E])),simultaneous=True))
            allformulas.append({'kind':b['kind'],'column':j,'object':name,'energy_weight':str(expr)})
    (OUT/'results.json').write_text(json.dumps({'denominator_discovered_by_physo':str(den),'results':reports,'scope':'all separated coefficients in THREE probed channels, not all tensor channels or original47 basis'},indent=2))
    (OUT/'all_formulas.json').write_text(json.dumps(allformulas,indent=2),encoding='utf-8')
    lines=['# All hybrid recovered coefficient formulas','','These are in the pivot-selected geometric basis, not the original 47-term basis. Numerators were fitted linearly after PhySO discovered the denominator.','']
    for x in allformulas:lines.extend([f"- {x['kind']} column {x['column']}: `{x['energy_weight']}` multiplying `{x['object']}`."])
    (OUT/'all_formulas.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(json.dumps(reports),flush=True)
if __name__=='__main__':main()
