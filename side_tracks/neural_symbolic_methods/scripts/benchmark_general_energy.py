"""Synthetic model-class benchmark; not independent photocurrent physics."""
import os,json,time,itertools
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.linalg import svd
from scipy.optimize import least_squares
import sympy as sp
ROOT=Path(__file__).resolve().parents[1];OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
E=sp.symbols('Enu Egamma Emu');D=E[1]-E[0];S=E[2]-E[1];U=E[2]-E[0]
CASES=[('simple',U/D),('squared_gap',1/D**2),('quartic_gap',U**2/D**4),
       ('two_factors',1/(D*S)),('two_squared_factors',(U+2*D)/(D**2*S**2)),
       ('broadened_resonance',1/((D-sp.Rational(3,2))**2+sp.Rational(1,4))),
       ('exponential_control',sp.exp(-D)/D**2)]
METHODS=['affine_ratio','single_D_linear','expanded_hybrid','general_rational']
def spectra(n,seed,test=False):
    rng=np.random.default_rng(seed);offset=rng.uniform(-5,5,n) if test else rng.uniform(-1,1,n)
    gaps=rng.uniform(2.7,4.2,(2,n)) if test else rng.uniform(.6,2.4,(2,n))
    return np.vstack([offset,offset+gaps[0],offset+gaps.sum(axis=0)])
def coords(e):return ((e-e.mean(axis=0))/3)[:2].T
def powers(d):return [(a,n-a) for n in range(d+1) for a in range(n+1)]
def features(x,d):return np.column_stack([x[:,0]**a*x[:,1]**b for a,b in powers(d)])
def predict(model,e):
    x=coords(e);den=(e[1]-e[0])**model['p']*(features(x,model['q'])@np.array(model['b']))
    with np.errstate(all='ignore'):return features(x,model['n'])@np.array(model['a'])/den
def rel(a,b):return float(np.linalg.norm(a-b)/np.linalg.norm(b)) if np.all(np.isfinite(a)) else 1e100
def fit(e,y,n,q,p,refine=False):
    x=coords(e);A=features(x,n);B=features(x,q);d=(e[1]-e[0])**p
    if q==0:
        aa=np.linalg.lstsq(A/d[:,None],y,rcond=1e-12)[0]
        return {'n':n,'q':q,'p':p,'a':aa.tolist(),'b':[1.]}
    M=np.column_stack([A,-y[:,None]*d[:,None]*B]);scale=np.linalg.norm(M,axis=0);scale[scale<1e-30]=1
    _,_,vt=svd(M/scale,full_matrices=False,check_finite=False)
    v=vt[-1]/scale;na=A.shape[1];aa=v[:na];bb=v[na:]
    if np.max(abs(bb))<1e-15:return None
    anchor=int(np.argmax(abs(bb)));aa/=bb[anchor];bb/=bb[anchor]
    if refine:
        free=[j for j in range(len(bb)) if j!=anchor]
        def unpack(t):
            b=np.ones(len(bb));b[free]=t[na:];return t[:na],b
        def residual(t):
            a,b=unpack(t);den=d*(B@b)
            den=np.where(abs(den)<1e-10,np.where(den<0,-1e-10,1e-10),den)
            return np.nan_to_num((A@a/den-y)/max(np.linalg.norm(y),1e-20),nan=1e6,posinf=1e6,neginf=-1e6)
        sol=least_squares(residual,np.r_[aa,bb[free]],max_nfev=60)
        aa,bb=unpack(sol.x)
    return {'n':n,'q':q,'p':p,'a':aa.tolist(),'b':bb.tolist()}
def candidates(method):
    if method=='affine_ratio':return [(1,1,0)]
    if method=='single_D_linear':return [(1,0,1)]
    if method=='general_rational':return [(n,q,0) for n in range(4) for q in range(5)]
    return [(n,q,p) for n in range(4) for p in range(5) for q in range(3) if p+q<=4]
def expression(m):
    z=[(v-sum(E)/3)/3 for v in E]
    def poly(c,deg):return sum(sp.Rational(Fraction(float(v)).limit_denominator(10000))*z[0]**a*z[1]**b for v,(a,b) in zip(c,powers(deg)))
    return sp.factor(poly(m['a'],m['n'])/(D**m['p']*poly(m['b'],m['q'])))
def main():
    # Confirm the transferred factor really came from the saved PhySO run.
    learned=json.loads((ROOT/'workflow/work/Q2_PHYSO_VALIDATE/validate-01/hybrid/results.json').read_text())['denominator_discovered_by_physo']
    assert learned=='zgamma - znu'
    frozen=[];start=time.monotonic()
    for seed in (992501,992601,992701):
        et=spectra(160,seed);ev=spectra(100,seed+1)
        for name,truth in CASES:
            f=sp.lambdify(E,truth,'numpy');yt=f(*et);yv=f(*ev)
            for noise in (0.,.001):
                rng=np.random.default_rng(seed+17);y=yt+noise*np.sqrt(np.mean(yt**2))*rng.normal(size=len(yt))
                val=yv+noise*np.sqrt(np.mean(yv**2))*rng.normal(size=len(yv))
                for method in METHODS:
                    t=time.monotonic();options=[]
                    for n,q,p in candidates(method):
                        m=fit(et,y,n,q,p,refine=method=='affine_ratio')
                        if m is None:continue
                        err=rel(predict(m,ev),val)
                        complexity=len(m['a'])+len(m['b'])-1+p
                        options.append((err,complexity,m))
                    best=min(x[0] for x in options);tol=max(1e-9,best*1.1)
                    chosen=min((o for o in options if o[0]<=tol),key=lambda a:(a[1],a[0]))
                    frozen.append({'seed':seed,'case':name,'noise':noise,'method':method,'validation_rel':chosen[0],
                        'candidate_count':len(options),'fit_seconds':time.monotonic()-t,'model':chosen[2]})
        print('finished training seed',seed,flush=True)
    (OUT/'frozen.json').write_text(json.dumps(frozen,indent=2))
    # Only now generate held-out spectra and evaluate; labels are synthetic known formulas.
    result=[];truths=dict(CASES)
    for r in frozen:
        ex=spectra(240,r['seed']+2,True);ei=spectra(240,r['seed']+3);m=r['model'];f=sp.lambdify(E,truths[r['case']],'numpy')
        row={k:v for k,v in r.items() if k!='model'}
        row.update(heldout_gap_rel=rel(predict(m,ex),f(*ex)),heldout_inrange_rel=rel(predict(m,ei),f(*ei)),
                   shift_change_rel=rel(predict(m,ei+7),predict(m,ei)))
        if r['noise']==0 and r['validation_rel']<1e-8:
            expr=expression(m);row['formula']=str(expr)
            row['exact_symbolic_recovery']=bool(sp.cancel(expr-truths[r['case']])==0)
            ff=sp.lambdify(E,expr,'numpy');row['rounded_heldout_gap_rel']=rel(np.broadcast_to(ff(*ex),(ex.shape[1],)),f(*ex))
        else:row['exact_symbolic_recovery']=False
        result.append(row)
    (OUT/'results.json').write_text(json.dumps(result,indent=2))
    summary=[]
    for name,_ in CASES:
        for noise in (0.,.001):
            for method in METHODS:
                rr=[r for r in result if r['case']==name and r['noise']==noise and r['method']==method]
                summary.append({'case':name,'noise':noise,'method':method,'median_gap_error':float(np.median([r['heldout_gap_rel'] for r in rr])),
                                'worst_gap_error':max(r['heldout_gap_rel'] for r in rr),'exact_recoveries':sum(r['exact_symbolic_recovery'] for r in rr),
                                'median_fit_seconds':float(np.median([r['fit_seconds'] for r in rr])), 'candidates':rr[0]['candidate_count']})
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2))
    (OUT/'truths.json').write_text(json.dumps({n:str(t) for n,t in CASES},indent=2))
    print('Finished benchmark seconds',time.monotonic()-start,flush=True)
if __name__=='__main__':main()
