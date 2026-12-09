"""Official PSE on four previously separated microscopic Q2 coefficients.

Search sees raw five-band energies and training tables only; validation chooses
among saved expressions. Fresh microscopic test tables are generated after freeze.
"""
import os,sys,json,time,hashlib
from pathlib import Path
from fractions import Fraction
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'tmp/pse_deps'),str(ROOT/'tmp/neural_sr_deps')]
import numpy as np
import sympy as sp
from scipy.linalg import lstsq
from scipy.optimize import least_squares
from pse_official_adapter import fit_official_pse
OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
DATA=ROOT/'workflow/work/Q2_PHYSO_SEPARATE/separate-01'
SEEDS=[1050101,1050201,1050301]
V=sp.symbols('x0:5')

def relative(a,b):
    if not np.all(np.isfinite(a)):return 1e99
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-30))

def evaluate(expr,X):
    f=sp.lambdify(V,expr,'numpy')
    with np.errstate(all='ignore'):
        return np.broadcast_to(f(*X.T),(len(X),)).astype(float)

def refine(expr,X,y,Xv,yv):
    expr=sp.sympify(expr)
    # Refit numerical constants in the proposed structure and an output scale/offset.
    floats=sorted(expr.atoms(sp.Float),key=str)
    if len(floats)>18:return None
    c=sp.symbols('c0:'+str(len(floats)))
    skeleton=expr.xreplace(dict(zip(floats,c)))
    f=sp.lambdify((*V,*c),skeleton,'numpy');scale=max(np.linalg.norm(y),1e-20)
    def raw(par,xx):
        with np.errstate(all='ignore'):
            return np.broadcast_to(f(*xx.T,*par[:len(c)]),(len(xx),)).astype(float)
    init=np.array([float(a) for a in floats]+[1.,0.])
    base=raw(init,X)
    if not np.all(np.isfinite(base)):return None
    init[-2:]=lstsq(np.column_stack([base,np.ones(len(y))]),y)[0]
    def residual(p):
        return np.nan_to_num((p[-2]*raw(p,X)+p[-1]-y)/scale,nan=1e6,posinf=1e6,neginf=-1e6)
    p=least_squares(residual,init,max_nfev=100,xtol=1e-12,ftol=1e-12,gtol=1e-12).x
    fitted=p[-2]*skeleton.subs(dict(zip(c,p[:len(c)])))+p[-1]
    val=relative(evaluate(fitted,Xv),yv)
    # Uniform rationalization is accepted on validation before held-out evaluation.
    replacements={a:sp.Rational(Fraction(float(a)).limit_denominator(4096)) for a in fitted.atoms(sp.Float)}
    rounded=sp.cancel(fitted.xreplace(replacements));rv=relative(evaluate(rounded,Xv),yv)
    if rv<1e-6 and rv<=val+1e-9:fitted=rounded;val=rv
    return {'expression':str(fitted),'validation_rel':val,'train_rel':relative(evaluate(fitted,X),y),'complexity':int(sp.count_ops(fitted))}

def baseline(X,y,Xv,yv):
    start=time.monotonic();phi=np.column_stack([np.ones(len(X)),X])
    _,_,vh=np.linalg.svd(np.column_stack([phi,-y[:,None]*phi]),full_matrices=False)
    w=vh[-1];den=w[6:];w=w/den[np.argmax(abs(den))]
    expr=sum(a*v for a,v in zip(w[:6],[1,*V]))/sum(a*v for a,v in zip(w[6:],[1,*V]))
    out=refine(expr,X,y,Xv,yv);out['seconds']=time.monotonic()-start
    return out

def main():
    selected=json.loads((DATA/'selected.json').read_text());dec=json.loads((DATA/'decomposition.json').read_text())
    frozen=[];t0=time.monotonic()
    for i,g in enumerate(selected):
        d=np.load(DATA/(g['kind']+'.npz'));j=g['representative']
        X=d['et'].T;Xv=d['ev'].T;y=d['C'][j];yv=d['CV'][j]
        b=baseline(X,y,Xv,yv)
        for seed in SEEDS:
            label=f"case{i}_seed{seed}"
            row=fit_official_pse(X,y,time_limit=15,seed=seed,output_path=OUT/(label+'.json'))
            candidates=[];refit_start=time.monotonic()
            for candidate in row.get('candidates',[]):
                try:
                    item=refine(candidate['expression'],X,y,Xv,yv)
                    if item is not None:candidates.append(item)
                except Exception as exc:
                    (OUT/(label+'_refit_errors.txt')).open('a').write(repr(exc)+'\n')
            if candidates:
                best=min(x['validation_rel'] for x in candidates)
                chosen=min([x for x in candidates if x['validation_rel']<=max(1e-8,best*1.001)],key=lambda x:(x['complexity'],x['validation_rel']))
            else:chosen=None
            r={'case':i,'kind':g['kind'],'representative':j,'seed':seed,'official_status':row['status'],
               'official_seconds':row['elapsed_seconds'],'refit_seconds':time.monotonic()-refit_start,
               'selected':chosen,'baseline':b,'candidate_count':len(candidates)}
            frozen.append(r);(OUT/'frozen_partial.json').write_text(json.dumps(frozen,indent=2))
            print(json.dumps(r),flush=True)
            if row['status']!='COMPLETE':raise RuntimeError('Official PSE failed; inspect saved traceback before continuing')
    (OUT/'frozen.json').write_text(json.dumps(frozen,indent=2))
    # Independent new spectra/offsets and microscopic labels, after all fits freeze.
    from prepare_physo_separated import pjets,labels,design,BLOCKS
    rng=np.random.default_rng(1050901);n=120;o=rng.uniform(-5,5,(1,n))
    e=np.vstack([o,o+np.cumsum(rng.uniform(2.8,4.5,(4,n)),axis=0)])
    test={};checks=[]
    for k,kind in enumerate(['hessian','slope','base']):
        block=next(b for b in dec if b['kind']==kind)
        P=pjets(1170 if kind=='base' else 80,991810+k);A=design(P,kind)
        names=BLOCKS[8 if kind=='hessian' else 2]['kept_columns'] if kind!='base' else BLOCKS[0]['kept_columns']+[f'spectator={b}: '+name for b in (2,3,4) for name in BLOCKS[1]['kept_columns']]
        ix=[names.index(name) for name in block['names']];A=A[:,ix]
        y=labels(P,e,kind);C=lstsq(A,y,cond=1e-11,lapack_driver='gelsy')[0]
        Pt=pjets(20,1050950+k);At=design(Pt,kind)[:,ix];yt=labels(Pt,e,kind)
        checks.append({'kind':kind,'coefficient_extraction_rel':relative(A@C,y),'fresh_geometry_reconstruction_rel':relative(At@C,yt)})
        test[kind]=C
    for r in frozen:
        y=test[r['kind']][r['representative']]
        for method in ['selected','baseline']:
            m=r[method]
            if m is not None:
                expr=sp.sympify(m['expression']);m['heldout_rel']=relative(evaluate(expr,e.T),y)
                m['large_shift_rel']=relative(evaluate(expr,(e+11.).T),y)
                m['recovered_gate']=bool(m['heldout_rel']<1e-6 and m['large_shift_rel']<1e-6)
    result={'runs':frozen,'geometry_checks':checks,'elapsed_seconds':time.monotonic()-t0,
            'scope':'four separated Q2 coefficient groups, raw five energies, not full47; exact reference support not imposed',
            'PSE_source_commit':'7105caba63e754150dd3b160443984456ec99cd7','SymQ_status':'NOT_EVALUATED_NO_TRAINED_CHECKPOINT',
            'frozen_sha256':hashlib.sha256((OUT/'frozen.json').read_bytes()).hexdigest()}
    (OUT/'results.json').write_text(json.dumps(result,indent=2))
    print(json.dumps({'checks':checks,'seconds':result['elapsed_seconds']}),flush=True)

if __name__=='__main__':main()
