"""Exact Q1 reduction and a bounded learned rewrite-ranking pilot.

The network ranks legal supplied identities. It neither predicts responses nor
creates identities. Synthetic training contains at most two named objects; Q1
and test mixtures are excluded from training. All final physical checks are exact.
"""
import hashlib
import json
import time
from pathlib import Path
import numpy as np
import sympy as s
import torch
from torch import nn


NAMES = ['gxx','gxy','Omega_over_i','dx_gxy','dx_Omega_over_i',
         'ReQ3_y_xx','ReQ3_x_xy','antiQ3_y_xx','antiQ3_x_xy']
# Raw ordered components: ab, ad, bc, Ad, Bc, aD, bC.
BASIS = np.array([[1,0,0,0,0,0,0], [0,.5,.5,0,0,0,0],
 [0,1,-1,0,0,0,0], [0,0,0,.5,.5,.5,.5],
 [0,0,0,1,-1,1,-1], [0,0,0,.5,.5,0,0],
 [0,0,0,0,0,.5,.5], [0,0,0,1,-1,0,0],
 [0,0,0,0,0,1,-1]],dtype=float)


def candidates(v, n):
    ans=[]
    for j,b in enumerate(BASIS):
        for c in sorted(set(float(v[k]/b[k]) for k in np.flatnonzero(b) if v[k])):
            w=v-c*b
            m=n.copy();m[j]+=c
            if np.count_nonzero(w)>np.count_nonzero(v):
                continue  # Monotone pilot: no expression-growth moves.
            ans.append((j,c,w,m))
    return ans


def cost(v,n):
    return 3*np.count_nonzero(v)+np.count_nonzero(n)


def features(v,n,a):
    j,c,w,m=a
    scale=max(np.max(np.abs(v)),1.)
    return np.r_[v/scale, w/scale, np.eye(len(NAMES))[j],
                 c/scale,np.count_nonzero(v)/7,np.count_nonzero(w)/7,
                 np.count_nonzero(n)/9,np.count_nonzero(m)/9].astype('float32')


def train(out):
    clock=time.perf_counter(); rng=np.random.default_rng(71937)
    torch.manual_seed(71937);torch.set_num_threads(2)
    xs=[];ys=[];train_vectors=set()
    # Imitation targets from known inverse expansion trajectories, not Q1.
    for _ in range(1400):
        target=np.zeros(9)
        ids=rng.choice(9,size=int(rng.integers(1,3)),replace=False)
        target[ids]=rng.choice([-3,-2,-1,1,2,3],size=len(ids))
        v=target@BASIS;n=np.zeros(9)
        train_vectors.add(tuple(v))
        aa=candidates(v,n)
        for a in aa:
            j,c,w,m=a
            xs.append(features(v,n,a))
            # Known correct reverse action in the sampled expansion trajectory.
            ys.append(float(target[j]==c and c!=0))
    x=torch.from_numpy(np.array(xs));y=torch.tensor(ys,dtype=torch.float32)
    model=nn.Sequential(nn.Linear(x.shape[1],32),nn.Tanh(),nn.Linear(32,16),
                        nn.Tanh(),nn.Linear(16,1))
    opt=torch.optim.Adam(model.parameters(),lr=.004)
    for _ in range(180):
        ids=torch.randint(len(x),(512,))
        loss=nn.functional.binary_cross_entropy_with_logits(model(x[ids]).squeeze(1),y[ids])
        opt.zero_grad();loss.backward();opt.step()
    model.eval();torch.save(model.state_dict(),out/'rewrite_ranker.pt')
    info=dict(training_seconds=time.perf_counter()-clock, training_pairs=len(xs),
        seed=71937,architecture='28-32-16-1 MLP, tanh; action ranking',
        objective='binary imitation of inverse expansions',optimizer_steps=180,
        train_support='one or two named objects',
        limitation='monotone supplied identities; no transformer, contrastive model, or RL trained')
    info['input_width']=x.shape[1]
    (out/'training_raw_vectors.json').write_text(json.dumps(sorted(train_vectors)))
    return model,info,train_vectors


def reduce_vector(v, mode, model, max_depth=9):
    start=time.perf_counter();expanded=0
    beam=[(v.copy(),np.zeros(9),[])]
    finished=[];seen=set()
    for _ in range(max_depth):
        pool=[]
        for raw,named,path in beam:
            if not np.any(raw):
                finished.append((raw,named,path));continue
            aa=candidates(raw,named);expanded+=len(aa)
            if mode=='learned' and aa:
                with torch.no_grad():
                    scores=model(torch.from_numpy(np.stack([features(raw,named,a) for a in aa]))).ravel().numpy()
            else:scores=np.zeros(len(aa))
            for a,pred in zip(aa,scores):
                j,c,w,m=a;key=(tuple(w),tuple(m))
                if key in seen:continue
                seen.add(key)
                # The exact objective always controls final selection. Only
                # ordering among candidate paths differs between search arms.
                rank=(-float(pred),cost(w,m)) if mode=='learned' else (cost(w,m),np.count_nonzero(w))
                pool.append((rank,w,m,path+[(j,c)]))
        if not pool:break
        pool.sort(key=lambda z:z[0]); width=1 if mode=='collection' else 8
        beam=[(w,m,p) for _,w,m,p in pool[:width]]
    finished.extend((w,m,p) for w,m,p in beam if not np.any(w))
    if not finished:
        w,m,p=min(beam,key=lambda x:cost(x[0],x[1]))
    else:w,m,p=min(finished,key=lambda x:(np.count_nonzero(x[1]),len(x[2])))
    # Dyadic arithmetic here is exact in binary; certify numerically represented
    # path independently again with SymPy on the physical expression below.
    assert np.array_equal(v,w+m@BASIS)
    return dict(raw=w,named=m,path=p,finished=not np.any(w),
                seconds=time.perf_counter()-start, candidates=expanded,
                named_terms=int(np.count_nonzero(m)),raw_terms=int(np.count_nonzero(w)))


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    a,b,c,d,A,B,C,D=s.symbols('a b c d A B C D')
    gap,gx,gy,gxx,gxy,ex,ey,exx,exy=s.symbols('Delta Delta_x Delta_y Delta_xx Delta_xy Ec_x Ec_y Ec_xx Ec_xy')
    p=s.diag(1,0);q=s.eye(2)-p
    px=s.Matrix([[0,a],[b,0]]);py=s.Matrix([[0,c],[d,0]])
    pxx=s.Matrix([[-2*a*b,A],[B,2*a*b]])
    pxy=s.Matrix([[-(a*d+b*c),C],[D,a*d+b*c]])
    jx=ex*s.eye(2)-gx*p-gap*px;jy=ey*s.eye(2)-gy*p-gap*py
    hxx=exx*s.eye(2)-gxx*p-2*gx*px-gap*pxx
    hxy=exy*s.eye(2)-gxy*p-gx*py-gy*px-gap*pxy
    qx=(p*jx*q+q*jx*p)/gap
    assert s.simplify(qx+px)==s.zeros(2)
    fxy=s.trace(p*jx*q*jy);fyx=s.trace(p*jy*q*jx)
    fpxy=s.trace(p*(hxx*q*jy/2+jx*qx*jy+jx*q*hxy/2))
    fpyx=s.trace(p*(hxy*q*jx/2+jy*qx*jx+jy*q*hxx/2))
    raw=-(fpxy+fpyx)/gap**2+2*ex*(fxy+fyx)/gap**3
    expanded=s.expand(raw)
    atoms=[a*b,a*d,b*c,A*d,B*c,a*D,b*C]
    co=[s.expand(expanded).coeff(atom) for atom in atoms]
    assert s.expand(expanded-s.Add(*[x*y for x,y in zip(co,atoms)]))==0
    symbols=s.symbols(' '.join(NAMES)); defs=[sum(s.Rational(str(x))*m for x,m in zip(row,atoms)) for row in BASIS]
    # A fixed generic spectrum supplies ordering features only. Every path is
    # replayed on symbolic coefficients, and validity never uses sampled labels.
    probe={gap:4,gx:2,gy:2,ex:3,ey:5}
    v=np.array([float(x.subs(probe)) for x in co])
    model,training,train_vectors=train(out)
    modes={};outputs={}
    for mode in ('collection','beam','learned'):
        r=reduce_vector(v,mode,model)
        residual=list(co);named=[s.Integer(0)]*9
        for j,_ in r['path']:
            row=BASIS[j]
            # Recover the coefficient from a pivot that matches this concrete
            # numerical action, then apply the exact identity symbolically.
            valid=[]
            for k in np.flatnonzero(row):
                value=s.cancel(residual[k]/s.Rational(str(row[k])))
                if float(value.subs(probe))==_:valid.append(value)
            assert valid
            value=valid[0]
            for k in range(7):residual[k]=s.cancel(residual[k]-value*s.Rational(str(row[k])))
            named[j]+=value
        answer=sum(s.factor(n)*z for n,z in zip(named,symbols))+sum(vv*aa for vv,aa in zip(residual,atoms))
        back=answer.subs(dict(zip(symbols,defs)),simultaneous=True)
        exact=s.cancel(s.expand(back-raw))==0
        assert exact and all(vv==0 for vv in residual)
        outputs[mode]=str(answer)
        modes[mode]={k:v for k,v in r.items() if k not in ('raw','named','path')}
        modes[mode].update(exact_equality=exact,formula=str(answer),path=[(NAMES[j],float(z)) for j,z in r['path']])
    # Distinct test mixtures: three objects, frozen seed. All identities have
    # been supplied during training; this is not unseen-identity generalization.
    tests=[];rng=np.random.default_rng(90135)
    seen_tests=set()
    while len(tests)<48:
        n=np.zeros(9);ids=rng.choice(9,3,replace=False);n[ids]=rng.choice([-4,-2,1,3,5],3)
        vv=n@BASIS;key=tuple(vv)
        if key in train_vectors or key in seen_tests:continue
        seen_tests.add(key);item={}
        for mode in modes:
            r=reduce_vector(vv,mode,model,max_depth=7)
            item[mode]={k:r[k] for k in ('finished','seconds','candidates','named_terms','raw_terms')}
        tests.append(item)
    aggregate={mode:dict(complete=sum(t[mode]['finished'] for t in tests),cases=len(tests),
        mean_named_terms_completed=float(np.mean([t[mode]['named_terms'] for t in tests if t[mode]['finished']])) if any(t[mode]['finished'] for t in tests) else None,
        mean_final_cost=float(np.mean([3*t[mode]['raw_terms']+t[mode]['named_terms'] for t in tests])),
        total_seconds=sum(t[mode]['seconds'] for t in tests),
        mean_candidates=float(np.mean([t[mode]['candidates'] for t in tests]))) for mode in modes}
    target=(2*ex-gx)/gap*symbols[1]-(2*ey-gy)/gap*symbols[0]-symbols[3]
    assert s.cancel(raw-target.subs(dict(zip(symbols,defs)),simultaneous=True))==0
    result=dict(status='EXACT_Q1_REDUCTION',raw_expanded_terms=len(s.Add.make_args(expanded)),
        raw_component_terms=7,target_named_terms=3,formula=str(target),
        definition_library={str(z):str(v) for z,v in zip(symbols,defs)},
        training=training,methods=modes,synthetic_test=aggregate,
        exact_residual='0 as a rational function of independent local jets',
        scope='isolated two-band reduced static interband Q1, pointwise; no IBP',
        exposure='Q1 known beforehand but excluded from policy training; definitions supplied')
    result['test_split']='Raw coefficient vectors disjoint from training; three-object generators may simplify to fewer objects, so no complexity-extrapolation claim.'
    (out/'test_raw_vectors.json').write_text(json.dumps(sorted(seen_tests)))
    (out/'results.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    (out/'test_cases.json').write_text(json.dumps(tests,indent=2),encoding='utf-8')
    (out/'raw_and_named.txt').write_text('RAW MATRIX EXPANSION\n'+str(expanded)+'\n\nNAMED\n'+str(target)+'\n\nDEFINITIONS\n'+str(result['definition_library']),encoding='utf-8')
    return result
