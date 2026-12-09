"""Frozen, accounted complete polarized-pair five-band q2 neural experiment.

No source energy factors or coefficient tables enter training. The supplied
named projector dictionary and polarized microscopic matrix label are reused.
"""
import os, sys, json, time, copy, hashlib
from pathlib import Path
from fractions import Fraction
ROOT = Path(__file__).resolve().parents[1]
import numpy as np
import torch
from torch import nn
from scipy.linalg import qr, lstsq, svd
from scipy.optimize import least_squares
from run_q2_named_energy_search import pjets, geometries, target, BLOCKS

OUT = Path(os.environ['QGEOM_OUTPUT_DIR'])
PLAN = ROOT/'workflow/work/Q2_GEOMETRY_NN_FULL/PLAN_FREEZE.json'

def write(name, obj):
    (OUT/name).write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n', encoding='utf-8')

def rel(a,b):
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-30))

def swap(P,b):
    ix=list(range(5));ix[2],ix[b]=ix[b],ix[2]
    return {(n,m):P[ix[n],m][:,ix,:][:,:,ix] for n in range(5) for m in range(16)}

MASKS=(1,2,4,8,3,5,9,6,10,12)
PERMS=('ijhk','jihk','ijkh','jikh')

def permute(P,perm):
    bits={1<<i:1<<'ijhk'.index(c) for i,c in enumerate(perm)}
    return {(n,m):P[n,sum(bits[1<<i] for i in range(4) if m&(1<<i))] for n in range(5) for m in range(16)}

def geometry(P):
    pieces=[geometries(P,0)]+[geometries(swap(P,b),1) for b in (2,3,4)]
    for perm in PERMS:
        Q=permute(P,perm)
        for k in range(2,12):
            if k in (4,5):pieces.extend(geometries(swap(Q,b),k) for b in (2,3,4))
            else:pieces.append(geometries(Q,k))
    return np.column_stack(pieces)

def names():
    out=(['base: '+n for n in BLOCKS[0]['kept_columns']]+
        [f'base spectator={b}: '+n for b in (2,3,4) for n in BLOCKS[1]['kept_columns']])
    for perm in PERMS:
        for k in range(2,12):
            for b in ((2,3,4) if k in (4,5) else (None,)):
                out.extend(f'slots={perm} block={k} spectator={b}: '+n for n in BLOCKS[k]['kept_columns'])
    return out

def spectra(n,seed,kind='id'):
    rng=np.random.default_rng(seed)
    gaps=rng.uniform(.6,2.2,(4,n))
    if kind=='gap0_low':gaps[0]=rng.uniform(.2,.4,n)
    if kind=='gap0_high':gaps[0]=rng.uniform(2.8,4,n)
    if kind=='spectator_high':gaps[1:]=rng.uniform(2.8,4,(3,n))
    if kind=='mixed':
        gaps[::2]=rng.uniform(.2,.4,(2,n));gaps[1::2]=rng.uniform(2.8,4,(2,n))
    zero=rng.uniform(-3,3,(1,n))
    e=np.vstack([zero,zero+np.cumsum(gaps,axis=0)])
    d=rng.uniform(-1,1,(50,n))
    return e,d,np.column_stack([(e-e.mean(axis=0)).T,d.T])

def labels(P,e,d):
    # All raw slopes and mixed Hessians, band-major ordering.
    return target(P,e,{(b,mask):d[10*b+j] for b in range(5) for j,mask in enumerate(MASKS)})

def rational_fit(x,y):
    # Remove only the redundant fifth CENTERED energy. Retain raw derivatives.
    X=np.column_stack([np.ones(len(x)),x[:,:4],x[:,5:]])
    D=X[:,:5]
    q=np.linalg.qr(X,mode='reduced')[0]
    prod=y[:,:,None]*D[:,None,:]
    residual=prod-np.einsum('ni,ijc->njc',q,np.einsum('ni,njc->ijc',q,prod))
    _,_,vh=svd(residual.reshape(-1,5),full_matrices=False)
    init=vh[-1];anchor=int(np.argmax(abs(init)));init=init/init[anchor]
    free=[i for i in range(5) if i!=anchor]
    def vector(p):
        d=init.copy();d[free]=p;return d
    def fun(p):
        den=D@vector(p)
        den=np.where(abs(den)<1e-10,np.where(den<0,-1e-10,1e-10),den)
        A=X/den[:,None];w=lstsq(A,y,lapack_driver='gelsy')[0]
        return ((A@w-y)/np.linalg.norm(y)).ravel()
    fit=least_squares(fun,init[free],max_nfev=80,ftol=1e-11,xtol=1e-11,gtol=1e-11)
    den=vector(fit.x);A=X/(D@den)[:,None]
    num=lstsq(A,y,lapack_driver='gelsy')[0]
    return dict(denominator=den.tolist(),numerator=num.tolist(),anchor=anchor,
                training_rel=float(np.linalg.norm(fun(fit.x))),optimizer_success=bool(fit.success))

def rational_predict(record,x):
    X=np.column_stack([np.ones(len(x)),x[:,:4],x[:,5:]])
    return X@np.asarray(record['numerator'])/(X[:,:5]@record['denominator'])[:,None]

def train(name,seed,xt,xv,yt,yv,mean,std):
    torch.manual_seed(seed)
    act=nn.Tanh if name=='baseline_tanh' else nn.SiLU
    model=nn.Sequential(nn.Linear(55,64),act(),nn.Linear(64,64),act(),nn.Linear(64,yt.shape[1])).double()
    x=torch.tensor((xt-mean)/std);v=torch.tensor((xv-mean)/std)
    y=torch.tensor(yt);vy=torch.tensor(yv)
    started=time.perf_counter();deadline=started+20
    best=float('inf');best_state=None;history=[]
    def checkpoint(step):
        nonlocal best,best_state
        with torch.no_grad():score=float(torch.mean((model(v)-vy)**2))
        history.append([step,score])
        if score<best:best=score;best_state=copy.deepcopy(model.state_dict());return True
        return False
    checkpoint(0)
    opt=torch.optim.Adam(model.parameters(),lr=.003)
    steps=0
    for step in range(1000):
        if time.perf_counter()>deadline:break
        opt.zero_grad(set_to_none=True);loss=torch.mean((model(x)-y)**2);loss.backward()
        nn.utils.clip_grad_norm_(model.parameters(),5);opt.step();steps=step+1
        if steps%50==0:checkpoint(steps)
    checkpoint(steps)
    lbfgs_blocks=0
    if name=='improved_silu':
        model.load_state_dict(best_state)
        opt=torch.optim.LBFGS(model.parameters(),lr=.8,max_iter=20,max_eval=28,
             history_size=50,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-14)
        stale=0
        def closure():
            if time.perf_counter()>deadline:raise TimeoutError()
            opt.zero_grad(set_to_none=True);loss=torch.mean((model(x)-y)**2);loss.backward();return loss
        for block in range(80):
            try:opt.step(closure)
            except TimeoutError:break
            lbfgs_blocks+=1
            stale=0 if checkpoint(1000+20*lbfgs_blocks) else stale+1
            if stale>=8:break
    model.load_state_dict(best_state);model.eval()
    record=dict(name=name,seed=seed,validation_mse=best,adam_steps=steps,lbfgs_blocks=lbfgs_blocks,
                elapsed_seconds=time.perf_counter()-started,history=history,
                parameters=sum(p.numel() for p in model.parameters()))
    torch.save(model.state_dict(),OUT/f'{name}_{seed}.pt')
    return model,record

def predict(model,x,mean,std,decoder):
    with torch.no_grad():return model(torch.tensor((x-mean)/std)).numpy()@decoder

def main():
    started=time.perf_counter();torch.set_num_threads(2);torch.set_num_interop_threads(1)
    plan=json.loads(PLAN.read_text());write('plan.json',plan)
    write('source_hashes.json',{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
        for p in [Path(__file__),ROOT/'scripts/run_q2_named_full.py',ROOT/'scripts/run_q2_named_energy_search.py',PLAN]})
    P=pjets(1700,1202501);G=geometry(P);norm=np.linalg.norm(G,axis=0);norm[norm==0]=1
    _,r,piv=qr(G/norm,mode='economic',pivoting=True)
    rank=int(np.sum(abs(np.diag(r))>1e-10*abs(r[0,0])))
    assert rank<len(G),'Insufficient geometry contexts for rank audit'
    ix=piv[:rank];A=G[:,ix];scale=np.sqrt(np.mean(A*A,axis=0));An=A/scale
    pinv=lstsq(An,np.eye(len(An)),cond=1e-11,lapack_driver='gelsy')[0]
    Pt=pjets(48,1202502);Av=geometry(Pt)[:,ix]
    et,dt,xt=spectra(1280,1202511);ev,dv,xv=spectra(256,1202512)
    Y=labels(P,et,dt);Yv=labels(P,ev,dv)
    C=(pinv@Y).T/scale;Cv=(pinv@Yv).T/scale
    audit=dict(columns=G.shape[1],rank=rank,removed=G.shape[1]-rank,
        normalized_condition=float(np.linalg.cond(An)),train_reconstruction_rel=rel(A@C.T,Y),
        validation_new_geometry_rel=rel(Av@Cv.T,labels(Pt,ev,dv)),
        names=[names()[i] for i in ix],indices=ix.tolist(),
        rank_diagonal=abs(np.diag(r)).tolist())
    write('geometry_audit.json',audit)
    assert max(audit['train_reconstruction_rel'],audit['validation_new_geometry_rel'])<1e-8,audit
    # Training-only orthogonal output compression; no analytical energy factor.
    u,s,vh=svd(C*scale,full_matrices=False)
    latent_rank=int(np.sum(s>1e-10*s[0]));basis=vh[:latent_rank]
    z=(C*scale)@basis.T;zv=(Cv*scale)@basis.T
    zscale=np.sqrt(np.mean(z*z,axis=0));zt=z/zscale;zv=zv/zscale
    decoder=zscale[:,None]*basis/scale
    compression=rel(zt@decoder,C);assert compression<1e-8
    mean=xt.mean(axis=0);std=xt.std(axis=0)
    np.savez(OUT/'training.npz',x=xt,xv=xv,C=C,Cv=Cv,geometry=A,validation_geometry=Av,
        Y=Y,Yv=labels(Pt,ev,dv),decoder=decoder,mean=mean,std=std,scale=scale)
    write('normalization.json',dict(input_mean=mean.tolist(),input_std=std.tolist(),
        latent_rank=latent_rank,compression_rel=compression,singular_values=s.tolist(),
        decoder_policy='training tomography SVD only; output functions remain unknown'))
    print('IDENTIFIABILITY',rank,'latent',latent_rank,'closure',audit['validation_new_geometry_rel'],flush=True)
    models=[];records=[]
    for name in ('baseline_tanh','improved_silu'):
        for seed in (1202521,1202522):
            model,record=train(name,seed,xt,xv,zt,zv,mean,std)
            models.append(model);records.append(record)
            print('TRAIN',name,seed,record['validation_mse'],record['elapsed_seconds'],flush=True)
    # Validation alone selects architecture (paired mean) then checkpoint seed.
    architecture=min(('baseline_tanh','improved_silu'),key=lambda n:np.mean([r['validation_mse'] for r in records if r['name']==n]))
    selected=min([i for i,r in enumerate(records) if r['name']==architecture],key=lambda i:records[i]['validation_mse'])
    write('network_freeze.json',dict(records=records,selected=selected,architecture=architecture))
    cp=predict(models[selected],xt,mean,std,decoder)
    # Same supplied rational family, once on learned outputs and once on independent tomography.
    # Compress rational fitting into the exact training coefficient span for speed.
    distill=rational_fit(xt,(cp*scale)@basis.T)
    comparator=rational_fit(xt,z)
    for rec in (distill,comparator):
        rec['numerator']=(np.asarray(rec['numerator'])@basis/scale).tolist()
    rounded=copy.deepcopy(distill)
    rounded['denominator']=[float(Fraction(x).limit_denominator(4000)) for x in distill['denominator']]
    rounded['numerator']=[[float(Fraction(x).limit_denominator(4000)) for x in row] for row in distill['numerator']]
    symbolic=dict(neural_distillation=distill,rounded_distillation=rounded,direct_rational=comparator,
        class_assumption='one shared affine energy denominator, affine centered-energy and raw-derivative numerators',
        coordinates=['1','z_nu','z_gamma','z_2','z_3']+[f'E{b}_mask{mask}' for b in range(5) for mask in MASKS])
    write('symbolic_freeze.json',symbolic)
    print('SYMBOLIC_FREEZE',distill['training_rel'],comparator['training_rel'],flush=True)
    # Test spectra and geometry first generated after all model/formula freezes.
    Px=pjets(64,1202503);Ax=geometry(Px)[:,ix]
    results={};arrays={}
    predictors=[(r['name']+'_'+str(r['seed']),lambda x,m=m:predict(m,x,mean,std,decoder)) for m,r in zip(models,records)]
    predictors += [(n,lambda x,r=r:rational_predict(r,x)) for n,r in symbolic.items() if isinstance(r,dict)]
    for offset,kind in enumerate(('id','gap0_low','gap0_high','spectator_high','mixed')):
        e,d,x=spectra(160,1202513+offset,kind)
        y=labels(Px,e,d);ct=(pinv@labels(P,e,d)).T/scale
        truth_reconstruction=rel(Ax@ct.T,y);assert truth_reconstruction<1e-8
        result={'tomography_new_geometry_rel':truth_reconstruction,'models':{}}
        arrays[kind+'_x']=x;arrays[kind+'_C']=ct;arrays[kind+'_Y']=y
        for name,pred in predictors:
            c=pred(x);response=Ax@c.T
            per=np.linalg.norm(response-y,axis=1)/np.maximum(np.linalg.norm(y,axis=1),1e-30)
            err=c-ct;cn=np.linalg.norm(ct,axis=0);active=cn>1e-8*max(cn)
            result['models'][name]=dict(response_rel=rel(response,y),coefficient_rel=rel(c,ct),
                geometry_scaled_coefficient_rel=rel(c*scale,ct*scale),
                worst_geometry_rel=float(max(per)),worst_active_coefficient_rel=float(max(np.linalg.norm(err[:,active],axis=0)/cn[active])),
                active_coefficients=int(sum(active)),zero_coefficient_rms=float(np.sqrt(np.mean(err[:,~active]**2))) if (~active).any() else 0.)
            arrays[kind+'_'+name+'_C']=c
        results[kind]=result
    # Constant energy-zero invariance is enforced by centering, not derivative centering.
    e,d,x=spectra(160,1202513);shifted=e+np.linspace(-9,9,160)
    xs=np.column_stack([(shifted-shifted.mean(axis=0)).T,d.T])
    controls=dict(shift_input_max_abs=float(abs(xs-x).max()),
        shift_label_rel=rel(labels(Px,shifted,d),labels(Px,e,d)),
        shift_prediction_rel=rel(predict(models[selected],xs,mean,std,decoder),predict(models[selected],x,mean,std,decoder)),
        full_target_tested=True,all47_recovered=False,finite_q_new_check=False,
        coefficient_truth='independent matched-spectrum matrix-label tomography, not analytical source formula',
        geometric_basis='numerical quotient on local projector jets; numerical rank is not a proof of global identities')
    common=d.copy()
    for b in range(5):common[10*b:10*b+10]+=.2
    xc=np.column_stack([(e-e.mean(axis=0)).T,common.T])
    yc=labels(Px,e,common)
    controls['common_derivative_shift_label_change_rel']=rel(yc,labels(Px,e,d))
    controls['common_derivative_shift_network_response_rel']=rel(Ax@predict(models[selected],xc,mean,std,decoder).T,yc)
    controls['common_derivative_shift_rational_response_rel']=rel(Ax@rational_predict(comparator,xc).T,yc)
    np.savez_compressed(OUT/'tests.npz',geometry=Ax,**arrays)
    write('scores.json',results);write('controls.json',controls)
    write('summary.json',dict(status='FULL_POLARIZED_PAIR_COMPARISON_COMPLETE_READY_FOR_REVIEW',
        selected=records[selected]['name']+'_'+str(records[selected]['seed']),
        geometry_rank=rank,latent_rank=latent_rank,elapsed_seconds=time.perf_counter()-started,
        symbolic_exact_recovery=max(results[k]['models']['rounded_distillation']['coefficient_rel'] for k in results)<1e-8))
    print(json.dumps(json.loads((OUT/'summary.json').read_text())),flush=True)
    for k,r in results.items():print(k,{n:(v['response_rel'],v['coefficient_rel']) for n,v in r['models'].items()},flush=True)

if __name__=='__main__':main()
