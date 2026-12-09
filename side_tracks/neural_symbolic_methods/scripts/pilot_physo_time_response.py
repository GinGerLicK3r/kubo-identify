"""Noiseless two-level impulse response; neural vs nonlearning same-grammar search."""
import os,sys,json,time,copy
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'tmp/neural_sr_deps'))
import numpy as np
import sympy as sp
import torch
from scipy.linalg import expm,svd
import physo
from physo.learn.monitoring import RunLogger,RunVisualiser
OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
def dataset(n,seed,test=False):
    rng=np.random.default_rng(seed);ev=rng.uniform(-3,3,n)
    ec=ev+rng.uniform(2.5,3.5,n) if test else ev+rng.uniform(.5,2,n)
    t=rng.uniform(2,4,n) if test else rng.uniform(.1,1.4,n)
    y=[];A=np.diag([1.,-1.])
    for v,c,tt in zip(ev,ec,t):
        angle=rng.uniform(.4,1.2);U=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
        H=U@np.diag([v,c])@U.T;rho=np.outer(U[:,0],U[:,0]);evolution=expm(-1j*H*tt)
        At=evolution.conj().T@A@evolution
        chi=(1j*np.trace(rho@(At@A-A@At))).real
        # Supply independently computed transition amplitude, analogous to geometric separation.
        weight=2*abs(U[:,0]@A@U[:,1])**2
        y.append(chi/weight)
    return np.vstack([ev,ec,t]),np.array(y)
def center(X):
    z=X.copy();z[:2]-=z[:2].mean(axis=0);return z
def rel(a,b):return float(np.linalg.norm(a-b)/np.linalg.norm(b)) if np.all(np.isfinite(a)) else 1e100
class StopSearch(Exception):pass
class Logger(RunLogger):
    def log(self,*args,**kwargs):
        super().log(*args,**kwargs)
        if self.epoch%10==0:(OUT/'progress.json').write_text(json.dumps({'arm':self.arm,'epoch':int(self.epoch),'best':self.best_prog.get_infix_str()}))
        if time.monotonic()>self.deadline:raise StopSearch()
def powers(d):return [(a,n-a) for n in range(d+1) for a in range(n+1)]
def feat(x,d):return np.column_stack([x[0]**a*x[2]**b for a,b in powers(d)])
def main():
    torch.set_num_threads(2);xt,yt=dataset(100,994001);xv,yv=dataset(80,994002);zt,zv=center(xt),center(xv)
    records=[]
    for seed in (994011,994021,994031):
        for neural in (True,False):
            torch.manual_seed(seed);np.random.seed(seed)
            cfg=copy.deepcopy(physo.config.config0.config0);cfg['learning_config'].update(batch_size=128,max_time_step=15)
            cfg['cell_config'].update(hidden_size=64,is_lobotomized=not neural)
            cfg['priors_config']=[('HardLengthPrior',{'min_length':1,'max_length':15}),('PhysicalUnitsPrior',{'prob_eps':np.finfo(np.float32).eps})]
            cfg['free_const_opti_args']['method_args']['n_steps']=8
            logger=Logger();logger.arm=f'{seed}_{neural}';start=time.monotonic();logger.deadline=start+45
            try:
                physo.SR(zt,yt,X_names=['zv','zc','t'],X_units=[[1],[1],[-1]],y_units=[0],
                    free_consts_names=['a','b'],free_consts_units=[[0],[0]],fixed_consts=[1.],fixed_consts_units=[[0]],
                    op_names=['add','sub','mul','div','sin','cos','exp'],use_protected_ops=False,
                    epochs=100000,run_config=cfg,parallel_mode=False,stop_reward=1-1e-10,
                    get_run_logger=lambda:logger,get_run_visualiser=lambda:RunVisualiser(do_show=False,do_prints=False,do_save=False))
            except StopSearch:pass
            _,programs,_,_=logger.get_pareto_front();options=[]
            for prog in programs:
                expr=prog.get_infix_sympy(evaluate_consts=True)[0];f=sp.lambdify(sp.symbols('zv zc t'),expr,'numpy')
                try:err=rel(np.broadcast_to(f(*zv),yv.shape),yv)
                except Exception:continue
                if np.isfinite(err):options.append((err,expr))
            err,expr=min(options,key=lambda a:a[0]);row={'method':'neural' if neural else 'nonlearning','seed':seed,'formula':str(expr),'validation_rel':err,'seconds':time.monotonic()-start,'epochs':len(logger.epochs_history)}
            records.append(row);(OUT/'frozen.json').write_text(json.dumps(records,indent=2));print(json.dumps(row),flush=True)
    # Rational baseline has the same raw centered inputs, but cannot represent sine exactly.
    opts=[];start=time.monotonic()
    for n in range(6):
        for q in range(6):
            A=feat(zt,n);B=feat(zt,q);M=np.column_stack([A,-yt[:,None]*B]);s=np.linalg.norm(M,axis=0);s[s==0]=1
            _,_,vt=svd(M/s,full_matrices=False);v=vt[-1]/s;a=v[:A.shape[1]];b=v[A.shape[1]:]
            err=rel(feat(zv,n)@a/(feat(zv,q)@b),yv);opts.append((err,n,q,a,b))
    err,n,q,a,b=min(opts,key=lambda x:x[0]);rational={'validation_rel':err,'n':n,'q':q,'a':a.tolist(),'b':b.tolist(),'seconds':time.monotonic()-start}
    (OUT/'rational_frozen.json').write_text(json.dumps(rational,indent=2))
    # New matrix-evolution labels only after all models frozen.
    xx,yx=dataset(200,994101,True);xi,yi=dataset(200,994102);zx,zi=center(xx),center(xi)
    for r in records:
        f=sp.lambdify(sp.symbols('zv zc t'),sp.sympify(r['formula']),'numpy')
        r['heldout_large_gap_long_time_rel']=rel(np.broadcast_to(f(*zx),yx.shape),yx)
        r['heldout_inrange_rel']=rel(np.broadcast_to(f(*zi),yi.shape),yi)
        r['shift_change_rel']=rel(np.broadcast_to(f(*center(xx+np.array([[7],[7],[0]]))),yx.shape),np.broadcast_to(f(*zx),yx.shape))
    rational['heldout_large_gap_long_time_rel']=rel(feat(zx,n)@a/(feat(zx,q)@b),yx)
    rational['heldout_inrange_rel']=rel(feat(zi,n)@a/(feat(zi,q)@b),yi)
    check=rel(np.sin((xx[1]-xx[0])*xx[2]),yx)
    result={'symbolic_search':records,'rational':rational,'postfreeze_analytic_sine_check':check,'scope':'normalized two-level impulse kernel, hbar1, supplied transition amplitude, not photocurrent'}
    (OUT/'results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)
if __name__=='__main__':main()
