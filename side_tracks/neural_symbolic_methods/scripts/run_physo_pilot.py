"""Bounded official PhySO pilot on independent microscopic spectral sensitivities."""
import os, sys, json, time, copy
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tmp/neural_sr_deps'))
import numpy as np
import torch
import physo
from run_q2_named_energy_search import pjets, spectra, target, dy, rel
OUT=Path(os.environ['QGEOM_OUTPUT_DIR']); OUT.mkdir(parents=True,exist_ok=True)
torch.set_num_threads(2)
np.random.seed(871230); torch.manual_seed(871230)
from physo.learn.monitoring import RunLogger, RunVisualiser
class TimeLimit(Exception): pass
class Logger(RunLogger):
    def log(self,*args,**kwargs):
        super().log(*args,**kwargs)
        if time.monotonic()>self.deadline: raise TimeLimit()

def main():
    p=pjets(1,871231)
    et=spectra(96,871232); ev=spectra(80,871233)
    # New disjoint gap ranges and independent common shifts: frozen test only.
    rng=np.random.default_rng(871234)
    offset=rng.uniform(-4,4,(1,160))
    gaps=rng.uniform(2.8,4.5,(4,160))
    ex=np.vstack([offset,offset+np.cumsum(gaps,axis=0)])
    results=[]
    for name,key,unit in [('hessian',(0,'hi'),-1),('slope',(0,'i'),0),('base','base',0)]:
        ys=[dy(p,e,target(p,e,{}),key)[0] for e in (et,ev,ex)]
        scale=float(np.sqrt(np.mean(ys[0]**2))); ys=[y/scale for y in ys]
        np.savez(OUT/(name+'_data.npz'),train_x=et,train_y=ys[0],val_x=ev,val_y=ys[1],test_x=ex,test_y=ys[2],scale=scale)
        cfg=copy.deepcopy(physo.config.config0.config0)
        cfg['learning_config'].update(batch_size=128,max_time_step=15)
        cfg['cell_config']['hidden_size']=64
        cfg['priors_config']=[('HardLengthPrior',{'min_length':1,'max_length':15}),('PhysicalUnitsPrior',{'prob_eps':np.finfo(np.float32).eps})]
        cfg['free_const_opti_args']['method_args']['n_steps']=8
        logger=Logger(); logger.deadline=time.monotonic()+175
        start=time.monotonic()
        try:
            physo.SR(et,ys[0],X_names=['Enu','Egamma','Emu','E3','E4'],X_units=[[1]]*5,
                y_units=[unit],free_consts_names=['a','b'],free_consts_units=[[0],[0]],
                fixed_consts=[1.],fixed_consts_units=[[0]],op_names=['add','sub','mul','div'],
                use_protected_ops=False,epochs=10000,stop_reward=1-1e-10,
                run_config=cfg,parallel_mode=False,
                get_run_logger=lambda:logger,
                get_run_visualiser=lambda:RunVisualiser(do_show=False,do_prints=False,do_save=False))
        except TimeLimit: pass
        import sympy as sp
        complexity,programs,rs,rmses=logger.get_pareto_front()
        candidates=[]
        for prog in programs:
            expr=prog.get_infix_sympy(evaluate_consts=True)[0]
            f=sp.lambdify(sp.symbols('Enu Egamma Emu E3 E4'),expr,'numpy')
            try:
                pred=np.broadcast_to(f(*ev),ys[1].shape)
                err=float(rel(pred,ys[1]))
                if np.isfinite(err): candidates.append((err,expr,f))
            except Exception: continue
        if not candidates: raise RuntimeError('No finite validation candidate')
        val,expr,f=min(candidates,key=lambda z:z[0])
        (OUT/(name+'_frozen.txt')).write_text(str(expr))
        row={'channel':name,'expression_normalized':str(expr),'scale':scale,'validation_rel':val,
             'heldout_gap_rel':float(rel(np.broadcast_to(f(*ex),ys[2].shape),ys[2])),
             'train_rel':float(rel(np.broadcast_to(f(*et),ys[0].shape),ys[0])),
             'seconds':time.monotonic()-start,'pareto_size':len(programs)}
        results.append(row); (OUT/'results.json').write_text(json.dumps(results,indent=2)); print(json.dumps(row),flush=True)
if __name__=='__main__': main()
