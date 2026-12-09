"""Official PhySO on separated coefficient tables with exact shift invariance."""
import os,sys,json,time,copy
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'tmp/neural_sr_deps'))
import numpy as np
import torch
import sympy as sp
import physo
from physo.learn.monitoring import RunLogger,RunVisualiser
OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
DATA=ROOT/'workflow/work/Q2_PHYSO_SEPARATE/separate-01'
class StopSearch(Exception):pass
class Logger(RunLogger):
    def log(self,*args,**kwargs):
        super().log(*args,**kwargs)
        if self.epoch%10==0:
            (OUT/'progress.json').write_text(json.dumps({'group':self.group,'epoch':int(self.epoch),'best':self.best_prog.get_infix_str(),'reward':float(np.max(self.R))}))
        if time.monotonic()>self.deadline:raise StopSearch()
def relative(a,b):return float(np.linalg.norm(a-b)/np.linalg.norm(b))
def main():
    torch.set_num_threads(2)
    selected=json.loads((DATA/'selected.json').read_text());results=[]
    for i,g in enumerate(selected):
        np.random.seed(991900+i);torch.manual_seed(991900+i)
        data=np.load(DATA/(g['kind']+'.npz'));j=g['representative']
        # Only training/validation arrays accessed here; held-out arrays untouched.
        et=data['et'];ev=data['ev'];zt=et-et.mean(axis=0);zv=ev-ev.mean(axis=0)
        y=data['C'][j];scale=float(np.sqrt(np.mean(y*y)));yt=y/scale;yv=data['CV'][j]/scale
        cfg=copy.deepcopy(physo.config.config0.config0)
        cfg['learning_config'].update(batch_size=128,max_time_step=31)
        cfg['cell_config']['hidden_size']=128
        cfg['priors_config']=[('HardLengthPrior',{'min_length':1,'max_length':31}),('SoftLengthPrior',{'length_loc':12,'scale':8}),('PhysicalUnitsPrior',{'prob_eps':np.finfo(np.float32).eps})]
        cfg['free_const_opti_args']['method_args']['n_steps']=8
        log=Logger();log.group=i;start=time.monotonic();log.deadline=start+270
        try:
            physo.SR(zt,yt,X_names=['znu','zgamma','zmu','z3','z4'],X_units=[[1]]*5,
                y_units=[0 if g['kind']=='base' else -1],free_consts_names=['a','b','c','d','e','f'],free_consts_units=[[0]]*6,
                fixed_consts=[1.],fixed_consts_units=[[0]],op_names=['add','sub','mul','div'],use_protected_ops=False,
                epochs=100000,stop_reward=1-1e-10,parallel_mode=False,run_config=cfg,
                get_run_logger=lambda:log,get_run_visualiser=lambda:RunVisualiser(do_show=False,do_prints=False,do_save=False))
        except StopSearch:pass
        comp,progs,_,_=log.get_pareto_front();candidates=[]
        for p in progs:
            expr=p.get_infix_sympy(evaluate_consts=True)[0]
            f=sp.lambdify(sp.symbols('znu zgamma zmu z3 z4'),expr,'numpy')
            try:
                err=relative(np.broadcast_to(f(*zv),yv.shape),yv)
                if np.isfinite(err):candidates.append((err,expr,f))
            except Exception:pass
        val,expr,f=min(candidates,key=lambda x:x[0])
        row={**g,'group':i,'expression_normalized':str(expr),'scale':scale,'validation_rel':val,
             'train_rel':relative(np.broadcast_to(f(*zt),yt.shape),yt),'seconds':time.monotonic()-start,
             'epochs':len(log.epochs_history),'pareto_size':len(progs)}
        results.append(row);(OUT/'frozen.json').write_text(json.dumps(results,indent=2))
        print(json.dumps(row),flush=True)
if __name__=='__main__':main()
