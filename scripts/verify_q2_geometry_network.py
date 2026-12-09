"""Independent finite-q verification; never fits a model or a coefficient."""
import json, os, hashlib
from pathlib import Path
import run_q2_geometry_network_full as m
from run_q2_full_discovery import random_context, literal_labels, subsets
import numpy as np
import torch
from torch import nn

OUT=Path(os.environ['QGEOM_OUTPUT_DIR'])
PRE=m.ROOT/'workflow/work/Q2_GEOMETRY_NN_FULL/experiment-01'

def main():
    torch.set_num_threads(2);torch.set_num_interop_threads(1)
    plan=m.ROOT/'workflow/work/Q2_GEOMETRY_NN_VERIFY/PLAN_FREEZE.json'
    files=[PRE/'network_freeze.json',PRE/'symbolic_freeze.json',PRE/'training.npz',PRE/'geometry_audit.json',plan]
    freeze=json.loads(files[0].read_text());selected=freeze['records'][freeze['selected']]
    weight=PRE/f"{selected['name']}_{selected['seed']}.pt";files.append(weight)
    hashes={str(p.relative_to(m.ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (OUT/'input_freeze.json').write_text(json.dumps(hashes,indent=2))
    with np.load(PRE/'training.npz') as z:mean,std,decoder=[z[k] for k in ('mean','std','decoder')]
    model=nn.Sequential(nn.Linear(55,64),nn.SiLU(),nn.Linear(64,64),nn.SiLU(),nn.Linear(64,decoder.shape[0])).double()
    model.load_state_dict(torch.load(weight,map_location='cpu',weights_only=True));model.eval()
    formulas=json.loads((PRE/'symbolic_freeze.json').read_text())
    ix=json.loads((PRE/'geometry_audit.json').read_text())['indices']
    kinds=('id','gap0_low','gap0_high','spectator_high','mixed')
    blocks=[m.spectra(4,1202610+i,k) for i,k in enumerate(kinds)]
    e,d,x=[np.concatenate([b[i] for b in blocks],axis=1 if i<2 else 0) for i in range(3)]
    ctx=random_context(5,20,1202601,d=4)
    for b in range(5):
        ctx['eps'][b][()]=e[b]
        for j,mask in enumerate(m.MASKS):
            key=tuple(i for i in range(4) if mask&(1<<i));ctx['eps'][b][key]=d[10*b+j]
    ctx['energies']=e.T
    ctx['H']={key:sum(eb[a][:,None,None]*pb[c] for eb,pb in zip(ctx['eps'],ctx['P']) for a,c in subsets(key)) for key in ctx['H']}
    P={(b,mask):ctx['P'][b][tuple(i for i in range(4) if mask&(1<<i))] for b in range(5) for mask in range(16)}
    G=m.geometry(P)[:,ix]
    predictions={'selected_network':np.sum(G*m.predict(model,x,mean,std,decoder),axis=1)}
    for name in ('neural_distillation','rounded_distillation','direct_rational'):
        predictions[name]=np.sum(G*m.rational_predict(formulas[name],x),axis=1)
    # Save predictions before independent finite-q calls.
    np.savez(OUT/'prediction_freeze.npz',x=x,**predictions)
    jet=np.diag(m.labels(P,e,d))
    coarse=literal_labels(ctx,steps=(.024,.012,.006))[:,0,1,0,1,2,3]
    fine=literal_labels(ctx,steps=(.012,.006,.003))[:,0,1,0,1,2,3]
    controls={'matrix_vs_coarse_rel':m.rel(coarse,jet),'matrix_vs_fine_rel':m.rel(fine,jet),
              'finite_q_sequence_difference_rel':m.rel(coarse,fine),
              'all_hashes_unchanged':all(hashlib.sha256((m.ROOT/p).read_bytes()).hexdigest()==v for p,v in hashes.items())}
    results={}
    for i,kind in enumerate(kinds):
        sl=slice(4*i,4*i+4)
        results[kind]={name:{'finite_q_response_rel':m.rel(p[sl],fine[sl]),'matrix_response_rel':m.rel(p[sl],jet[sl])} for name,p in predictions.items()}
    np.savez(OUT/'finite_q_labels.npz',jet=jet,coarse=coarse,fine=fine)
    (OUT/'verification.json').write_text(json.dumps({'controls':controls,'splits':results,'count_per_split':4},indent=2))
    print(json.dumps({'controls':controls,'splits':results},indent=2))
    assert controls['all_hashes_unchanged']
    assert max(controls['matrix_vs_coarse_rel'],controls['matrix_vs_fine_rel'])<3e-6

if __name__=='__main__':main()
