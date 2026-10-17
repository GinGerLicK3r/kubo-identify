"""Post-freeze source diagnostics. Never imported by training/model code."""
import csv
import numpy as np
from qgeom.benchmarks.q1_two_band.q1_function_model import coefficients
from qgeom.benchmarks.q1_two_band.q1_function import error, write

def source_coefficients(raw):
    return np.column_stack((raw[:,1]/raw[:,0],-raw[:,2]/raw[:,0],-np.ones(len(raw)),np.zeros(len(raw))))

def evaluate_case(o,c,arr):
    raw,g,label=(arr[k] for k in ('raw','geometry','label'));source=source_coefficients(raw)
    source_pred=np.sum(source*g,axis=1)
    record=dict(role=c['role'],evaluation_rows=len(label),coverage='1024 fixed points (512 used in training)' if c['role']=='training' else 'full N256 grid',
        source_FD=error(source_pred,label),models={})
    z=(raw-np.asarray(o.scales['center']))/o.scales['radius']
    record['input_outside_spline_domain_fraction']=float(np.mean(np.any(np.abs(z)>1,axis=1)))
    vectors={};coefs={};rows=[]
    for name,(kind,weights) in o.models.items():
        coef=coefficients(weights,kind,raw,o.scales);pred=np.sum(coef*g,axis=1)
        coefs[name]=coef;vectors[name]=pred
        diagnostic=[]
        for a in range(4):
            diff=coef[:,a]-source[:,a];den=float(np.linalg.norm(source[:,a]))
            diagnostic.append(dict(channel=a+1,relative_l2=float(np.linalg.norm(diff)/den) if den>1e-12 else None,
                error_squared_sum=float(np.sum(diff**2)),source_squared_sum=float(np.sum(source[:,a]**2)),
                absolute_rms=float(np.sqrt(np.mean(diff**2))),maximum_absolute=float(np.max(np.abs(diff))),
                response_contribution_error=float(np.linalg.norm(diff*g[:,a])/np.linalg.norm(label))))
        record['models'][name]=dict(response=error(pred,label),coefficients=diagnostic)
    if c['role']!='training':np.savez_compressed(o.output/(c['case_id']+'_predictions.npz'),**vectors)
    neural=np.stack([coefs['multkan_'+str(seed)] for seed in o.cfg['multkan']['seeds']])
    dispersion=np.std(neural,axis=0,ddof=0)
    record['seed_dispersion_squared_sum']=np.sum(dispersion**2,axis=0).tolist()
    idx=np.linspace(0,len(label)-1,128,dtype=int)
    for i in idx:
        row=dict(case_id=c['case_id'],role=c['role'],row=int(i),Delta=float(raw[i,0]),Sx=float(raw[i,1]),Sy=float(raw[i,2]),Y_real=float(label[i].real))
        for a in range(4):row['source_C'+str(a+1)]=float(source[i,a])
        for name,coef in coefs.items():
            for a in range(4):row[name+'_C'+str(a+1)]=float(coef[i,a])
        rows.append(row)
    o.m['cases'][c['case_id']]=record
    return rows

def finish_diagnostics(o,samples):
    with (o.output/'coefficient_samples.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(samples[0]));writer.writeheader();writer.writerows(samples)
    fresh=[r for r in o.m['cases'].values() if r['role']=='fresh_test'];total=sum(r['evaluation_rows'] for r in fresh)
    summary={}
    for name in o.models:
        ds=[r['models'][name] for r in fresh];coeff=[]
        for a in range(4):
            err=sum(d['coefficients'][a]['error_squared_sum'] for d in ds)
            ref=sum(d['coefficients'][a]['source_squared_sum'] for d in ds)
            coeff.append(dict(channel=a+1,relative_l2=float(np.sqrt(err/ref)) if ref>1e-24 else None,absolute_rms=float(np.sqrt(err/total))))
        summary[name]=dict(equal_case_response_R=float(np.sqrt(np.mean([d['response']['relative_l2']**2 for d in ds]))),
            maximum_case_response_R=max(d['response']['relative_l2'] for d in ds),
            response_goal_met=all(d['response']['relative_l2']<o.cfg['tolerances']['response_goal'] for d in ds),
            coefficient_diagnostics=coeff,
            coefficient_goal_met=all(d['relative_l2']<.05 for d in coeff[:3]) and coeff[3]['absolute_rms']<.01)
    o.m['fresh_test_summary']=summary
    den=np.array([sum(r['models']['spline']['coefficients'][a]['source_squared_sum'] for r in fresh) for a in range(4)])
    numerator=np.sum([r['seed_dispersion_squared_sum'] for r in fresh],axis=0)
    o.m['neural_seed_stability']=dict(coefficient_std_rms=np.sqrt(numerator/total).tolist(),
        coefficient_std_relative=[float(np.sqrt(numerator[a]/den[a])) if den[a]>1e-24 else None for a in range(4)],
        definition='RMS population standard deviation across all three frozen seeds on full fresh-test grids; not a calibrated confidence interval')
    pairs=[]
    from qgeom.benchmarks.q1_two_band.q1_function_model import pairs_for
    case_map={c['case_id']:c for c in o.all_cases}
    for role in ('validation','fresh_test'):
        for plus,minus in pairs_for([c for c in o.all_cases if c['role']==role],o.cfg['pair_names']):
            yp=o.data.full(case_map[plus])['label'];ym=o.data.full(case_map[minus])['label']
            with np.load(o.output/(plus+'_predictions.npz'),allow_pickle=False) as pp,np.load(o.output/(minus+'_predictions.npz'),allow_pickle=False) as pm:
                pairs.append(dict(role=role,plus=plus,minus=minus,models={name:error(pp[name]-pm[name],yp-ym) for name in o.models}))
    o.m['paired_response_diagnostics']=pairs
    write(o.output/'fresh_test_summary.json',summary)
    plots(o,samples)

def plots(o,samples):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fresh=[(cid,r) for cid,r in o.m['cases'].items() if r['role']=='fresh_test']
    names=['spline']+['multkan_'+str(s) for s in o.cfg['multkan']['seeds']]
    fig,ax=plt.subplots(figsize=(11,5));x=np.arange(len(fresh));width=.18
    for j,name in enumerate(names):ax.bar(x+(j-1.5)*width,[100*r['models'][name]['response']['relative_l2'] for _,r in fresh],width,label=name)
    ax.axhline(1,color='black',ls='--',lw=1,label='1% response goal');ax.set_yscale('log')
    ax.set_xticks(x,[cid for cid,_ in fresh],rotation=55,ha='right');ax.set_ylabel('Full-grid relative L2 error (%)')
    ax.set_title('NN002 — fixed models on two new geometry families');ax.legend(ncol=3,fontsize=8);fig.tight_layout()
    fig.savefig(o.output/'response_comparison.png',dpi=150);plt.close(fig)
    sample=[r for r in samples if r['role']=='fresh_test'][::4]
    fig,axs=plt.subplots(2,2,figsize=(10,8))
    for a,ax in enumerate(axs.flat):
        for name in names:
            xx=[r['source_C'+str(a+1)] if a<2 else r['Delta'] for r in sample]
            ax.scatter(xx,[r[name+'_C'+str(a+1)] for r in sample],s=6,alpha=.4,label=name)
        if a<2:
            v=[r['source_C'+str(a+1)] for r in sample];lo,hi=min(v),max(v);ax.plot([lo,hi],[lo,hi],'k--',lw=1)
            ax.set_xlabel('Source coefficient (diagnostic only)')
        else:ax.axhline(-1 if a==2 else 0,color='black',ls='--',lw=1);ax.set_xlabel('Gap Delta')
        ax.set_ylabel('Learned C'+str(a+1));ax.set_title('C'+str(a+1))
    axs[0,0].legend(fontsize=8);fig.suptitle('NN002 — individual coefficients, all seeds retained');fig.tight_layout()
    fig.savefig(o.output/'coefficient_comparison.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4))
    for name,h in o.histories.items():ax.plot([r['seconds'] for r in h],[100*r['validation_score'] for r in h],marker='.',label=name)
    ax.set_yscale('log');ax.set_xlabel('Optimization wall time per seed (s)');ax.set_ylabel('Validation sample relative L2 (%)')
    ax.set_title('Validation-only checkpoint selection');ax.legend();fig.tight_layout();fig.savefig(o.output/'training_history.png',dpi=150);plt.close(fig)
