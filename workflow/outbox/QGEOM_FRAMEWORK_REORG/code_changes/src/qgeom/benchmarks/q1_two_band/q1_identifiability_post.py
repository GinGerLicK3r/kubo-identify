"""Source-law comparisons only after recovery and held-out transfer are frozen."""
import csv
import numpy as np
from qgeom.benchmarks.q1_two_band.q1_identifiability import error, write


def source_coefficients(raw):
    gap,sx,sy=np.moveaxis(raw,-1,0)
    return np.stack((sx/gap,-sy/gap,-np.ones_like(gap),np.zeros_like(gap)),axis=-1)


def diagnostics(e):
    reference=source_coefficients(e.raw)
    nested=np.arange(65536).reshape(256,256)[::2,::2].reshape(-1)
    records=[]
    for i,name in enumerate(e.cfg['geometry']):
        fine=error(e.coefficients[...,i],reference[...,i])
        coarse=error(e.coarse_coefficients[...,i],reference[:,nested,i])
        on_nested=error(e.coefficients[:,nested,i],reference[:,nested,i])
        ratio=on_nested['absolute_rms']/coarse['absolute_rms']
        goal=bool(fine['relative_l2']<.05) if fine['relative_l2'] is not None else bool(fine['absolute_rms']<.01)
        records.append(dict(coefficient='C'+str(i+1),geometry=name,fine=fine,coarse=coarse,
            fine_on_nested=on_nested,refinement_error_ratio=ratio,goal_met=goal))
    e.m['coefficient_summary']=dict(channels=records,all_goals_met=all(r['goal_met'] for r in records),
        all_refinement_ratios_below_limit=all(r['refinement_error_ratio']<.35 for r in records),
        reference_usage='Post-freeze diagnostic only; no formula supplied to inversion')
    source_errors=[];analytic_errors=[]
    for j,gid in enumerate(e.cfg['fresh_ids']):
        b=e.bases[(gid,256)]
        for k,s in enumerate(e.cfg['spectra']):
            pred=np.sum(reference[k]*e.test_g[j],axis=1)
            ana=np.sum(reference[k]*b['analytic'],axis=1)
            fd_error=error(pred,e.test_y[j,k]);ana_error=error(ana,e.test_y[j,k])
            e.m['fresh_cases'][gid+'_'+s['id']].update(source_FD=fd_error,source_analytic=ana_error)
            source_errors.append(fd_error['relative_l2']);analytic_errors.append(ana_error['relative_l2'])
    e.m['source_diagnostic_summary']=dict(maximum_analytic_relative=max(analytic_errors),
        equal_case_FD_relative=float(np.sqrt(np.mean(np.array(source_errors)**2))))
    e.context=dict(stage='source_diagnostic')
    e.check('analytic_identity_vs_independent_Kubo',max(analytic_errors),1e-10)
    e.m['interpretation']=dict(
        identifiability='Full column rank on the prescribed local geometric representation and all sampled points; not a continuum uniqueness theorem',
        transfer='Four unseen angular-texture families at spectra and momenta shared with identification; not unseen-spectrum extrapolation',
        topology='Global angular coordinates constrain these textures to the topologically trivial sector',
        coefficient_model='Saved pointwise coefficient table, not a trained neural network, global spline, or symbolic expression',
        physics='Reduced static interband q1 paramagnetic kernel only, occupied lower band and empty upper band')
    with (e.output/'coefficient_metrics.csv').open('w',newline='',encoding='utf-8') as f:
        fields=['coefficient','geometry','relative_l2','absolute_rms','refinement_error_ratio','goal_met']
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for r in records:w.writerow(dict(coefficient=r['coefficient'],geometry=r['geometry'],
            relative_l2=r['fine']['relative_l2'],absolute_rms=r['fine']['absolute_rms'],
            refinement_error_ratio=r['refinement_error_ratio'],goal_met=r['goal_met']))
    with (e.output/'case_metrics.csv').open('w',newline='',encoding='utf-8') as f:
        fields=['case_id','geometry_id','spectrum_id','rows','response_relative_l2','source_FD_relative_l2','source_analytic_relative_l2','response_goal_met']
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for cid,r in e.m['fresh_cases'].items():w.writerow(dict(case_id=cid,geometry_id=r['geometry_id'],spectrum_id=r['spectrum_id'],rows=r['rows'],
            response_relative_l2=r['response']['relative_l2'],source_FD_relative_l2=r['source_FD']['relative_l2'],
            source_analytic_relative_l2=r['source_analytic']['relative_l2'],response_goal_met=r['response_goal_met']))


def plots(e):
    import matplotlib
    import matplotlib.pyplot as plt
    e.m['versions']['matplotlib']=matplotlib.__version__
    with np.load(e.cache/'design.npz',allow_pickle=False) as d:
        fig,ax=plt.subplots(figsize=(7,4.5))
        for key,label in [('narrow_condition','Narrow parameter variations'),('diverse_condition','Diverse matched-spectrum textures')]:
            v=np.sort(d[key]);ax.semilogx(v,np.linspace(0,1,len(v)),label=label)
        ax.axvline(e.cfg['tolerances']['condition_max'],color='gray',linestyle='--',label='Identification condition limit')
        ax.set(xlabel='Column-scaled geometry condition number',ylabel='Fraction of momentum points',title='Fixed geometry design comparison')
        ax.legend(fontsize=8);ax.grid(alpha=.2);fig.tight_layout();fig.savefig(e.output/'conditioning.png',dpi=160);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(9,4))
    channels=e.m['coefficient_summary']['channels'];x=np.arange(4);width=.35
    for off,key,label in [(-width/2,'coarse','N128'),(width/2,'fine_on_nested','N256 at matched points')]:
        axes[0].bar(x+off,[c[key]['absolute_rms'] for c in channels],width,label=label)
    axes[0].set(xticks=x,xticklabels=['C1','C2','C3','C4'],yscale='log',ylabel='Coefficient absolute RMS error',title='Pointwise recovery refinement');axes[0].legend(fontsize=8)
    for i,gid in enumerate(e.cfg['fresh_ids']):
        vals=[100*e.m['fresh_cases'][gid+'_'+s['id']]['response']['relative_l2'] for s in e.cfg['spectra']]
        axes[1].plot(range(6),vals,marker='o',label=gid)
    axes[1].axhline(1.,color='gray',linestyle='--');axes[1].set(xticks=range(6),xticklabels=[s['id'] for s in e.cfg['spectra']],ylabel='Relative response error (%)',title='Four held-out geometry families')
    axes[1].legend(fontsize=8);fig.tight_layout();fig.savefig(e.output/'recovery_transfer.png',dpi=160);plt.close(fig)
