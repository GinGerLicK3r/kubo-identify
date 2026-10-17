"""Interpretation AFTER neural freeze; never imported by the learning module."""
import csv
import itertools
import numpy as np
from qgeom.benchmarks.q1_two_band.q1_neural_model import original_coefficients


def monomial(raw,powers):
    return np.prod(raw**np.asarray(powers)[None,:],axis=1)


def distill(network,scales,training,validation,settings):
    def sampled(data,number):
        return data[np.linspace(0,len(data)-1,number,dtype=int)]
    raw=sampled(np.concatenate([a['raw'] for a in training]),settings['train_rows'])
    val=np.concatenate([sampled(a['raw'],settings['validation_rows_per_H']) for a in validation])
    target=original_coefficients(network,raw,scales);vtarget=original_coefficients(network,val,scales)
    powers=list(itertools.product(settings['gap_powers'],settings['sx_powers'],settings['sy_powers']))
    candidates=[];chosen=[]
    for column in range(4):
        norm=float(np.linalg.norm(vtarget[:,column]));records=[]
        for exponent in [None]+powers:
            x=np.zeros(len(raw)) if exponent is None else monomial(raw,exponent)
            vx=np.zeros(len(val)) if exponent is None else monomial(val,exponent)
            c=float(x@target[:,column]/(x@x)) if x@x>0 else 0.
            diff=c*vx-vtarget[:,column];absolute=float(np.linalg.norm(diff))
            score=absolute/norm if norm else absolute
            rec=dict(channel=column,powers=list(exponent) if exponent is not None else None,coefficient=c,
                     train_rmse=float(np.sqrt(np.mean((c*x-target[:,column])**2))),
                     validation_relative_l2=absolute/norm if norm else None,validation_absolute_l2=absolute,
                     validation_reference_l2=norm,validation_rmse=float(np.sqrt(np.mean(diff**2))),score=score,
                     adequate=bool(norm>0 and score<settings['relative_target']),
                     complexity=sum(abs(p) for p in exponent) if exponent else 0)
            candidates.append(rec);records.append(rec)
        chosen.append(min(records,key=lambda r:(r['score'],r['complexity'])))
    return dict(grammar='zero or c*Delta^p*Sx^a*Sy^b; this grammar is never an NN input',
                fitted_to='Frozen NN coefficient outputs on TRAIN; selection uses validation NN outputs only',
                candidate_count=len(candidates),candidates=candidates,chosen=chosen,
                all_coefficients_adequate=all(c['adequate'] for c in chosen),
                training_samples=raw.shape[0],validation_samples=val.shape[0])


def distilled_coefficients(raw,record):
    return np.column_stack([np.zeros(len(raw)) if c['powers'] is None else c['coefficient']*monomial(raw,c['powers']) for c in record['chosen']])


def source_coefficients(raw):
    """Known manuscript comparison only; forbidden in the neural loss."""
    gap,sx,sy=raw.T
    return np.column_stack((sx/gap,-sy/gap,-np.ones(len(raw)),np.zeros(len(raw))))


def coefficient_diagnostic(raw,basis,label,learned):
    source=source_coefficients(raw);labelnorm=np.linalg.norm(label)
    results=[]
    for j in range(4):
        diff=learned[:,j]-source[:,j];norm=np.linalg.norm(source[:,j])
        results.append(dict(channel=j,relative_l2=float(np.linalg.norm(diff)/norm) if norm else None,
            absolute_rms=float(np.sqrt(np.mean(diff**2))),maximum_absolute=float(np.max(np.abs(diff))),
            source_rms=float(np.sqrt(np.mean(source[:,j]**2))),learned_rms=float(np.sqrt(np.mean(learned[:,j]**2))),
            response_contribution_error=float(np.linalg.norm(basis[:,j]*diff)/labelnorm)))
    return results


def plots(output,history,case_errors,samples):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4.1))
    axes[0].semilogy([h['update'] for h in history],[h['validation_score'] for h in history],'o-',ms=3)
    axes[0].set(xlabel='Adam update (final point includes L-BFGS)',ylabel='Validation relative L2',title='One neural training run')
    names=list(case_errors);values=[100*case_errors[c]['neural']['relative_l2'] for c in names]
    axes[1].bar(names,values,color=['#476d92']*6+['#be6b36']*2)
    axes[1].axhline(1.,color='black',ls='--',label='1% evaluation target')
    axes[1].set(ylabel='Pointwise response error (%)',title='Frozen model, full N256 grids')
    axes[1].tick_params(axis='x',rotation=40);axes[1].legend(fontsize=8)
    fig.tight_layout();fig.savefig(output/'neural_response.png',dpi=150);plt.close(fig)
    fig,axes=plt.subplots(2,2,figsize=(9,7))
    labels=['Sx / Delta','-Sy / Delta','-1','0']
    subset=samples[::max(1,len(samples)//2000)]
    for j,ax in enumerate(axes.ravel()):
        sx=subset[:,3+j];ny=subset[:,7+j]
        if j<2:
            ax.scatter(sx,ny,s=3,alpha=.25)
            lo=min(sx.min(),ny.min());hi=max(sx.max(),ny.max());ax.plot([lo,hi],[lo,hi],'k--',lw=1)
            ax.set_xlabel('Manuscript coefficient (diagnostic only)')
        else:
            ax.scatter(subset[:,0],ny,s=3,alpha=.25);ax.axhline(-1 if j==2 else 0,color='black',ls='--')
            ax.set_xlabel('Delta')
        ax.set_ylabel('Learned coefficient');ax.set_title(f'Channel {j+1}; comparison {labels[j]}')
    fig.suptitle('Coefficient recovery is distinct from response accuracy')
    fig.tight_layout();fig.savefig(output/'neural_coefficients.png',dpi=150);plt.close(fig)
