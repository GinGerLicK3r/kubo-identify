"""Reusable manual-library discovery using the existing source-agnostic solvers."""
import numpy as np
import qgeom.discovery.sparse_solvers as fitting

def response_error(pred,label):
    delta=pred-label;den=float(np.linalg.norm(label))
    return dict(relative_l2=float(np.linalg.norm(delta)/den) if den else None,
        absolute_rms=float(np.sqrt(np.mean(np.abs(delta)**2))),
        maximum_absolute=float(np.max(np.abs(delta))),reference_rms=float(np.sqrt(np.mean(np.abs(label)**2))))

def discover_formula(training_blocks,validation_blocks,library,options,progress=None):
    """Fit/validate supplied numerical blocks; final tests belong after freeze."""
    x=np.concatenate([b['X'] for b in training_blocks.values()])
    y=np.concatenate([b['y'] for b in training_blocks.values()]).real
    scales=np.sqrt(np.mean(x*x,axis=0))
    if np.any(scales<=0):raise ArithmeticError('Zero training column')
    z=x/scales;ncol=x.shape[1];g=z.T@z/len(y);v=z.T@y/len(y)
    result=dict(training_rows=len(y),training_block_ids=list(training_blocks),validation_block_ids=list(validation_blocks),
        column_names=library.names,scales=scales.tolist(),centering=False,intercept=False,
        full_ols=None,ridge=[],lasso=[],refits=[],selected=None,source_answer_used=False)
    def augment(fit):
        beta=np.array(fit['scaled_coefficients'])/scales
        errors={k:response_error(b['X']@beta,b['y']) for k,b in validation_blocks.items()}
        fit.update(beta=beta.tolist(),validation_errors=errors,training_error=response_error(z@np.array(fit['scaled_coefficients']),y),
            validation_aggregate=float(np.sqrt(np.mean([e['relative_l2']**2 for e in errors.values()]))),
            acceptable=all(e['relative_l2']<options['selection']['response_relative_limit'] for e in errors.values()))
        return fit
    result['full_ols']=augment(fitting.regress(z,y,list(range(ncol))))
    result['scaled_gram']=g.tolist();result['scaled_cross_target']=v.tolist()
    ref=float(np.trace(g)/ncol)
    for ratio in options['ridge']['relative_penalties']:
        penalty=ref*ratio;coef=np.linalg.solve(g+penalty*np.eye(ncol),v)
        result['ridge'].append(augment(dict(relative_lambda=ratio,lambda_value=penalty,scaled_coefficients=coef.tolist(),
            stationarity=float(np.max(np.abs((g+penalty*np.eye(ncol))@coef-v))/max(1.,float(np.max(np.abs(v))))))))
    result['selected_ridge_index']=min(range(len(result['ridge'])),key=lambda i:result['ridge'][i]['validation_aggregate'])
    lam_max=float(np.max(np.abs(v)));warm=np.zeros(ncol);seen={};settings=options['lasso']
    result['lambda_max']=lam_max
    for i in range(options['lasso_points']):
        lam=lam_max*10**(-options['lasso_decades']*i/(options['lasso_points']-1))
        rec=fitting.lasso(g,v,lam,warm,settings['kkt_normalized_tolerance'],settings['max_sweeps'],settings['polish_every'])
        warm=np.array(rec['scaled_coefficients']);rec.update(path_index=i,lambda_value=lam)
        result['lasso'].append(rec)
        if progress:progress(result)
        if not rec['converged']:raise ArithmeticError('LASSO KKT failed at fixed path point '+str(i))
        support=tuple(rec['support'])
        if support and support not in seen:seen[support]=dict(first_lambda=lam,first_path_index=i)
    for support,first in seen.items():
        fit=augment(fitting.regress(z,y,list(support)));fit.update(first)
        result['refits'].append(fit)
    chosen=fitting.select(result['refits'],options['selection']['tie_tolerance'])
    result['selected']=chosen
    if chosen is not None:
        result['formula']=' + '.join(f"({chosen['beta'][i]:.12g}) * {library.names[i]}" for i in chosen['support'])
        result['claim']='Empirically recovered from the supplied candidate library; not exact or proved'
    return result
