"""Rank and coordinate-map diagnostics for structural columns, never labels."""
import numpy as np
from scipy.linalg import qr, solve_triangular


def structural_rank(matrix, names, threshold=1e-10, condition_warning=100.):
    x=np.asarray(matrix,dtype=float)
    if x.ndim!=2 or x.shape[1]!=len(names) or x.shape[0]<x.shape[1] or not np.isfinite(x).all():
        raise ValueError('Finite samples-by-structures matrix with at least as many rows as columns required')
    if len(set(names))!=len(names) or not 0<threshold<1:raise ValueError('Unique names and a relative rank threshold required')
    rms=np.sqrt(np.mean(x*x,axis=0));scales=np.where(rms>0,rms,1.)
    a=x/scales;raw_s=np.linalg.svd(x,compute_uv=False)
    _,s,vh=np.linalg.svd(a,full_matrices=False)
    rank=int(np.count_nonzero(s>s[0]*threshold)) if s[0]>0 else 0
    raw_rank=int(np.count_nonzero(raw_s>raw_s[0]*threshold)) if raw_s[0]>0 else 0
    _,r,pivot=qr(a,mode='economic',pivoting=True)
    basis=pivot[:rank];mapping=np.zeros((rank,x.shape[1]))
    if rank:
        mapping[:,pivot]=solve_triangular(r[:rank,:rank],r[:rank,:])*scales[pivot][None,:]/scales[basis][:,None]
    reconstruction=x[:,basis]@mapping
    residual=float(np.linalg.norm(reconstruction-x)/max(np.linalg.norm(x),1e-30))
    null=vh[rank:].T/scales[:,None]
    if null.shape[1]:
        null/=np.linalg.norm(null,axis=0)[None,:];q,_=np.linalg.qr(null);projector=q@q.T
    else:projector=np.zeros((len(names),len(names)))
    exact=[];signed=[];near=[]
    for i in range(len(names)):
        for j in range(i+1,len(names)):
            if np.array_equal(x[:,i],x[:,j]):exact.append([names[i],names[j]])
            if np.array_equal(x[:,i],-x[:,j]):signed.append([names[i],names[j]])
            if rms[i]>0 and rms[j]>0:
                error=min(np.linalg.norm(a[:,i]-a[:,j]),np.linalg.norm(a[:,i]+a[:,j]))/np.sqrt(len(x))
                if error<1e-8:near.append(dict(columns=[names[i],names[j]],scaled_signed_difference=float(error),classification='NUMERICALLY_NEAR_DEPENDENT'))
    condition=float(s[0]/s[rank-1]) if rank else None
    return dict(names=list(names),rows=len(x),columns=len(names),centering=False,column_rms=rms.tolist(),
        zero_columns=[names[i] for i in range(len(names)) if rms[i]==0],
        raw_singular_values=raw_s.tolist(),scaled_singular_values=s.tolist(),raw_rank=raw_rank,rank=rank,
        threshold=threshold,retained_subspace_condition=condition,condition_warning=bool(condition is not None and condition>condition_warning),
        exact_duplicate_columns=exact,exact_signed_duplicate_columns=signed,near_proportional_columns=near,
        qr_basis_indices=basis.tolist(),qr_basis_names=[names[i] for i in basis],original_from_basis=mapping.tolist(),
        reconstruction_relative_error=residual,nullspace_original_columns=null.tolist(),raw_null_projector=projector.tolist(),
        interpretation='QR canonicalization and coordinate map only; no physical term selection or response fit')
