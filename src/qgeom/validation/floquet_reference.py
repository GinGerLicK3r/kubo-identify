"""Independent bounded harmonic-space validation for finite quantum samples.

No perturbative density or response coefficient enters this module.
"""
import numpy as np
from scipy.optimize import linear_sum_assignment


def sambe_matrix(h,vplus,frequency,amplitude,cutoff):
    """For u(t)=sum_m u_m exp(-im wt): diagonal H-m*w, H[m,m-1]=A V+."""
    h=np.asarray(h,dtype=complex);v=np.asarray(vplus,dtype=complex);n=len(h)
    if int(cutoff)!=cutoff or cutoff<1:raise ValueError('Positive integer sideband cutoff required')
    bands=np.arange(-cutoff,cutoff+1);f=np.zeros((len(bands)*n,)*2,dtype=complex)
    for j,m in enumerate(bands):
        a=slice(j*n,(j+1)*n);f[a,a]=h-m*frequency*np.eye(n)
        if j:
            b=slice((j-1)*n,j*n);f[a,b]=amplitude*v;f[b,a]=amplitude*v.conj().T
    return f


def finite_field_moment(h,vplus,moment,frequency,amplitude,cutoff,chemical_potential=0.):
    """Track initial subspaces by central overlaps and fill their continuations.

    Degenerate groups receive invariant projector weights and a capacity equal
    to group dimension. Singular-value checks test the selected whole subspace.
    """
    h=np.asarray(h);n=len(h);e,u=np.linalg.eigh(h)
    occupied=e<chemical_potential
    if not occupied.any() or occupied.all():raise ValueError('Missing gapped filling')
    tolerance=1e-10*max(np.linalg.norm(h),1)
    groups=np.split(np.arange(n),np.where(np.diff(e)>tolerance)[0]+1)
    if any(len(set(occupied[g]))!=1 for g in groups):raise ValueError('Degenerate group crosses occupation boundary')
    qe,z=np.linalg.eigh(sambe_matrix(h,vplus,frequency,amplitude,cutoff))
    center=z[cutoff*n:(cutoff+1)*n,:]
    weights=[];group_scores=[]
    for g in groups:
        score=np.sum(abs(u[:,g].conj().T@center)**2,axis=0)
        group_scores.append(score);weights.extend([score]*len(g))
    rows,cols=linear_sum_assignment(-np.asarray(weights))
    selected=cols[np.argsort(rows)];occupied_columns=[];diagnostics=[];offset=0
    for g,score in zip(groups,group_scores):
        columns=selected[offset:offset+len(g)];offset+=len(g)
        singular=np.linalg.svd(u[:,g].conj().T@center[:,columns],compute_uv=False)**2
        other=np.delete(score,columns)
        diagnostics.append(dict(initial_indices=g.tolist(),selected_columns=columns.tolist(),
            subspace_overlap_min=float(singular.min()),selected_quasienergies=qe[columns].tolist(),
            assignment_margin=float(score[columns].min()-other.max())))
        if occupied[g[0]]:occupied_columns.extend(columns.tolist())
    zo=z[:,occupied_columns];co=center[:,occupied_columns]
    overlap=float(np.linalg.svd(u[:,occupied].conj().T@co,compute_uv=False).min()**2)
    unique=len(set(selected))==n
    valid=unique and overlap>.95 and all(d['subspace_overlap_min']>.95 and d['assignment_margin']>0 for d in diagnostics)
    # Return even invalid tracking diagnostics; the orchestrator stops before comparisons.
    blocks=zo.reshape(2*cutoff+1,n,-1)
    value=sum(np.trace(b.conj().T@moment@b) for b in blocks)
    p=u[:,occupied]@u[:,occupied].conj().T
    return dict(moment=complex(value),equilibrium_moment=complex(np.trace(moment@p)),
                occupied_overlap=overlap,unique_replicas=unique,tracking_pass=valid,
                groups=diagnostics,occupied_columns=occupied_columns,
                occupied_floquet_vectors=zo,selected_columns=selected)
