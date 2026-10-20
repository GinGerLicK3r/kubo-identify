"""Affected basis invariants only; the six prescribed fits live in the adapter."""
import json
import numpy as np
from qgeom.discovery.stabilized_rational import weighted_basis,evaluate_basis,predict_stabilized
from qgeom.discovery.rational_reconstruction import design,monomials


def basis_checks():
    rng=np.random.default_rng(7007);x=rng.uniform(-1,1,(140,2));other=rng.uniform(-1,1,(37,2))
    results=[]
    for degree in (2,8):
        w=1+.2*x[:,0]+.1*x[:,1]
        Q,rec=weighted_basis(x,degree,w);W=evaluate_basis(rec,x)
        V=design(x,monomials(2,degree));weighted=w[:,None]*V
        Vq=np.linalg.qr(weighted,mode='reduced')[0]
        c=rng.normal(size=V.shape[1]);theta=Q.T@(w*(V@c))
        expected=design(other,monomials(2,degree))@c
        errors=dict(orthogonality=float(np.linalg.norm(Q.T@Q-np.eye(Q.shape[1]))/np.sqrt(Q.shape[1])),
                    recurrence=float(np.linalg.norm(w[:,None]*W-Q)/np.linalg.norm(Q)),
                    monomial_span=float(np.linalg.norm(Q@Q.T-Vq@Vq.T)/np.linalg.norm(Vq@Vq.T)),
                    distinct_point_polynomial=float(np.linalg.norm(evaluate_basis(rec,other)@theta-expected)/np.linalg.norm(expected)))
        assert all(v<=1e-10 for v in errors.values()),errors
        assert np.linalg.matrix_rank(V)==V.shape[1]
        assert len(rec['parents'])==V.shape[1] and np.asarray(rec['R']).shape==(V.shape[1],V.shape[1])
        for k in range(1,len(rec['powers'])):
            diff=np.asarray(rec['powers'][k])-rec['powers'][rec['parents'][k]]
            assert diff[rec['axes'][k]]==1 and diff.sum()==1 and diff.min()>=0
        results.append(dict(degree=degree,errors=errors,passed=True))
    return results


def model_checks(model,coordinates,train_coordinates,predict):
    restored=json.loads(json.dumps(model));first=predict(model,coordinates)[0];second=predict(restored,coordinates)[0]
    assert np.array_equal(first,second),'JSON prediction drift'
    x=np.column_stack(list(train_coordinates.values()))
    assert np.array_equal(model['center'],(x.min(0)+x.max(0))/2)
    assert np.array_equal(model['scale'],(x.max(0)-x.min(0))/2)
    assert list(model['variable_names'])==list(train_coordinates)
    if model['backend']=='weighted_orthogonal_stabilized':
        bad=dict(restored);bad['domain_conditions']={'bounds':{list(coordinates)[0]:[-1e-100,1e-100]}}
        try:predict_stabilized(bad,coordinates)
        except ValueError:pass
        else:raise AssertionError('Invalid-domain prediction accepted')
    return dict(serialization=True,arbitrary_names=True,train_only_affine=True,invalid_domain='passed' if model['backend']=='weighted_orthogonal_stabilized' else 'checked_by_adapter')
