"""Observable-independent overdetermined coefficient identification."""
import numpy as np
from dataclasses import dataclass
from qgeom.results.serialization import save_record, load_record
from qgeom.validation.provenance import content_hash, jsonable


@dataclass
class TomographyResult:
    coefficients: np.ndarray
    subset_coefficients: np.ndarray
    checks: list
    spectral_coordinates: dict
    group_ids: list
    provenance: dict
    accepted: bool

    def to_dict(self): return jsonable(vars(self))
    def save(self,path): save_record(path,'tomography',self.to_dict())

    @classmethod
    def load(cls,path):
        value=load_record(path,'tomography')
        for key in ('coefficients','subset_coefficients'): value[key]=np.asarray(value[key])
        return cls(**value)


def tomograph_coefficients(raw_labels,structure_matrix,spectral_coordinates,group_ids,conditioning_policy):
    labels=np.asarray(raw_labels)
    if np.iscomplexobj(labels) and np.max(np.abs(labels.imag))>conditioning_policy.get('imaginary_tolerance',1e-10):
        raise ValueError('Significant imaginary raw label cannot be silently discarded')
    result=coefficient_tomography(structure_matrix,labels.real,conditioning_policy['subsets'],
                                 conditioning_policy.get('near_zero_norm',1e-12))
    size=len(result['coefficients'])
    if len(group_ids)!=size or len(set(group_ids))!=size:
        raise ValueError('One unique group ID required per spectrum')
    if not spectral_coordinates or any(np.asarray(v).shape!=(size,) for v in spectral_coordinates.values()):
        raise ValueError('One coordinate value required per group')
    count=result['coefficients'].shape[1]
    for check in result['checks']:
        check['accepted']=bool(check['rank']==count and check['subset_ranks']==[count,count]
            and check['condition'] is not None and check['condition']<=conditioning_policy['max_condition']
            and (check['reconstruction_absolute_rms'] if check['label_norm']<check['near_zero_norm'] else check['reconstruction_relative_l2'])<=conditioning_policy['max_residual']
            and (check['subset_absolute_discrepancy'] if check['subset_metric']=='absolute' else check['subset_relative_discrepancy'])<=conditioning_policy['max_subset_discrepancy'])
    return TomographyResult(**result,spectral_coordinates=jsonable(spectral_coordinates),group_ids=list(group_ids),
        provenance=dict(structure_matrix_hash=content_hash(structure_matrix),raw_labels_real_hash=content_hash(labels.real),
                        raw_labels_imaginary_hash=content_hash(labels.imag),conditioning_policy=conditioning_policy),
        accepted=all(r['accepted'] for r in result['checks']))


def coefficient_tomography(structures, labels, subsets, near_zero_norm=1e-12):
    """Solve each independent table row; return evidence without hiding failures.

    structures: (points, measurements, coefficients), labels: (points, measurements).
    The two disjoint subsets measure repeatability, not regularization or selection.
    Physics and jet generation belong to the caller.
    """
    design = np.asarray(structures, dtype=float)
    target = np.asarray(labels, dtype=float)
    if design.ndim != 3 or target.shape != design.shape[:2]:
        raise ValueError('Incompatible tomography shapes')
    if not np.isfinite(design).all() or not np.isfinite(target).all():
        raise ValueError('Nonfinite tomography input')
    if len(subsets) != 2 or set(subsets[0]) & set(subsets[1]):
        raise ValueError('Two disjoint independent subsets required')
    if any(len(s) < design.shape[2] or min(s) < 0 or max(s) >= design.shape[1] for s in subsets):
        raise ValueError('Invalid subset indices')
    coefficients, subcoefficients, checks = [], [], []
    for matrix, values in zip(design, target):
        coef, _, rank, singular = np.linalg.lstsq(matrix, values, rcond=None)
        subfits = [np.linalg.lstsq(matrix[s], values[s], rcond=None) for s in subsets]
        residual = np.linalg.norm(matrix @ coef - values)
        norm = np.linalg.norm(values)
        discrepancy = np.linalg.norm(subfits[0][0] - subfits[1][0])
        cnorm = np.linalg.norm(coef)
        coefficients.append(coef)
        subcoefficients.append([s[0] for s in subfits])
        condition = float(singular[0]/singular[-1]) if singular[-1] > 0 else None
        checks.append(dict(rank=int(rank), condition=condition,
            reconstruction_relative_l2=float(residual/max(norm, near_zero_norm)),
            reconstruction_absolute_rms=float(residual/np.sqrt(len(values))),
            label_norm=float(norm), coefficient_norm=float(cnorm),
            subset_ranks=[int(s[2]) for s in subfits],
            subset_conditions=[float(s[3][0]/s[3][-1]) if s[3][-1] > 0 else None for s in subfits],
            subset_relative_discrepancy=float(discrepancy/max(cnorm,near_zero_norm)),
            subset_absolute_discrepancy=float(discrepancy),
            subset_metric='absolute' if cnorm < near_zero_norm else 'relative',
            near_zero_norm=float(near_zero_norm)))
    return dict(coefficients=np.asarray(coefficients), subset_coefficients=np.asarray(subcoefficients), checks=checks)
