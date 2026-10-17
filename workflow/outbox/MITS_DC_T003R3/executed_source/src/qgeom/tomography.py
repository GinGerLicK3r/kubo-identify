"""Observable-independent overdetermined coefficient identification."""
import numpy as np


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
