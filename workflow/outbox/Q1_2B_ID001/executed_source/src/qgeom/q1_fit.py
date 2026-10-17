"""Unconstrained least squares on a numeric scaled design; no physics inputs."""
import numpy as np


def solve_scaled(x, y, retained_columns):
    """Receive only scaled numerical features, real labels and column indices.

    The caller computes one full-library RMS scale per grid and reuses the N128
    scaled design for every ablation. No centering or target normalization.
    Exactly one lstsq call occurs here, without normal-equation inversion.
    """
    z = x[:, list(retained_columns)]
    b, residuals, rank, singular_values = np.linalg.lstsq(z, y, rcond=1e-12)
    prediction = z@b
    denominator = float(np.linalg.norm(z, 'fro')*(np.linalg.norm(prediction)+np.linalg.norm(y)))
    if denominator == 0:
        raise ArithmeticError('Unexpected zero stationarity denominator')
    stationarity = float(np.linalg.norm(z.T@(prediction-y))/denominator)
    return dict(scaled_coefficients=b.tolist(), rank=int(rank),
                scaled_singular_values=singular_values.tolist(),
                scaled_condition_number=float(singular_values[0]/singular_values[-1]) if singular_values[-1]>0 else None,
                solver_residual_sums=residuals.tolist(), stationarity=stationarity,
                stationarity_denominator=denominator, solver='numpy.linalg.lstsq', rcond=1e-12)
