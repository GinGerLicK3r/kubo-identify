"""Matched response-only neural training for the Q1 acquisition experiment."""

from dataclasses import dataclass

import numpy as np


@dataclass
class FittedNetwork:
    """The last row of each affine matrix holds its bias."""

    spectral_mean: np.ndarray
    spectral_std: np.ndarray
    hidden_affine: np.ndarray
    output_affine: np.ndarray

    def state_arrays(self):
        """Numeric NPZ fields; reload with FittedNetwork(**fields)."""
        return {
            "spectral_mean": self.spectral_mean,
            "spectral_std": self.spectral_std,
            "hidden_affine": self.hidden_affine,
            "output_affine": self.output_affine,
        }

    def coefficients(self, spectra):
        inputs = (spectra - self.spectral_mean) / self.spectral_std
        hidden = np.tanh(inputs @ self.hidden_affine[:-1] + self.hidden_affine[-1])
        return hidden @ self.output_affine[:-1] + self.output_affine[-1]


def fit_network(z_train, geometry, labels, *, seed, steps=600, batch_size=64,
                learning_rate=0.003):
    """Fit the 244-parameter network from selected Kubo labels, with fixed updates.

    Spectra (K,3) are identical for all H Hamiltonians. The geometry (H,K,4)
    and labels (H,K) must list Hamiltonians in acquisition order. Matched
    seeds share initialization, minibatch texture slots and momenta.
    """
    z_train = np.asarray(z_train, dtype=float)
    geometry = np.asarray(geometry, dtype=float)
    labels = np.asarray(labels, dtype=float)
    n_cases, n_momenta = labels.shape
    if z_train.shape != (n_momenta, 3) or geometry.shape != (*labels.shape, 4):
        raise ValueError("Inconsistent dimensions for spectra, geometry and labels")
    if min(n_cases, n_momenta, steps, batch_size) < 1 or learning_rate <= 0:
        raise ValueError("Empty dataset or invalid training settings")

    spectral_mean = z_train.mean(axis=0)
    spectral_std = z_train.std(axis=0)
    spectral_std[spectral_std == 0] = 1.0
    inputs = (z_train - spectral_mean) / spectral_std
    # Scaling both geometry and labels implements relative response loss for each case.
    response_rms = np.sqrt(np.mean(labels**2, axis=1))
    if np.any(response_rms <= 0) or not np.isfinite(response_rms).all():
        raise ValueError("A training response has an invalid normalization")
    normalized_geometry = geometry / response_rms[:, None, None]
    normalized_labels = labels / response_rms[:, None]

    init_key, batch_key = np.random.SeedSequence(seed).spawn(2)
    init_rng = np.random.default_rng(init_key)
    batch_rng = np.random.default_rng(batch_key)
    # The flat buffer permits one vectorized Adam update on all four tensors.
    parameters = np.zeros(244)
    hidden_affine = parameters[:120].reshape(4, 30)
    output_affine = parameters[120:].reshape(31, 4)
    hidden_affine[:-1] = init_rng.normal(0, np.sqrt(2 / 33), size=(3, 30))
    output_affine[:-1] = init_rng.normal(0, np.sqrt(2 / 34), size=(30, 4))
    first_moment = np.zeros_like(parameters)
    second_moment = np.zeros_like(parameters)
    gradient = np.empty_like(parameters)
    hidden_gradient = gradient[:120].reshape(4, 30)
    output_gradient = gradient[120:].reshape(31, 4)
    case_batches = batch_rng.integers(n_cases, size=(steps, batch_size))
    momentum_batches = batch_rng.integers(n_momenta, size=(steps, batch_size))

    for step, (cases, momenta) in enumerate(zip(case_batches, momentum_batches), 1):
        batch_inputs = inputs[momenta]
        batch_geometry = normalized_geometry[cases, momenta]
        hidden = np.tanh(batch_inputs @ hidden_affine[:-1] + hidden_affine[-1])
        coefficients = hidden @ output_affine[:-1] + output_affine[-1]
        predictions = np.sum(coefficients * batch_geometry, axis=1)
        residual = predictions - normalized_labels[cases, momenta]
        coefficient_gradient = (2 / batch_size) * residual[:, None] * batch_geometry
        output_gradient[:-1] = hidden.T @ coefficient_gradient
        output_gradient[-1] = coefficient_gradient.sum(axis=0)
        hidden_delta = (coefficient_gradient @ output_affine[:-1].T) * (1 - hidden**2)
        hidden_gradient[:-1] = batch_inputs.T @ hidden_delta
        hidden_gradient[-1] = hidden_delta.sum(axis=0)

        first_moment *= 0.9
        first_moment += 0.1 * gradient
        second_moment *= 0.999
        second_moment += 0.001 * gradient**2
        adjusted_step = learning_rate / (1 - 0.9**step)
        denominator = np.sqrt(second_moment / (1 - 0.999**step)) + 1e-8
        parameters -= adjusted_step * first_moment / denominator

    if not np.isfinite(parameters).all():
        raise FloatingPointError("Nonfinite trained coefficient network")
    return FittedNetwork(spectral_mean, spectral_std, hidden_affine, output_affine)


def evaluate_network(model, z_test, geometry, labels):
    """Score a frozen fit. The analytic coefficient law enters only here.

    Response error equally weights held-out textures. Coefficient error is a
    joint relative Frobenius norm across momenta and the four channels. The
    identically zero fourth channel contributes to its numerator. Its separate
    channel diagnostic is absolute RMS in native coefficient units.
    """
    z_test = np.asarray(z_test, dtype=float)
    geometry = np.asarray(geometry, dtype=float)
    labels = np.asarray(labels, dtype=float)
    if geometry.shape != (*labels.shape, 4) or z_test.shape != (labels.shape[1], 3):
        raise ValueError("Inconsistent held-out array dimensions")
    gap, slope_x, slope_y = z_test.T
    if np.any(gap <= 0):
        raise ValueError("Encountered a nonpositive reference gap")
    reference = np.column_stack((slope_x / gap, -slope_y / gap,
                                 -np.ones_like(gap), np.zeros_like(gap)))
    coefficients = model.coefficients(z_test)
    coefficient_diff = coefficients - reference
    response = np.einsum("hkr,kr->hk", geometry, coefficients)
    label_norm = np.linalg.norm(labels, axis=1)
    if np.any(label_norm == 0):
        raise ValueError("Held-out response has zero relative-error denominator")
    per_case = 100 * np.linalg.norm(response - labels, axis=1) / label_norm
    channel_norms = np.linalg.norm(reference[:, :3], axis=0)
    if np.any(channel_norms == 0):
        raise ValueError("The evaluation profile must excite both tilt channels")
    per_channel = 100 * np.linalg.norm(coefficient_diff[:, :3], axis=0) / channel_norms
    return {
        "response_error_pct": float(np.mean(per_case)),
        "coefficient_error_pct": float(
            100 * np.linalg.norm(coefficient_diff) / np.linalg.norm(reference)),
        "tilt_coefficient_error_pct": float(
            100 * np.linalg.norm(coefficient_diff[:, :2]) / np.linalg.norm(reference[:, :2])),
        "c1_error_pct": float(per_channel[0]),
        "c2_error_pct": float(per_channel[1]),
        "c3_error_pct": float(per_channel[2]),
        "c4_absolute_rms": float(np.sqrt(np.mean(coefficient_diff[:, 3]**2))),
        "per_case_response_error_pct": per_case.tolist(),
    }
