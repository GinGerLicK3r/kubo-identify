"""Scaled linear least squares and sequential thresholded least squares (STLSQ)."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .core import InputError, readonly


@dataclass(frozen=True)
class FitOptions:
    method: str = "stlsq"
    threshold: float = 1e-3
    real_coefficients: bool = True
    max_iterations: int = 100
    rcond: float = 1e-10
    balance_models: bool = True

    def __post_init__(self):
        if self.method not in ("linear", "stlsq"):
            raise InputError("method must be linear or stlsq")
        if not np.isfinite(self.threshold) or self.threshold < 0:
            raise InputError("threshold must be nonnegative and finite")
        if not np.isfinite(self.rcond) or not 0 < self.rcond < 1:
            raise InputError("rcond must be between zero and one")
        if not isinstance(self.max_iterations, int) or self.max_iterations < 1:
            raise InputError("max_iterations must be a positive integer")


@dataclass(frozen=True)
class FitResult:
    expressions: tuple[str, ...]
    coefficients: np.ndarray
    support: tuple[int, ...]
    diagnostics: dict
    options: FitOptions

    def predict(self, features):
        features = np.asarray(features)
        if features.ndim != 2 or features.shape[1] != len(self.coefficients) or not np.all(np.isfinite(features)):
            raise InputError("Prediction features must be finite and match the fitted library")
        return features @ self.coefficients

    @property
    def expression(self):
        if not self.support:
            return "0"
        return " + ".join(f"({format_number(self.coefficients[j])}) * {self.expressions[j]}"
                          for j in self.support)


def format_number(value):
    z = complex(value)
    if z.imag == 0:
        return f"{z.real:.10g}"
    return f"{z.real:.10g}{z.imag:+.10g}j"


def _svd_info(matrix, rcond):
    # Retain all right null vectors without allocating an observations^2 U.
    _, values, vh = np.linalg.svd(matrix, full_matrices=matrix.shape[0] < matrix.shape[1])
    rank = int(np.sum(values > (values[0]*rcond if len(values) else 0)))
    p = matrix.shape[1]
    condition = float(values[0]/values[-1]) if p and rank == p else None
    return {"rank": rank, "columns": p, "condition": condition,
            "singular_values": values.tolist(), "null_directions_scaled": vh[rank:].conj().tolist()}


def fit(features, labels, expressions, *, options=None, weights=None) -> FitResult:
    options = options or FitOptions()
    x, y = np.asarray(features, complex), np.asarray(labels, complex)
    expressions = tuple(expressions)
    if x.ndim != 2 or not x.shape[0] or not x.shape[1] or y.shape != (len(x),):
        raise InputError("Expected nonempty X[observations,candidates] and y[observations]")
    if x.shape[1] != len(expressions) or len(set(expressions)) != len(expressions):
        raise InputError("Unique expressions must match feature columns")
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
        raise InputError("Nonfinite labels/features cannot be fitted")
    w = np.ones(len(y)) if weights is None else np.asarray(weights, float)
    if w.shape != y.shape or not np.all(np.isfinite(w)) or np.any(w <= 0):
        raise InputError("Fit weights must be positive and finite, one per observation")
    w = w/w.mean()
    scales = np.sqrt(np.average(abs(x)**2, axis=0, weights=w))
    usable = scales > np.finfo(float).tiny
    safe_scales = np.where(usable, scales, 1)
    response_scale = float(np.sqrt(np.average(abs(y)**2, weights=w))) or 1.0
    design = (x/safe_scales)*np.sqrt(w[:, None])
    response = (y/response_scale)*np.sqrt(w)
    if options.real_coefficients:
        design = np.vstack((design.real, design.imag))
        response = np.concatenate((response.real, response.imag))
    support = np.flatnonzero(usable)
    beta = np.zeros(x.shape[1], dtype=float if options.real_coefficients else complex)
    history = []
    for _ in range(options.max_iterations):
        beta[:] = 0
        if len(support):
            beta[support] = np.linalg.lstsq(design[:, support], response, rcond=options.rcond)[0]
        history.append(support.tolist())
        if options.method == "linear":
            break
        retained = support[abs(beta[support]) >= options.threshold]
        if np.array_equal(retained, support):
            break
        support = retained
    else:
        raise InputError("STLSQ did not converge within max_iterations")
    coefficients = beta*response_scale/safe_scales
    full = _svd_info(design, options.rcond)
    active = _svd_info(design[:, support], options.rcond) if len(support) else {
        "rank": 0, "columns": 0, "condition": None, "singular_values": [], "null_directions_scaled": []}
    warnings = []
    if full["rank"] < x.shape[1]:
        warnings.append("Candidate library is rank deficient: coefficient representation is nonunique on training data.")
    if active["rank"] < len(support):
        warnings.append("Selected coefficients are not individually identifiable.")
    if full["condition"] is not None and full["condition"] > 1e6:
        warnings.append("Candidate library is ill conditioned; coefficient sensitivity can be large.")
    if not len(support):
        warnings.append("No candidate survived; the recovered expression is zero.")
    diagnostics = {
        "full_design": full, "active_design": active,
        "column_rms": scales.tolist(), "response_rms": response_scale,
        "scaled_coefficients": beta.tolist(), "zero_columns": np.flatnonzero(~usable).tolist(),
        "support_history": history, "warnings": warnings,
        "threshold_definition": "Absolute scaled coefficient: column RMS contribution / response RMS",
        "intercept": "None unless explicitly supplied as a constant candidate",
        "training_rmse": float(np.sqrt(np.mean(abs(x@coefficients-y)**2))),
    }
    return FitResult(expressions, readonly(coefficients), tuple(map(int, support)), diagnostics, options)


def group_weights(groups, balance=True):
    groups = np.asarray(groups)
    if not balance:
        return np.ones(len(groups))
    return np.asarray([1/np.count_nonzero(groups == group) for group in groups])


def leave_one_model_out(features, labels, expressions, groups, options):
    """Training-only sensitivity diagnostic; never selects options on test labels."""
    groups = np.asarray(groups)
    unique = sorted(set(groups))
    if len(unique) < 2:
        return {"available": False, "reason": "Need at least two training Hamiltonians"}
    records, coefficients = [], []
    for group in unique:
        train = groups != group
        fitted = fit(features[train], labels[train], expressions, options=options,
                     weights=group_weights(groups[train], options.balance_models))
        error = fitted.predict(features[~train])-labels[~train]
        coefficients.append(fitted.coefficients)
        records.append({"held_out_training_model": group,
                        "rmse": float(np.sqrt(np.mean(abs(error)**2))),
                        "support": list(fitted.support), "coefficients": fitted.coefficients.tolist()})
    coefficients = np.asarray(coefficients)
    return {"available": True, "folds": records,
            "coefficient_std": np.std(coefficients, axis=0).tolist(),
            "support_frequency": np.mean(abs(coefficients) > 0, axis=0).tolist(),
            "scope": "Training-model sensitivity; not a confidence interval or validation tuning"}
