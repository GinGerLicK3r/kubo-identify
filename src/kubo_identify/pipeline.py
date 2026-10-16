"""Compute labels and features independently, fit, and validate separate models."""
from __future__ import annotations
from dataclasses import dataclass, field
from hashlib import sha256
from time import perf_counter
from typing import Callable
import numpy as np
from .core import Case, InputError, MatrixContext, readonly, scalar, spectral_context
from .features import Library
from .identify import FitOptions, FitResult, fit, group_weights, leave_one_model_out


@dataclass(frozen=True)
class Reference:
    """User reference(context, scalar_control), including its physical conventions.

    This callback gets a MatrixContext, never a SpectralContext or fitted feature.
    It may implement a Kubo sum, resolvent, exact diagonalization or other oracle.
    """
    name: str
    function: Callable[[MatrixContext, float], complex]
    units: str = "user-defined"
    convention: str = "user-defined"

    def __post_init__(self):
        if not self.name.strip() or not callable(self.function):
            raise InputError("Reference needs a name and callable")


@dataclass(frozen=True)
class Dataset:
    features: np.ndarray
    labels: np.ndarray
    label_errors: np.ndarray
    groups: tuple[str, ...]
    rows: tuple[dict, ...]
    target_diagnostics: tuple[dict, ...]
    fingerprints: dict
    timing: dict
    feature_diagnostics: tuple[dict, ...] = ()


@dataclass(frozen=True)
class Problem:
    reference: Reference
    target: object
    library: Library
    training: tuple[Case, ...]
    validation: tuple[Case, ...]
    mode: str = "pointwise"
    fit_options: FitOptions = field(default_factory=FitOptions)
    gap_tolerance: float = 1e-8
    validation_atol: float = 1e-6
    validation_rtol: float = 1e-3
    name: str = "Candidate integrand identification"

    def __post_init__(self):
        object.__setattr__(self, "training", tuple(self.training))
        object.__setattr__(self, "validation", tuple(self.validation))
        if not self.training or not self.validation:
            raise InputError("Both training and separate-Hamiltonian validation cases are required")
        if self.mode not in ("pointwise", "integrated"):
            raise InputError("mode must be pointwise or integrated")
        if not all(np.isfinite([self.validation_atol, self.validation_rtol])) or min(
                self.validation_atol, self.validation_rtol) < 0:
            raise InputError("Validation tolerances must be finite and nonnegative")
        if not callable(getattr(self.target, "evaluate", None)) or not callable(getattr(self.target, "describe", None)):
            raise InputError("Target must provide evaluate(reference) and describe()")
        _check_split(self.training, self.validation)
        if self.mode == "integrated" and any(case.grid.weights is None for case in (*self.training, *self.validation)):
            raise InputError("Integrated mode requires explicit quadrature weights on every grid")


def _check_split(training, validation):
    train_names = {c.model.name for c in training}
    test_names = {c.model.name for c in validation}
    if train_names & test_names:
        raise InputError(f"Training/validation Hamiltonian IDs overlap: {train_names & test_names}")
    if any(a.model is b.model or a.model.matrix is b.model.matrix for a in training for b in validation):
        raise InputError("Training and validation reuse the same Hamiltonian object/callback")
    for cases in (training, validation):
        case_names = [c.name for c in cases]
        if len(set(case_names)) != len(case_names):
            raise InputError("Case names must be unique within a split (set Case.name for repeated models)")
        by_name = {}
        for case in cases:
            old = by_name.setdefault(case.model.name, case.model)
            if old is not case.model:
                raise InputError("One Hamiltonian ID refers to multiple objects within a split")


def _target_value(target, reference):
    result = target.evaluate(reference)
    scalar(result.value, "target label")
    if not np.isfinite(result.error_estimate) or result.error_estimate < 0:
        raise InputError("Target error_estimate must be finite and nonnegative")
    if not isinstance(result.diagnostics.get("converged"), (bool, np.bool_)):
        raise InputError("Custom target diagnostics must declare boolean 'converged'")
    return result


def compute_dataset(cases, reference, target, library, *, mode="pointwise", gap_tolerance=1e-8):
    if mode not in ("pointwise", "integrated"):
        raise InputError("Unknown data mode")
    cases = tuple(cases)
    if not cases:
        raise InputError("At least one case is required")
    labels, errors, diagnostics, rows, groups, fingerprints = [], [], [], [], [], {}
    # Entire label pass completes before any candidate is evaluated.
    start = perf_counter()
    for case in cases:
        contexts = [case.model.context(k, case.parameters) for k in case.grid.points]
        digest = sha256()
        digest.update(np.asarray(case.grid.points, dtype="<f8").tobytes())
        for context in contexts:
            digest.update(np.asarray(context.h, dtype="<c16").tobytes())
        fingerprints[case.name] = digest.hexdigest()
        if mode == "pointwise":
            for k, context in zip(case.grid.points, contexts):
                result = _target_value(target, lambda t, ctx=context: reference.function(ctx, t))
                labels.append(result.value)
                errors.append(result.error_estimate)
                diagnostics.append(result.diagnostics)
                rows.append({"case": case.name, "model": case.model.name, "k": k.tolist(),
                             "parameters": dict(case.parameters)})
                groups.append(case.model.name)
        else:
            if case.grid.weights is None:
                raise InputError("Integrated mode requires quadrature weights")
            def integrated(t):
                values = [scalar(reference.function(c, t), "reference") for c in contexts]
                return np.dot(case.grid.weights, values)
            result = _target_value(target, integrated)
            labels.append(result.value)
            errors.append(result.error_estimate)
            diagnostics.append(result.diagnostics)
            rows.append({"case": case.name, "model": case.model.name, "parameters": dict(case.parameters),
                         "quadrature_points": len(contexts), "weight_sum": float(sum(case.grid.weights))})
            groups.append(case.model.name)
    label_seconds = perf_counter()-start
    # Fresh eigensystems in a separate pass; the library receives no label array.
    start = perf_counter()
    features, feature_diagnostics = [], []
    for case in cases:
        values = np.asarray([library.evaluate(spectral_context(case.model, k, case.parameters,
                             gap_tolerance=gap_tolerance)) for k in case.grid.points])
        if mode == "pointwise":
            features.extend(values)
        else:
            aggregate = case.grid.weights @ values
            # Do not normalize machine-roundoff cancellation into an apparent
            # independent column. The bound scales with each candidate's units.
            roundoff = 64*np.finfo(float).eps*np.sum(abs(case.grid.weights[:, None]*values), axis=0)
            unresolved = abs(aggregate) <= roundoff
            features.append(np.where(unresolved, 0, aggregate))
            feature_diagnostics.append({"case": case.name,
                "raw_integrals": aggregate.tolist(), "roundoff_thresholds": roundoff.tolist(),
                "zeroed_candidate_indices": np.flatnonzero(unresolved).tolist(),
                "scope": "64*machine_epsilon*sum(abs(weight*feature)); cancellation check, not quadrature accuracy"})
    return Dataset(readonly(features, complex), readonly(labels, complex), readonly(errors, float),
                   tuple(groups), tuple(rows), tuple(diagnostics), fingerprints,
                   {"labels_seconds": label_seconds, "features_seconds": perf_counter()-start},
                   tuple(feature_diagnostics))


def metrics(dataset, fitted, atol, rtol):
    predicted = fitted.predict(dataset.features)
    residual = predicted-dataset.labels
    # Target error is reported separately and cannot silently relax acceptance.
    tolerance = atol+rtol*abs(dataset.labels)
    passed = abs(residual) <= tolerance
    rms = float(np.sqrt(np.mean(abs(dataset.labels)**2)))
    by_model = {}
    for group in sorted(set(dataset.groups)):
        mask = np.asarray(dataset.groups) == group
        by_model[group] = {"observations": int(sum(mask)),
                           "rmse": float(np.sqrt(np.mean(abs(residual[mask])**2))),
                           "max_abs_error": float(np.max(abs(residual[mask]))),
                           "passed": bool(np.all(passed[mask]))}
    return {"observations": len(residual), "rmse": float(np.sqrt(np.mean(abs(residual)**2))),
            "relative_l2": float(np.linalg.norm(residual)/np.linalg.norm(dataset.labels)) if rms else None,
            "max_abs_error": float(np.max(abs(residual))), "passed": bool(np.all(passed)),
            "failed_rows": np.flatnonzero(~passed).tolist(), "by_model": by_model,
            "max_target_error_estimate": float(max(dataset.label_errors)),
            "all_targets_converged": all(d["converged"] for d in dataset.target_diagnostics),
            "atol": atol, "rtol": rtol}


@dataclass(frozen=True)
class Recovery:
    problem: Problem
    fit: FitResult
    training: Dataset
    validation: Dataset
    diagnostics: dict
    status: str

    def save(self, directory):
        from .report import save_recovery
        return save_recovery(self, directory)


def recover(problem: Problem) -> Recovery:
    training = compute_dataset(problem.training, problem.reference, problem.target, problem.library,
                               mode=problem.mode, gap_tolerance=problem.gap_tolerance)
    fitted = fit(training.features, training.labels, problem.library.expressions,
                 options=problem.fit_options,
                 weights=group_weights(training.groups, problem.fit_options.balance_models))
    sensitivity = leave_one_model_out(training.features, training.labels, problem.library.expressions,
                                     training.groups, problem.fit_options)
    # Freeze fitted coefficients before any test labels/features are computed.
    validation = compute_dataset(problem.validation, problem.reference, problem.target, problem.library,
                                 mode=problem.mode, gap_tolerance=problem.gap_tolerance)
    duplicated = set(training.fingerprints.values()) & set(validation.fingerprints.values())
    if duplicated:
        raise InputError("Validation duplicates a training Hamiltonian on the identical sampled grid")
    train_metrics = metrics(training, fitted, problem.validation_atol, problem.validation_rtol)
    test_metrics = metrics(validation, fitted, problem.validation_atol, problem.validation_rtol)
    if not train_metrics["all_targets_converged"] or not test_metrics["all_targets_converged"]:
        status = "TARGET_UNRESOLVED"
    elif not train_metrics["passed"] or not test_metrics["passed"]:
        status = "MISMATCH"
    elif fitted.diagnostics["full_design"]["rank"] < len(problem.library.candidates):
        status = "VALIDATED_NONUNIQUE"
    else:
        status = "VALIDATED_ON_HELD_OUT_MODELS"
    warnings = list(fitted.diagnostics["warnings"])
    if problem.mode == "integrated":
        warnings.append("Integrated labels constrain integrals only; total derivatives and other quadrature-null terms remain ambiguous.")
        if any(d["zeroed_candidate_indices"] for data in (training, validation) for d in data.feature_diagnostics):
            warnings.append("Some feature integrals cancel to floating-point precision and were set to zero; raw integrals and unit-scaled thresholds are recorded.")
    warnings.append("Finite sampled agreement is evidence for a candidate expression, not an analytic identity or a complete library.")
    if any(c.model.derivative is None for c in (*problem.training, *problem.validation)):
        warnings.append("Some dH matrices use finite differences; vary difference_step and grid separately to assess discretization error.")
    return Recovery(problem, fitted, training, validation, {
        "training": train_metrics, "validation": test_metrics,
        "leave_one_model_out": sensitivity, "warnings": warnings,
        "split_audit": {"training_models": sorted(set(training.groups)),
                        "validation_models": sorted(set(validation.groups)),
                        "disjoint_ids": True, "shared_callback": False,
                        "identical_grid_duplicate_check": "passed",
                        "scope": "IDs, callback identity and exact sampled-matrix hashes; user must choose genuinely distinct Hamiltonians"},
        "independence": "Separate matrix/reference and spectral/library passes; validation evaluated only after fit is frozen",
    }, status)
