"""Portable numerical artifacts and readable candidate-integrand reports."""
from __future__ import annotations
from dataclasses import asdict
from datetime import datetime, timezone
from hashlib import sha256
import inspect
import json
from pathlib import Path
import platform
import sys
import numpy as np
from .core import InputError, readonly
from .identify import FitOptions, FitResult, format_number


def jsonable(value):
    if isinstance(value, (complex, np.complexfloating)):
        return {"real": float(value.real), "imag": float(value.imag)}
    if isinstance(value, np.ndarray):
        return jsonable(value.tolist())
    if isinstance(value, np.generic):
        return jsonable(value.item())
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [jsonable(v) for v in value]
    return value


def source_info(function):
    info = {"module": getattr(function, "__module__", None),
            "qualname": getattr(function, "__qualname__", type(function).__name__)}
    try:
        source = inspect.getsource(function)
        info["source_sha256"] = sha256(source.encode()).hexdigest()
        info["source"] = source
    except (TypeError, OSError):
        info["source"] = None
    return info


def _case_info(case):
    return {"case": case.name, "model": case.model.name,
            "momentum_dimension": case.model.dimension,
            "metadata": dict(case.model.metadata), "parameters": dict(case.parameters),
            "points": case.grid.points, "weights": case.grid.weights,
            "hamiltonian": source_info(case.model.matrix),
            "derivative": source_info(case.model.derivative) if case.model.derivative else {
                "method": "five-point matrix finite difference", "step": case.model.difference_step}}


def _dataset_info(dataset):
    return {"rows": dataset.rows, "groups": dataset.groups,
            "target_diagnostics": dataset.target_diagnostics,
            "feature_diagnostics": dataset.feature_diagnostics,
            "fingerprints": dataset.fingerprints, "timing": dataset.timing}


def save_recovery(recovery, directory):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    outputs = [directory/name for name in ("report.json", "REPORT.md", "data.npz", "MANIFEST.sha256")]
    if any(path.exists() for path in outputs):
        raise FileExistsError("Report outputs already exist; choose a fresh output directory")
    p, fitted = recovery.problem, recovery.fit
    report = {
        "schema_version": 1, "package_version": "0.1.0",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "name": p.name, "status": recovery.status, "mode": p.mode,
        "candidate_integrand": fitted.expression,
        "reference": {"name": p.reference.name, "units": p.reference.units,
                      "convention": p.reference.convention, "callback": source_info(p.reference.function)},
        "target": p.target.describe(), "gap_tolerance": p.gap_tolerance,
        "fit": {"expressions": fitted.expressions, "coefficients": fitted.coefficients,
                "support": fitted.support, "options": asdict(fitted.options),
                "diagnostics": fitted.diagnostics},
        "library": [{"expression": c.expression, "units": c.units, "callback": source_info(c.function)}
                    for c in p.library.candidates],
        "training_cases": [_case_info(c) for c in p.training],
        "validation_cases": [_case_info(c) for c in p.validation],
        "training_data": _dataset_info(recovery.training),
        "validation_data": _dataset_info(recovery.validation),
        "diagnostics": recovery.diagnostics,
        "environment": {"python": sys.version, "numpy": np.__version__, "platform": platform.platform()},
        "reproducibility": "Callbacks are trusted Python. Source excerpts/hashes and metadata are recorded; retain the problem script and all dependencies/closure parameters.",
    }
    serialized = json.dumps(jsonable(report), indent=2, allow_nan=False)
    arrays = {}
    for split, dataset in (("training", recovery.training), ("validation", recovery.validation)):
        arrays.update({f"{split}_features": dataset.features, f"{split}_labels": dataset.labels,
                       f"{split}_label_errors": dataset.label_errors,
                       f"{split}_predictions": fitted.predict(dataset.features),
                       f"{split}_residuals": fitted.predict(dataset.features)-dataset.labels})
    np.savez_compressed(directory/"data.npz", **arrays)
    (directory/"report.json").write_text(serialized+"\n", encoding="utf-8")
    (directory/"REPORT.md").write_text(render_report(recovery), encoding="utf-8")
    manifest = "".join(f"{sha256(path.read_bytes()).hexdigest()}  {path.name}\n" for path in outputs[:-1])
    (directory/"MANIFEST.sha256").write_text(manifest, encoding="ascii")
    return directory/"REPORT.md"


def render_report(recovery):
    p, fitted, diagnostics = recovery.problem, recovery.fit, recovery.diagnostics
    lines = [f"# {p.name}", "", f"Status: **{recovery.status}**", "",
             "Recovered candidate integrand (numerical coefficients in the supplied units):", "",
             "```text", f"I(k) = {fitted.expression}", "```", "",
             f"Reference: {p.reference.name}. Units: {p.reference.units}.", "",
             f"Convention: {p.reference.convention}", "",
             "Target rule:", "", "```json", json.dumps(jsonable(p.target.describe()), indent=2), "```", "",
             f"Data mode: **{p.mode}**. " + (
                 "The fitted equality is between quadrature integrals. It does not uniquely determine a local integrand."
                 if p.mode == "integrated" else "Each row compares a local reference target with local candidate functions."), "",
             "## Coefficients", "", "| Candidate | Coefficient | Selected | Units of candidate |",
             "|---|---:|:---:|---|"]
    for j, candidate in enumerate(p.library.candidates):
        expression = candidate.expression.replace("|", "\\|")
        lines.append(f"| `{expression}` | {format_number(fitted.coefficients[j])} | "
                     f"{'yes' if j in fitted.support else 'no'} | {candidate.units} |")
    lines += ["", "## Separate-Hamiltonian validation", "",
              "Coefficients and options were frozen before validation evaluation. All acceptance tolerances are explicit; target error estimates do not relax them.", "",
              "| Split / Hamiltonian | Rows | RMSE | Maximum absolute residual | Pass |",
              "|---|---:|---:|---:|:---:|"]
    for split in ("training", "validation"):
        for model, result in diagnostics[split]["by_model"].items():
            lines.append(f"| {split} / {model} | {result['observations']} | {result['rmse']:.5g} | "
                         f"{result['max_abs_error']:.5g} | {result['passed']} |")
    full = fitted.diagnostics["full_design"]
    active = fitted.diagnostics["active_design"]
    lines += ["", "## Identification diagnostics", "",
              f"Method: {fitted.options.method}; scaled threshold: {fitted.options.threshold:g}; "
              f"{'real' if fitted.options.real_coefficients else 'complex'} coefficients.", "",
              f"Full design rank: {full['rank']}/{full['columns']}; selected rank: {active['rank']}/{active['columns']}. "
              f"Scaled full-design condition number: {full['condition']}.", "",
              f"Acceptance: abs(residual) <= {p.validation_atol:g} + {p.validation_rtol:g} * abs(label).", "",
              f"Maximum target error estimate: training {max(recovery.training.label_errors):.5g}; "
              f"validation {max(recovery.validation.label_errors):.5g}.", ""]
    sensitivity = diagnostics["leave_one_model_out"]
    if sensitivity["available"]:
        lines += ["Training-only leave-one-Hamiltonian-out sensitivity:", "",
                  "| Omitted training Hamiltonian | Prediction RMSE | Selected candidate indices |", "|---|---:|---|"]
        for fold in sensitivity["folds"]:
            lines.append(f"| {fold['held_out_training_model']} | {fold['rmse']:.5g} | {fold['support']} |")
        lines += ["", "Coefficient standard deviations and selection frequencies across these folds are stored in report.json. These are sensitivity diagnostics, not confidence intervals.", ""]
    else:
        lines += [sensitivity["reason"]+".", ""]
    lines += ["## Scope and limitations", ""] + [f"- {warning}" for warning in diagnostics["warnings"]]
    lines += ["- Independent evaluation means separate code paths and no label access through the feature API. It cannot prove independence of arbitrary user callbacks.",
              "- IDs/callbacks and identical-grid matrix hashes detect common split leakage; the user remains responsible for physically distinct validation Hamiltonians.",
              "- Built-in geometry assumes Hermitian matrices and isolated requested bands/subspaces. No gap regularization or band tracking across crossings is implicit.",
              "- Target refinement estimates exclude Hamiltonian truncation, quadrature, external solver error and any missing physics. Check those separately.",
              "- Singular-library null directions are expressed in scaled coefficient coordinates in report.json. Coefficients are never rounded to exact rational identities.", "",
              "## Evidence", "",
              "- `data.npz`: features, independently computed labels, target errors, predictions and residuals for both splits (load with allow_pickle=False).",
              "- `report.json`: full rules, candidate library, coefficients, rank/singular values, model split, per-row diagnostics, grids, source excerpts and environment.",
              "- `MANIFEST.sha256`: checksums of this report, JSON and numerical arrays.", "",
              "Timing (wall seconds, measured around each evaluation pass):", ""]
    for split, dataset in (("training", recovery.training), ("validation", recovery.validation)):
        lines.append(f"- {split}: labels {dataset.timing['labels_seconds']:.6f}; features {dataset.timing['features_seconds']:.6f}.")
    return "\n".join(lines)+"\n"


def load_fit(path):
    """Load coefficients without executing code or deserializing Python objects."""
    report = json.loads(Path(path).read_text(encoding="utf-8"))
    if report.get("schema_version") != 1:
        raise InputError("Unsupported report schema")
    data = report["fit"]
    coefficients = np.asarray([complex(x["real"], x["imag"]) if isinstance(x, dict) else complex(x)
                               for x in data["coefficients"]])
    if coefficients.shape != (len(data["expressions"]),) or not np.all(np.isfinite(coefficients)):
        raise InputError("Invalid saved coefficients")
    support = tuple(data["support"])
    if len(set(support)) != len(support) or any(not isinstance(j, int) or not 0 <= j < len(coefficients) for j in support):
        raise InputError("Invalid saved support")
    return FitResult(tuple(data["expressions"]), readonly(coefficients), support,
                     data["diagnostics"], FitOptions(**data["options"]))
