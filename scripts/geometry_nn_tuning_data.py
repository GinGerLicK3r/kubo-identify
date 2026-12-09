"""Frozen matched-spectrum data for the bounded Q1 coefficient-network tuning.

No work executes on import. ``prepare`` builds only training and validation
labels. ``make_tests`` requires a model-freeze receipt and is called afterward.
Geometry is measured by finite differences of numerical projectors. Targets
come from the independent matrix Kubo implementation, never a coefficient law.
"""

import hashlib
import json
from pathlib import Path

import numpy as np

from qgeom.benchmarks.q1_two_band.q1_selection_data import (
    _geometry, _labels, _spectral_inputs, _textures, periodic_grid,
)


ROOT = Path(__file__).resolve().parents[1]
CONFIG_SOURCE = ROOT / "configs/Q1_2B_SELECTION001.json"


def _write_json(path, value):
    path = Path(path)
    text = json.dumps(value, indent=2, allow_nan=False) + "\n"
    if path.exists():
        if path.read_text(encoding="utf-8") != text:
            raise ValueError(f"Refusing to replace a different frozen artifact: {path}")
        return
    path.write_text(text, encoding="utf-8")


def _digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _profiles(x, y, bounds, seed, r_coefficients):
    """Input-only rejection enforces the benchmark's fixed filling.

Scale and the three tilt parameters are sampled independently before imposing
|d0|<r. Invalid spectral profiles are resampled at the same k; no geometry or
response labels enter this acceptance rule.
"""
    rng = np.random.default_rng(seed)
    count = len(x)
    scales = rng.uniform(*bounds, size=count)
    tilts = rng.uniform(-0.25, 0.25, size=(3, count))
    r0, rx, ry, rm = r_coefficients
    base_r = r0 + rx * np.cos(x) + ry * np.cos(y) + rm * np.cos(x + y)
    sine = np.stack((np.sin(x), np.sin(y), np.sin(x + y)))
    rejections = 0
    iterations = 0
    while True:
        r = scales * base_r
        d0 = np.sum(tilts * sine, axis=0)
        invalid = np.flatnonzero(np.abs(d0) >= r)
        if not len(invalid):
            break
        iterations += 1
        if iterations > 100:
            raise ValueError("Could not generate admissible spectra within the frozen bounds")
        rejections += len(invalid)
        scales[invalid] = rng.uniform(*bounds, size=len(invalid))
        tilts[:, invalid] = rng.uniform(-0.25, 0.25, size=(3, len(invalid)))
    return {
        "seed": seed,
        "scale_bounds": list(bounds),
        "tilt_bounds": [-0.25, 0.25],
        "scale": scales.tolist(),
        "tilt": tilts.tolist(),
        "rejected_input_profiles": int(rejections),
        "rejection_rounds": iterations,
        "minimum_filling_margin": float(np.min(r - np.abs(d0))),
        "sampling_note": "Independent uniform proposals, conditioned only on |d0|<r; invalid proposals are resampled before any labels.",
    }


def _settings(config, profiles):
    return {
        **config,
        "spectrum": {
            "id": "independent_profile_per_momentum",
            "scale": np.asarray(profiles["scale"], dtype=float),
            "tilt": np.asarray(profiles["tilt"], dtype=float),
        },
    }


def _tomography(geometry, labels):
    """Training/validation-only coefficient tables inferred from G and y.

No analytical coefficient law appears in this module. Column scaling is local
to the supplied bundle; these scales do not normalize neural inputs.
"""
    scale = np.sqrt(np.mean(geometry**2, axis=(0, 1)))
    if np.any(scale <= 0):
        raise ValueError("A geometric channel is absent from this bundle")
    design = geometry.transpose(1, 0, 2) / scale
    u, singular, vt = np.linalg.svd(design, full_matrices=False)
    threshold = singular[:, :1] * 1e-12
    keep = singular > threshold
    inverse = np.divide(1.0, singular, out=np.zeros_like(singular), where=keep)
    projection = np.einsum("nha,nh->na", u, labels.T)
    coefficient = np.einsum("naj,na->nj", vt, inverse * projection) / scale
    predicted = np.einsum("hnc,nc->hn", geometry, coefficient)
    return coefficient, {
        "geometry_rms_scale": scale.tolist(),
        "rank_min": int(np.min(np.sum(keep, axis=1))),
        "rank_max": int(np.max(np.sum(keep, axis=1))),
        "column_scaled_condition_median": float(np.median(singular[:, 0] / singular[:, -1])),
        "column_scaled_condition_max": float(np.max(singular[:, 0] / singular[:, -1])),
        "tomography_relative_response_residual": float(np.linalg.norm(predicted - labels) / np.linalg.norm(labels)),
        "method": "Column-scaled batched SVD, rcond=1e-12; targets inferred from this bundle's G and independent Kubo y.",
    }


def _bundle(grid, indices, textures, profiles, config, include_tomography, geometry_override=None):
    x, y = (axis.ravel()[indices] for axis in grid)
    settings = _settings(config, profiles)
    z = _spectral_inputs(x, y, settings)
    geometry = (np.stack([_geometry(*grid, texture, indices) for texture in textures])
                if geometry_override is None else geometry_override)
    labels = np.stack([_labels(x, y, texture, z, settings) for texture in textures])
    if not (np.isfinite(z).all() and np.isfinite(geometry).all() and np.isfinite(labels).all()):
        raise ValueError("Nonfinite data")
    result = {"z": z, "g": geometry, "y": labels}
    checks = {
        "points": len(indices),
        "textures": len(textures),
        "scalar_kubo_labels": int(labels.size),
        "gap_min": float(z[:, 0].min()),
        "gap_max": float(z[:, 0].max()),
        "Sx_min": float(z[:, 1].min()),
        "Sx_max": float(z[:, 1].max()),
        "Sy_min": float(z[:, 2].min()),
        "Sy_max": float(z[:, 2].max()),
        "minimum_filling_margin": profiles["minimum_filling_margin"],
        "finite": True,
        "numeric_geometry_only": True,
        "independent_matrix_kubo_labels": True,
    }
    if include_tomography:
        result["c_hat"], tomography_checks = _tomography(geometry, labels)
        checks.update(tomography_checks)
    result["checks"] = checks
    return result


def _save_bundle(path, bundle):
    np.savez_compressed(path, **{k: v for k, v in bundle.items() if isinstance(v, np.ndarray)})


def prepare(out):
    """Freeze every split, including tests, then evaluate train/validation only."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    config = json.loads(CONFIG_SOURCE.read_text(encoding="utf-8"))
    config["grid_size"] = 256
    grid = periodic_grid(256)
    order = np.random.default_rng(1202004).permutation(256**2)
    indices = {"train": order[:512], "validation": order[512:768], "test": order[768:1280]}
    if set(indices["train"]) & set(indices["validation"]) or set(indices["train"]) & set(indices["test"]) or set(indices["validation"]) & set(indices["test"]):
        raise AssertionError("Momentum splits overlap")
    textures = {
        "train": _textures(1202001, 8, "TN_TRAIN_"),
        "validation": _textures(1202002, 4, "TN_VAL_"),
        "test": _textures(1202003, 8, "TN_TEST_"),
    }
    specs = {
        "train": ("train", (0.65, 1.35), 1202011),
        "validation": ("validation", (0.65, 1.35), 1202012),
        "in_domain": ("test", (0.65, 1.35), 1202013),
        "lower_gap": ("test", (0.40, 0.55), 1202014),
        "higher_gap": ("test", (1.60, 1.90), 1202015),
    }
    profiles = {}
    for name, (split, bounds, seed) in specs.items():
        x, y = (axis.ravel()[indices[split]] for axis in grid)
        profiles[name] = _profiles(x, y, bounds, seed, config["r_coefficients"])
    freeze = {
        "grid_size": 256,
        "geometry_channels": ["gxy", "gxx", "Dx_gxy", "Dy_gxx"],
        "spectral_inputs": ["Delta", "Sx", "Sy"],
        "momentum_seed": 1202004,
        "momentum_indices": {k: v.tolist() for k, v in indices.items()},
        "texture_seeds": {"train": 1202001, "validation": 1202002, "test": 1202003},
        "textures": textures,
        "r_coefficients": config["r_coefficients"],
        "profiles": profiles,
        "configuration_source": str(CONFIG_SOURCE.relative_to(ROOT)),
        "configuration_source_sha256": _digest(CONFIG_SOURCE),
        "source_module_sha256": _digest(__file__),
        "sample_scope": "Each momentum row has its own spectral parameters, representing a different globally defined periodic Hamiltonian evaluated at that k. Textures share that row's spectrum. Rows are not a BZ grid of one fixed Hamiltonian.",
        "training_data_policy": "Numerical projector finite differences and independent matrix Kubo labels only; no analytic geometry or source coefficient law.",
        "test_policy": "All test textures, momenta, spectral parameters, and input-only filling rejections frozen before training/validation labels; test labels evaluated only after model freeze.",
        "scope_limit": "Smooth globally parametrized angular textures; no general topological or arbitrary-Hamiltonian claim.",
    }
    freeze_path = out / "freeze_all_test_configuration.json"
    _write_json(freeze_path, freeze)
    bundles = {}
    for name in ("train", "validation"):
        bundles[name] = _bundle(grid, indices[name], textures[name], profiles[name], config, True)
        if name == "train" and bundles[name]["checks"]["rank_min"] != 4:
            raise ValueError("Training geometry lacks pointwise four-channel identifiability")
        _save_bundle(out / f"{name}_arrays.npz", bundles[name])
    _write_json(out / "training_validation_checks.json", {name: bundle["checks"] for name, bundle in bundles.items()})
    return {
        **bundles,
        "configuration": freeze,
        "metadata": {
            "grid_size": 256,
            "configuration_path": str(freeze_path),
            "configuration_sha256": _digest(freeze_path),
            "sample_scope": freeze["sample_scope"],
            "train_checks": bundles["train"]["checks"],
            "validation_checks": bundles["validation"]["checks"],
        },
        "configuration_path": str(freeze_path),
        "configuration_sha256": _digest(freeze_path),
        "base_config": config,
    }


def make_tests(data, out, model_freeze_path=None):
    """Evaluate frozen held-out profiles after the caller has frozen its models.

Pass the receipt path explicitly, or place model_freeze.json in this output
directory or its parent. The receipt is recorded by hash; its contents remain
the parent driver's responsibility. This module never retrains a model.
"""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    if model_freeze_path is None:
        candidates = (out / "model_freeze.json", out.parent / "model_freeze.json")
        model_freeze_path = next((p for p in candidates if p.exists()), None)
    if model_freeze_path is None or not Path(model_freeze_path).is_file():
        raise ValueError("Held-out labels require a saved model_freeze.json receipt")
    if _digest(data["configuration_path"]) != data["configuration_sha256"]:
        raise ValueError("Frozen test configuration changed")
    freeze = data["configuration"]
    config = data["base_config"]
    grid = periodic_grid(freeze["grid_size"])
    indices = np.asarray(freeze["momentum_indices"]["test"], dtype=int)
    textures = freeze["textures"]["test"]
    # Numerical and diagnostic continuum features are computed only after the
    # frozen-model receipt. The continuum features never enter prepare().
    from qgeom.benchmarks.q1_two_band import q1_isospectral_model
    geometry = np.stack([_geometry(*grid, texture, indices) for texture in textures])
    x, y = (axis.ravel()[indices] for axis in grid)
    analytic = np.stack([
        q1_isospectral_model.analytic_geometry(q1_isospectral_model.texture(x, y, texture))
        for texture in textures
    ])
    geometric_norm = np.linalg.norm(analytic.reshape(-1, 4), axis=0)
    fd_channel_error = np.linalg.norm((geometry - analytic).reshape(-1, 4), axis=0) / geometric_norm
    train_gap_min, train_gap_max = (float(np.min(data["train"]["z"][:, 0])),
                                    float(np.max(data["train"]["z"][:, 0])))
    tests = {}
    for name, profile_name in (("id", "in_domain"), ("lower_scale", "lower_gap"), ("higher_scale", "higher_gap")):
        tests[name] = _bundle(grid, indices, textures, freeze["profiles"][profile_name],
                              config, False, geometry_override=geometry)
        tests[name]["g_analytic"] = analytic
        gaps = tests[name]["z"][:, 0]
        tests[name]["checks"].update({
            "arm_label": name,
            "training_observed_gap_min": train_gap_min,
            "training_observed_gap_max": train_gap_max,
            "fraction_gap_below_observed_training_range": float(np.mean(gaps < train_gap_min)),
            "fraction_gap_above_observed_training_range": float(np.mean(gaps > train_gap_max)),
            "fraction_gap_outside_observed_training_range": float(np.mean((gaps < train_gap_min) | (gaps > train_gap_max))),
            "numerical_geometry_channel_relative_errors": fd_channel_error.tolist(),
            "analytic_geometry_role": "Post-freeze diagnostic only; never used for network training or selection.",
            "extrapolation_note": "Arm names refer to sampled gap scales; actual Delta extrapolation is quantified separately.",
        })
        _save_bundle(out / f"{name}_arrays.npz", tests[name])
    _write_json(out / "test_checks.json", {
        "model_freeze_path": str(model_freeze_path),
        "model_freeze_sha256": _digest(model_freeze_path),
        "configuration_sha256": data["configuration_sha256"],
        "arms": {name: bundle["checks"] for name, bundle in tests.items()},
    })
    return tests
