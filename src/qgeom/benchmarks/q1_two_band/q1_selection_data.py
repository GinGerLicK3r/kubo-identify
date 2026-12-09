"""Label-blind Hamiltonian acquisition for the two-band Q1 neural comparison."""

import json
from pathlib import Path

import numpy as np

from qgeom.core.domain import periodic_grid
from qgeom.core.two_band import matrix
from qgeom.benchmarks.q1_two_band import q1_geometry, q1_isospectral_model, q1_kernel


def _textures(seed: int, count: int, prefix: str) -> list[dict]:
    """Independent angular textures from the same distribution for both splits."""
    rng = np.random.default_rng(seed)
    windings = [[1, 0], [0, 1], [1, 1], [1, -1]]
    return [
        {
            "id": f"{prefix}{i + 1:02d}",
            "theta0": float(rng.uniform(0.8, 2.2)),
            "theta": rng.uniform(-0.4, 0.4, 4).tolist(),
            "phi0": float(rng.uniform(-2, 2)),
            "phi": rng.uniform(-0.35, 0.35, 4).tolist(),
            "phases": rng.uniform(-3, 3, 8).tolist(),
            "winding": windings[int(rng.integers(len(windings)))],
        }
        for i in range(count)
    ]


def _geometry(x: np.ndarray, y: np.ndarray, params: dict, indices: np.ndarray) -> np.ndarray:
    """Numerical differences on full periodic projectors, sampled only afterward."""
    direction = q1_isospectral_model.texture(x, y, params)["n"]
    base = matrix(np.zeros_like(x), *np.moveaxis(direction, -1, 0))
    _, vectors = np.linalg.eigh(base)
    spacing = 2 * np.pi / x.shape[0]
    measured = q1_geometry.evaluate(vectors, spacing)
    channels = np.stack(
        [measured["gxy"], measured["gxx"], measured["dgxy"],
         q1_geometry.difference(measured["gxx"], spacing, 1)],
        axis=-1,
    ).reshape(-1, 4)[indices]
    if not np.isfinite(channels).all() or np.max(np.abs(channels.imag)) > 1e-10:
        raise ValueError("Invalid finite-difference projector features")
    return np.ascontiguousarray(channels.real)


def _spectral_inputs(x: np.ndarray, y: np.ndarray, config: dict) -> np.ndarray:
    values = q1_isospectral_model.spectral(x, y, config["spectrum"], config["r_coefficients"])
    if np.any(np.abs(values["d0"]) >= values["r"]):
        raise ValueError("Selected spectrum must have one filled and one empty band")
    return 2 * np.stack([values["r"], values["d0x"], values["d0y"]], axis=-1)


def _labels(x: np.ndarray, y: np.ndarray, params: dict, z: np.ndarray, config: dict) -> np.ndarray:
    """Independent microscopic derivative, with no geometry argument or target coefficients."""
    matrices = q1_isospectral_model.matrices(x, y, params, config["spectrum"], config["r_coefficients"])
    matrices["energies"], matrices["vectors"] = np.linalg.eigh(matrices["H"])
    direct = q1_kernel.direct_derivative(matrices)
    slopes = q1_kernel.spectral_sums(matrices)
    numerical_z = np.stack([direct["gap"], slopes["Sx"], slopes["Sy"]], axis=-1)
    if not np.allclose(numerical_z, z, rtol=1e-11, atol=1e-11):
        raise ValueError("Hamiltonian does not match the common spectral inputs")
    target = direct["Y_K"]
    if not np.isfinite(target).all() or np.max(np.abs(target.imag)) > 1e-10:
        raise ValueError("Invalid microscopic Kubo target")
    return np.ascontiguousarray(target.real)


def _dopt_order(geometry: np.ndarray, budget: int, ridge: float) -> tuple[list, list, list]:
    """Greedy mean gain in pointwise regularized log determinant, via the rank-one update."""
    if ridge <= 0:
        raise ValueError("D-optimal acquisition requires positive initial regularization")
    n_candidates, n_momenta, n_channels = geometry.shape
    scale = np.sqrt(np.mean(geometry ** 2, axis=(0, 1)))
    if np.any(scale == 0):
        raise ValueError("The candidate pool has an entirely absent geometric channel")
    design = geometry / scale
    gram = np.tile(ridge * np.eye(n_channels), (n_momenta, 1, 1))
    available = np.ones(n_candidates, dtype=bool)
    order, gains = [], []
    for _ in range(budget):
        # det(A + gg^T)/det(A) = 1 + g^T A^{-1}g at each common momentum.
        inverse = np.linalg.inv(gram)
        leverage = np.einsum("hki,kij,hkj->hk", design, inverse, design)
        gain = np.mean(np.log1p(leverage), axis=1)
        if not np.isfinite(gain).all():
            raise ValueError("Nonfinite D-optimal selection score")
        gain[~available] = -np.inf
        choice = int(np.argmax(gain))
        order.append(choice)
        gains.append(float(gain[choice]))
        available[choice] = False
        rows = design[choice]
        gram += rows[:, :, None] * rows[:, None, :]
    return order, gains, scale.tolist()


def prepare_selection_data(config: dict, output_dir: Path) -> dict:
    """Freeze all nested design prefixes before evaluating any response labels.

    The candidate geometry array uses zero-based candidate indices. The label
    dictionary contains just the union of the random and geometry-selected designs.
    Every training fit can access the rows of its own prefix at equal label cost.
    """
    n = config["grid_size"]
    n_pool, n_test = config["candidate_count"], config["test_count"]
    n_train_k, n_test_k = config["train_momenta"], config["test_momenta"]
    budgets, seeds = config["budgets"], config["seeds"]
    if not (0 < min(budgets) <= max(budgets) <= n_pool and len(seeds) == len(set(seeds))):
        raise ValueError("Invalid label budgets or repeated seeds")
    if config["pool_seed"] == config["test_seed"] or n_train_k + n_test_k > n * n:
        raise ValueError("Need separate texture streams and disjoint momentum samples")

    pool = _textures(config["pool_seed"], n_pool, "P")
    held_out = _textures(config["test_seed"], n_test, "T")
    common_indices = np.random.default_rng(config["momentum_seed"]).permutation(n * n)
    train_k = common_indices[:n_train_k]
    test_k = common_indices[n_train_k:n_train_k + n_test_k]
    x, y = periodic_grid(n)
    g_train = np.stack([_geometry(x, y, texture, train_k) for texture in pool])

    dopt_order, gains, scale = _dopt_order(g_train, max(budgets), config["dopt_ridge"])
    # Separate the acquisition stream from neural initialization and minibatches.
    random_orders = [
        np.random.default_rng(np.random.SeedSequence([seed, 41017])).permutation(n_pool)[:max(budgets)].tolist()
        for seed in seeds
    ]
    union = sorted(set(dopt_order).union(*random_orders))
    freeze = {
        "grid_size": n, "budgets": budgets, "paired_seeds": seeds,
        "candidate_textures": pool, "heldout_textures": held_out,
        "spectrum": config["spectrum"], "r_coefficients": config["r_coefficients"],
        "pool_seed": config["pool_seed"], "test_seed": config["test_seed"],
        "momentum_seed": config["momentum_seed"], "random_stream_tag": 41017,
        "indexing": "Zero-based candidate indices. Grid rows have flat index ix*grid_size + iy.",
        "train_momentum_indices": train_k.tolist(), "test_momentum_indices": test_k.tolist(),
        "geometry_channels": ["gxy", "gxx", "Dx_gxy", "Dy_gxx"],
        "dopt_ridge": config["dopt_ridge"], "candidate_geometry_rms_scale": scale,
        "dopt_mean_logdet_gains": gains, "dopt_order": dopt_order,
        "random_orders": random_orders, "training_label_union": union,
        "criterion": "Mean over training momenta of greedy pointwise logdet gain after candidate-pool column RMS scaling",
    }
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / "acquisition_freeze.json"
    serialized = json.dumps(freeze, indent=2, allow_nan=False) + "\n"
    if path.exists():
        if path.read_text(encoding="utf-8") != serialized:
            raise ValueError("Existing acquisition freeze differs from the requested design")
    else:
        temporary = path.with_suffix(".tmp")
        temporary.write_text(serialized, encoding="utf-8")
        temporary.replace(path)

    train_x, train_y = x.ravel()[train_k], y.ravel()[train_k]
    test_x, test_y = x.ravel()[test_k], y.ravel()[test_k]
    z_train = _spectral_inputs(train_x, train_y, config)
    z_test = _spectral_inputs(test_x, test_y, config)
    y_train_by_id = {i: _labels(train_x, train_y, pool[i], z_train, config) for i in union}
    g_test = np.stack([_geometry(x, y, texture, test_k) for texture in held_out])
    y_test = np.stack([_labels(test_x, test_y, texture, z_test, config) for texture in held_out])
    return {
        "z_train": z_train, "g_train": g_train, "y_train_by_id": y_train_by_id,
        "z_test": z_test, "g_test": g_test, "y_test": y_test,
        "dopt_order": dopt_order, "random_orders": random_orders, "freeze": freeze,
    }
