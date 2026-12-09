"""Random versus label-blind D-optimal acquisition for a coefficient network."""

import csv
import hashlib
import json
import os
import platform
from pathlib import Path

import numpy as np

from qgeom.benchmarks.q1_two_band.q1_selection_data import prepare_selection_data
from qgeom.benchmarks.q1_two_band.q1_selection_nn import (
    FittedNetwork, evaluate_network, fit_network,
)

ROOT = Path(__file__).resolve().parents[1]
TASK = "Q1_2B_SELECTION001"
METRICS = ("response_error_pct", "coefficient_error_pct", "tilt_coefficient_error_pct",
           "c1_error_pct", "c2_error_pct", "c3_error_pct", "c4_absolute_rms")


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    if os.environ.get("QGEOM_TASK_ID") != TASK or not os.environ.get("QGEOM_ACCOUNTED_RUN"):
        raise RuntimeError("Launch through the accounted project runner")
    output = Path(os.environ["QGEOM_OUTPUT_DIR"])
    plan_file = ROOT / "workflow/work" / TASK / "PLAN_FREEZE.json"
    plan = json.loads(plan_file.read_text(encoding="utf-8"))
    for name, expected in plan["sha256"].items():
        if digest(ROOT / name) != expected:
            raise RuntimeError(f"Frozen experiment input changed: {name}")
    config = json.loads((ROOT / "configs" / f"{TASK}.json").read_text(encoding="utf-8"))
    data = prepare_selection_data(config, output)
    acquisition = output / "acquisition_freeze.json"
    if not acquisition.exists():
        raise RuntimeError("Acquisition freeze is missing")
    models, design = {}, {}
    for replicate, seed in enumerate(config["seeds"]):
        for budget in config["budgets"]:
            for strategy, order in (("random", data["random_orders"][replicate]),
                                    ("geometry", data["dopt_order"])):
                subset = np.array(order[:budget], dtype=int)
                assert len(np.unique(subset)) == budget
                key = f"{strategy}_{budget}_{seed}"
                model = fit_network(
                    data["z_train"], data["g_train"][subset],
                    np.stack([data["y_train_by_id"][int(i)] for i in subset]),
                    seed=seed, **config["training"],
                )
                design[key] = {"strategy": strategy, "hamiltonians": budget, "seed": seed,
                               "candidate_indices": subset.tolist()}
                models.update({f"{key}__{name}": value for name, value in model.state_arrays().items()})
    # No test score or analytic coefficient target is evaluated until every fit is frozen.
    checkpoints = output / "networks.npz"
    np.savez(checkpoints, **models)
    write_json(output / "model_freeze.json", {
        "fits": design, "acquisition_sha256": digest(acquisition),
        "networks_sha256": digest(checkpoints), "plan_sha256": digest(plan_file),
    })
    scores, per_case = [], []
    with np.load(checkpoints, allow_pickle=False) as saved:
        for key, metadata in design.items():
            fields = {name: saved[f"{key}__{name}"] for name in
                      ("spectral_mean", "spectral_std", "hidden_affine", "output_affine")}
            result = evaluate_network(FittedNetwork(**fields), data["z_test"],
                                      data["g_test"], data["y_test"])
            row = {k: metadata[k] for k in ("strategy", "hamiltonians", "seed")}
            row.update({k: result[k] for k in METRICS})
            if not all(np.isfinite(row[k]) and row[k] >= 0 for k in METRICS):
                raise RuntimeError("Invalid held-out metric")
            scores.append(row)
            for idx, value in enumerate(result["per_case_response_error_pct"]):
                per_case.append({**{k: row[k] for k in ("strategy", "hamiltonians", "seed")},
                                 "test_texture_index": idx, "response_error_pct": value})
    write_rows(output / "seed_scores.csv", scores)
    write_rows(output / "test_texture_scores.csv", per_case)
    curves, paired = [], []
    for budget in config["budgets"]:
        by_arm = {}
        for strategy in ("random", "geometry"):
            rows = [r for r in scores if r["hamiltonians"] == budget and r["strategy"] == strategy]
            assert [r["seed"] for r in rows] == config["seeds"]
            by_arm[strategy] = rows
            stats = {"hamiltonians": budget, "strategy": strategy}
            for metric in METRICS:
                values = [r[metric] for r in rows]
                for name, reducer in (("mean", np.mean), ("min", np.min), ("max", np.max)):
                    stats[f"{metric}_{name}"] = float(reducer(values))
            curves.append(stats)
        for a, b in zip(by_arm["random"], by_arm["geometry"]):
            paired.append({"hamiltonians": budget, "seed": a["seed"],
                           **{f"geometry_minus_random_{m}": b[m] - a[m] for m in METRICS}})
    write_rows(output / "learning_curves.csv", curves)
    write_rows(output / "paired_differences.csv", paired)
    gap, sx, sy = data["z_test"].T
    truth = np.column_stack((sx / gap, -sy / gap, -np.ones_like(gap), np.zeros_like(gap)))
    geometry_reference = np.einsum("hkr,kr->hk", data["g_test"], truth)
    baseline = 100 * np.linalg.norm(geometry_reference - data["y_test"], axis=1) / np.linalg.norm(data["y_test"], axis=1)
    write_json(output / "run_summary.json", {
        "fits": len(scores), "independent_test_textures": config["test_count"],
        "distinct_training_textures_labeled_across_all_arms": len(data["y_train_by_id"]),
        "analytic_weights_with_numerical_geometry_heldout_response_pct": baseline.tolist(),
        "python": platform.python_version(), "numpy": np.__version__,
        "acquisition_freeze_sha256": digest(acquisition),
        "checkpoints_sha256": digest(checkpoints),
        "evaluated_after_all_models_frozen": True,
    })
    print(f"Completed {len(scores)} frozen fits. Results saved in {output}.")


if __name__ == "__main__":
    main()
