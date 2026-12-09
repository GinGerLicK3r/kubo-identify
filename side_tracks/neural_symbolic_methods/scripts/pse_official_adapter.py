"""Bounded adapter to the unmodified official PSE implementation.

Call only within the project's accounted scientific runner. This file does not
generate data, read a reference formula, or run anything on import.
"""
from pathlib import Path
import contextlib
import json
import sys
import time
import traceback


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "tmp/PSE"


def fit_official_pse(X, y, *, time_limit=15, seed=17001, output_path=None):
    """Fit raw inputs and return the complete PSE Pareto frontier.

    The official solver's stage timer is checked between iterations, not inside
    an individual Powell solve or GP episode. The caller must also impose an
    accounted subprocess timeout. An exception is recorded and then returned;
    an external process kill can only preserve the already-written STARTED row.
    """
    started = time.monotonic()
    path = Path(output_path) if output_path is not None else None
    row = {
        "status": "STARTED",
        "implementation": "official intell-sci-comput/PSE model.regressor.PSRN_Regressor",
        "source_modified": False,
        "token_generator": "GP",
        "seed": seed,
        "stage_time_limit_seconds": time_limit,
        "raw_input_count": int(X.shape[1]),
        "operators": ["Add", "Mul", "Sub", "Div", "Identity"],
        "n_symbol_layers": 2,
        "n_inputs": int(X.shape[1]) + 1,
        "use_const": True,
        "use_dr_mask": False,
        "device": "cpu",
        "candidate_precision": "official float32 path",
        "reference_probe": None,
    }

    def save():
        if path is not None:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(row, indent=2), encoding="utf-8")

    save()
    log = path.with_suffix(".log").open("w", encoding="utf-8") if path else None
    try:
        with contextlib.ExitStack() as stack:
            if log is not None:
                stack.enter_context(log)
                stack.enter_context(contextlib.redirect_stdout(log))
                stack.enter_context(contextlib.redirect_stderr(log))
            sys.path.insert(0, str(SOURCE))
            import random
            import numpy as np
            import torch
            import yaml
            from model.regressor import PSRN_Regressor

            torch.set_num_threads(2)
            np.random.seed(seed)
            random.seed(seed)
            torch.manual_seed(seed)
            cfg = yaml.safe_load((SOURCE / "token_generator_config.yaml").read_text())
            # The same arithmetic grammar applies to the GP token generator.
            cfg["GP"]["base"]["tokens"] = ["Add", "Sub", "Mul", "Div"]
            nvars = int(X.shape[1])
            reg = PSRN_Regressor(
                variables=[f"x{i}" for i in range(nvars)],
                operators=row["operators"],
                n_symbol_layers=2,
                n_inputs=nvars + 1,
                use_dr_mask=False,
                use_const=True,
                n_sample_variables=nvars,
                token_generator="GP",
                token_generator_config=cfg,
                stage_config={
                    "default": {
                        "operators": row["operators"],
                        "time_limit": time_limit,
                        "n_psrn_inputs": nvars + 1,
                        "n_sample_variables": nvars,
                    },
                    "stages": [{}],
                },
                device="cpu",
            )
            # No known-expression probe and no held-out observations are passed.
            _, frontier = reg.fit(
                np.asarray(X), np.asarray(y).reshape(-1, 1),
                n_down_sample=min(32, len(X)),
                use_threshold=False,
                probe=None,
                prun_const=True,
                prun_ndigit=6,
                real_time_display=False,
                top_k=5,
            )
            row["candidates"] = [
                {
                    "expression": str(expr), "reward": float(reward),
                    "official_training_mse": float(mse), "complexity": int(complexity),
                }
                for expr, reward, mse, complexity in frontier
            ]
            row["status"] = "COMPLETE"
    except Exception as exc:
        row["status"] = "ERROR"
        row["error"] = repr(exc)
        row["traceback"] = traceback.format_exc()
    finally:
        row["elapsed_seconds"] = time.monotonic() - started
        save()
    return row
