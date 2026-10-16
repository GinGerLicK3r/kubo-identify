"""Render vector plots from frozen records; never solve or fit physics."""
from pathlib import Path
import hashlib
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "artifacts/paper_build"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix", "pdf.fonttype": 42, "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False})

def read_json(relative):
    return json.loads((ROOT / relative).read_text(encoding="utf-8-sig"))

freeze = read_json("workflow/outbox/Q1_2B_T005/SELECTION_FREEZE.json")
primary = {h: read_json(f"workflow/outbox/Q1_2B_T006/PRIMARY_{h}.json") for h in ("H7", "H8")}
errors = {h: item["relative_l2"] for h, item in freeze["selected"]["errors"].items()}
errors.update({h: item["error"]["relative_l2"] for h, item in primary.items()})
colors = ["#446d96"] * 4 + ["#a57324"] * 2 + ["#20806e"] * 2
fig, ax = plt.subplots(figsize=(8.2, 2.75), layout="constrained")
values = np.array(list(errors.values())) * 100
ax.bar(list(errors), values, color=colors, width=0.65)
for i, v in enumerate(values):
    ax.text(i, v + .004, f"{v:.4f}", ha="center", fontsize=9)
ax.set(ylabel="Relative L2 error (%)", ylim=(0, .20))
ax.set_axisbelow(True)
ax.grid(axis="y", color="#e5e8ea")
for x, txt, col in [(1.5, "TRAIN", colors[0]), (4.5, "VALIDATION", colors[4]), (6.5, "FROZEN TEST", colors[6])]:
    ax.text(x, .187, txt, ha="center", color=col, fontsize=9, weight="bold")
fig.savefig(OUT / "full_grid_errors.pdf")
plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(8.2, 2.8), layout="constrained")
beta = np.array(freeze["selected"]["beta"])[[0, 3, 7]]
reference = np.array([1., -1., -1.])
axes[0].bar(range(3), 100 * (beta / reference - 1), color="#446d96", width=.55)
axes[0].set_xticks(range(3), [r"$S_xg_{xy}/\Delta$", r"$S_yg_{xx}/\Delta$", r"$D_xg_{xy}$"])
axes[0].set(ylabel="Magnitude deviation from source (%)", ylim=(0, .18), title="(a) Frozen coefficient deviations")
axes[0].grid(axis="y", alpha=.2)
axes[0].set_axisbelow(True)
for h, col in [("H7", colors[6]), ("H8", "#8b5a9c")]:
    w = np.load(ROOT / f"workflow/outbox/Q1_2B_T006/witnesses/{h}_N256.npz")
    axes[1].scatter(w["Y_K"].real, w["prediction"].real, label=h, c=col, s=35)
lo, hi = axes[1].get_xlim()
axes[1].plot([lo, hi], [lo, hi], c="#a5a9ac", lw=1, zorder=0)
axes[1].set(xlabel=r"Direct Kubo $Y_K$", ylabel=r"Frozen prediction $\widehat{Y}$",
            title="(b) Eight saved witness points")
axes[1].legend(frameon=False, fontsize=9)
fig.savefig(OUT / "coefficient_witness.pdf")
plt.close(fig)

inputs = ["workflow/outbox/Q1_2B_T005/SELECTION_FREEZE.json",
          "workflow/outbox/Q1_2B_T006/PRIMARY_H7.json", "workflow/outbox/Q1_2B_T006/PRIMARY_H8.json",
          "workflow/outbox/Q1_2B_T006/source_diagnostics.csv", "configs/Q1_2B_T005.json", "configs/Q1_2B_T006.json"]
inputs += [f"workflow/outbox/Q1_2B_T006/witnesses/{h}_N256.npz" for h in ("H7", "H8")]
provenance = {"operation": "Read-only presentation of frozen evidence; no solves or fits",
              "input_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in inputs},
              "full_grid_relative_l2": errors, "equation_source": "docs/paper/supplement.tex"}
(ROOT / "docs/paper/figure_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
print(f"Rendered two vector figures to {OUT}")
