"""Render equations and plots from frozen records; never solve or fit physics."""
from pathlib import Path
import csv
import hashlib
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "artifacts/paper_build"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False})

EQUATIONS = {
    "ham": r"H(\mathbf{k})=d_0(\mathbf{k})I+\mathbf{d}(\mathbf{k})\cdot\boldsymbol{\sigma}",
    "d0": r"d_0=a\sin k_x+b\sin k_y+c\sin(k_x+k_y)",
    "dx": r"d_x=s[t_x\sin k_x+u\sin(k_x+k_y)]",
    "dy": r"d_y=s[t_y\sin k_y+v\sin(k_x-k_y)]",
    "dz": r"d_z=s[m+z_x\cos k_x+z_y\cos k_y+z_m\cos(k_x+k_y)]",
    "energy": r"\epsilon_{V,C}=d_0\mp|\mathbf{d}|,\quad\Delta=2|\mathbf{d}|",
    "slope": r"S_i=\partial_i\epsilon_V+\partial_i\epsilon_C=2\partial_i d_0",
    "geom": r"g_{ij}^{\rm FD}=\frac{1}{2}\operatorname{Re}\operatorname{Tr}(P_i P_j)",
    "fd": r"P_i(\mathbf{k})=\frac{P(\mathbf{k}+h\hat{\mathbf{e}}_i)-P(\mathbf{k}-h\hat{\mathbf{e}}_i)}{2h}",
    "current": r"J_i=\partial_i H,\quad P=|u_V\rangle\langle u_V|,\quad Q=I-P",
    "F": r"F_{ij}(\mathbf{k},\mathbf{q})=\operatorname{Tr}[P(\mathbf{k})J_i(\mathbf{k}+\mathbf{q}/2)Q(\mathbf{k}+\mathbf{q})J_j(\mathbf{k}+\mathbf{q}/2)]",
    "G": r"G_{ij}(\mathbf{k},\mathbf{q})=\frac{F_{ij}(\mathbf{k},\mathbf{q})}{[\epsilon_V(\mathbf{k})-\epsilon_C(\mathbf{k}+\mathbf{q})]^2}",
    "K": r"K_{ij}(\mathbf{k},\mathbf{q})=-i[G_{ij}(\mathbf{k},\mathbf{q})-G_{ji}(\mathbf{k},-\mathbf{q})]",
    "sym": r"K_S=\frac{K_{xy}+K_{yx}}{2},\quad Y_K=\left.\frac{1}{i}\partial_{q_x}K_S\right|_{q_x=0}",
    "sigma": r"\sigma_S^{\rm red}=i q_x\int_{\rm BZ}\frac{d^2k}{(2\pi)^2}Y_K(\mathbf{k})+O(q_x^3)",
    "qder": r"Q_x^{\rm eig}=\frac{P J_x Q+Q J_x P}{\Delta}",
    "fder1": r"F'_{ij}=\operatorname{Tr}P[\frac{1}{2}J_{i,x}QJ_j+J_iQ_x^{\rm eig}J_j",
    "fder2": r"+\frac{1}{2}J_iQJ_{j,x}]",
    "gder": r"G'_{ij}=\frac{F'_{ij}}{\Delta^2}-\frac{2\epsilon_{C,x}F_{ij}}{\Delta^3}",
    "target": r"Y_K=-(G'_{xy}+G'_{yx})",
    "lasso": r"\min_b\;\frac{1}{2M}\|Zb-y\|_2^2+\lambda\|b\|_1",
    "scale": r"Z_j=X_j/s_j,\quad s_j^2=M^{-1}\sum_{n=1}^{M}X_{nj}^2",
    "functions": r"C_\alpha(\Delta)=\sum_{r=-1}^{1}\beta_{\alpha r}(\Delta/E_0)^r",
    "learned": r"\widehat{Y}=1.00069951\,\frac{S_x}{\Delta}g_{xy}^{\rm FD}-1.00045014\,\frac{S_y}{\Delta}g_{xx}^{\rm FD}-1.00143632\,D_x g_{xy}^{\rm FD}",
    "source": r"Y_{\rm source}=\frac{S_x}{\Delta}g_{xy}-\frac{S_y}{\Delta}g_{xx}-\partial_x g_{xy}",
    "error": r"R_H=\frac{\|X_H\beta-Y_{K,H}\|_2}{\|Y_{K,H}\|_2}",
    "aggregate": r"R_{\rm final}=\sqrt{(R_{H7}^2+R_{H8}^2)/2}",
    "integral": r"\int_{\rm BZ}\frac{d^2 k}{(2\pi)^2}\partial_x g_{xy}=0",
}
for name, equation in EQUATIONS.items():
    fig = plt.figure(figsize=(12, 0.7))
    fig.text(0.01, 0.5, "$" + equation + "$", fontsize=18, va="center")
    fig.savefig(OUT / f"eq_{name}.png", dpi=400, bbox_inches="tight", pad_inches=0.035,
                transparent=True)
    plt.close(fig)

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
fig.savefig(OUT / "full_grid_errors.png", dpi=300)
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
fig.savefig(OUT / "coefficient_witness.png", dpi=300)
plt.close(fig)

inputs = ["workflow/outbox/Q1_2B_T005/SELECTION_FREEZE.json",
          "workflow/outbox/Q1_2B_T006/PRIMARY_H7.json", "workflow/outbox/Q1_2B_T006/PRIMARY_H8.json",
          "workflow/outbox/Q1_2B_T006/source_diagnostics.csv", "configs/Q1_2B_T005.json", "configs/Q1_2B_T006.json"]
inputs += [f"workflow/outbox/Q1_2B_T006/witnesses/{h}_N256.npz" for h in ("H7", "H8")]
provenance = {"operation": "Read-only presentation of frozen evidence; no solves or fits",
              "input_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in inputs},
              "full_grid_relative_l2": errors, "equations": EQUATIONS}
(ROOT / "docs/paper/figure_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
print(f"Rendered {len(EQUATIONS)} equations and two figures to {OUT}")
