"""Plot the frozen selection scores; computation is not repeated."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="Directory containing seed_scores.csv")
    args = parser.parse_args()
    with (args.results / "seed_scores.csv").open(newline="", encoding="utf-8") as stream:
        scores = list(csv.DictReader(stream))
    budgets = sorted({int(row["hamiltonians"]) for row in scores})
    colors = {"random": "#AB512F", "geometry": "#087469"}
    names = {"random": "Random", "geometry": "Geometry-based"}
    paper, ink = "#FAF9F4", "#132F36"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "text.color": ink,
                         "axes.labelcolor": ink, "xtick.color": ink, "ytick.color": ink,
                         "axes.edgecolor": "#8BA29E", "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.05), facecolor=paper)
    fig.subplots_adjust(left=.055, right=.988, bottom=.22, top=.79, wspace=.22)
    keys = [("response_error_pct", "Held-out response error (%)"),
            ("coefficient_error_pct", "Coefficient error (%)")]
    for ax, (metric, title) in zip(axes, keys):
        ax.set_facecolor(paper)
        for strategy in ("random", "geometry"):
            values = np.array([[float(row[metric]) for row in scores
                                if row["strategy"] == strategy and int(row["hamiltonians"]) == b]
                               for b in budgets])
            lo, hi = np.percentile(values, [25, 75], axis=1)
            ax.fill_between(budgets, lo, hi, color=colors[strategy], alpha=.13, linewidth=0)
            ax.plot(budgets, values.mean(axis=1), label=names[strategy], color=colors[strategy],
                    marker="o" if strategy == "geometry" else "s", markersize=6,
                    linestyle="-" if strategy == "geometry" else "--", linewidth=2.6)
        ax.set_title(title, loc="left", fontsize=14, fontweight="semibold", pad=6)
        ax.set_xticks(budgets)
        ax.set_xlim(budgets[0] - .25, budgets[-1] + .25)
        ax.set_ylim(bottom=0)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
        ax.grid(axis="y", color="#D6E2DC", lw=.75)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=5)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlabel("Labeled Hamiltonians", labelpad=4)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(.045, 1.017), ncol=2,
               frameon=False, handlelength=2.0, columnspacing=1.4, fontsize=12)
    fig.text(.985, .945, "Five-run means with interquartile bands",
             color="#486568", ha="right", va="center", fontsize=10.5)
    for ext in ("pdf", "png"):
        fig.savefig(args.results / f"selection_curves.{ext}", dpi=220, facecolor=paper)
    plt.close(fig)


if __name__ == "__main__":
    main()
