"""Create aggregate tables and plots without copying any individual variant records."""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter

from .benchmark import GRID, MIN_ADDITIONS, RADIUS, TARGET
from .data import BASE_URL, DIGESTS
from .variants import SPLIT

INK, SLATE, LIGHT = "#182D45", "#445A73", "#DDE5EE"
TEAL, ORANGE, BLUE = "#00766E", "#BA4920", "#536D93"
STYLE = {
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
    "axes.labelcolor": SLATE, "xtick.color": SLATE, "ytick.color": SLATE,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": LIGHT,
    "axes.axisbelow": True, "savefig.dpi": 150,
}


def write_tables(results, folder: Path):
    for name, rows in results.items():
        with (folder / f"{name}.csv").open("w", newline="", encoding="utf-8") as out:
            writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({key: f"{v:.9f}" if isinstance(v, float) else v
                                 for key, v in row.items()})
    manifest = {
        "inputs": [{"url": f"{BASE_URL}/{name}", "sha256": checksum}
                   for name, checksum in DIGESTS.items()],
        "region": "hg19 chr21",
        "last_development_base_1based": SPLIT,
        "complex_flank_bp": RADIUS,
        "additional_precision_target": TARGET,
        "min_extra_calls": MIN_ADDITIONS,
        "vqslod_grid": GRID,
        "selected_cutoff": results["additions"][0]["cutoff"],
    }
    (folder / "run.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


@plt.rc_context(STYLE)
def plot_errors(results, folder):
    rows = [r for r in results["metrics"] if r["split"] == "holdout"]
    names = ["PASS only", "Expanded", "All eligible"]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.8))
    fig.subplots_adjust(top=.63, bottom=.21, left=.147, right=.96, wspace=.21)
    fig.text(.045, .91, "01    /    NA12878     •     CHROMOSOME 21     •     HOLDOUT",
             weight="bold", color=TEAL, size=10)
    fig.text(.045, .797, "Which errors does each filter leave behind?", weight="bold", size=19)
    fig.text(.045, .72, f"The same {rows[0]['truth']:,} benchmark SNVs are scored under all three rules.",
             color=SLATE, size=11)
    for i, (metric, title) in enumerate([("fn", "False negatives"), ("fp", "False positives")]):
        ax = axs[i]
        values = [r[metric] for r in rows]
        ax.barh([2, 1, 0], values, height=.49, color=[BLUE, TEAL, BLUE])
        ax.set_title(title, loc="left", size=12, weight="bold", pad=9)
        ax.set_yticks([2, 1, 0], names if i == 0 else ["", "", ""])
        ax.set_xlim(0, max(values) * 1.24)
        ax.set_ylim(-.63, 2.63)
        ax.tick_params(length=0, pad=8)
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        ax.grid(axis="x", color=LIGHT, linewidth=.7)
        for j, count in enumerate(values):
            ax.annotate(f"{count:,}", xy=(count, 2 - j), xytext=(6, 0),
                        textcoords="offset points", va="center", weight="bold")
    fig.text(.045, .055, "Panels use different count scales. A genotype mismatch adds one false positive and one false negative.",
             color=SLATE, size=9.6)
    fig.savefig(folder / "errors.png", facecolor="white")
    plt.close(fig)


@plt.rc_context(STYLE)
def plot_grid(results, folder):
    grid = results["thresholds"]
    dev, test = results["additions"]
    if dev["cutoff"] is None:
        raise ValueError("The reference experiment requires a qualifying cutoff")
    fig, ax = plt.subplots(figsize=(11, 5.5))
    fig.subplots_adjust(top=.72, bottom=.22, left=.105, right=.96)
    fig.text(.045, .916, "02    /    FILTER SELECTION     •     EXTRA CALLS ONLY",
             weight="bold", color=TEAL, size=10)
    fig.text(.045, .817, "How often do the additional calls match the benchmark?",
             weight="bold", size=17)
    fig.text(.045, .753, "Each blue point is a candidate cutoff in the development region. Only the selected cutoff is tested on the holdout.",
             size=10, color=SLATE)
    ax.axhline(100 * TARGET, ls=(0, (4, 3)), lw=1.35, color=SLATE)
    ax.text(3270, 100 * TARGET + .04, f"{TARGET:.0%} target", ha="right", color=SLATE)
    ax.plot([r["added"] for r in grid], [100 * r["added_precision"] for r in grid],
            "o-", color=BLUE, lw=1.8, ms=6.5, mec="white", mew=.8)
    for row, color, marker, shift, title in [
        (dev, TEAL, "o", (24, 34), "Development"),
        (test, ORANGE, "D", (26, -12), "Holdout"),
    ]:
        n, frac = row["added"], row["added_precision"]
        ax.scatter(n, 100 * frac, s=102, marker=marker, c=color, edgecolors="white", zorder=5)
        ax.annotate(f"{title}   {frac:.2%}\n{row['correct']:,} of {n:,} calls",
                    xy=(n, 100 * frac), xytext=shift, textcoords="offset points",
                    color=color, weight="bold", va="center",
                    arrowprops={"arrowstyle": "-", "color": color, "shrinkB": 7})
    ax.set_ylim(98.32, 100.13)
    ax.set_xlim(0, 3340)
    ax.set_yticks([98.5, 99, 99.5, 100])
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:.1f}%"))
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.tick_params(length=0, pad=7)
    ax.grid(axis="y", color=LIGHT, lw=.7)
    ax.set_xlabel("Calls added to PASS", labelpad=8)
    fig.text(.045, .04, f"Selected VQSLOD ≥ {dev['cutoff']:g}. Only SNVs flagged solely by a VQSR tranche can be added.",
             size=10, color=SLATE)
    fig.savefig(folder / "threshold.png", facecolor="white")
    plt.close(fig)
