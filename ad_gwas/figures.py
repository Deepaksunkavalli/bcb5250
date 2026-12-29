"""Two static figures designed for the GitHub project page."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import numpy as np

from .analysis import ANCHOR, PRIMARY_RADIUS, RADII, TRAITS, region

INK, SLATE, GRID = "#142B41", "#475F74", "#DFE8EE"
TEAL, ORANGE = "#00796E", "#C14F20"
LABELS = {"abeta": "Aβ42", "ptau": "p-tau181"}
STYLE = {
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
    "axes.labelcolor": SLATE, "xtick.color": SLATE, "ytick.color": SLATE,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": GRID,
    "axes.axisbelow": True, "savefig.dpi": 150,
}


def canvas(kicker, title, legend):
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 6.2))
    fig.subplots_adjust(top=.69, bottom=.18, left=.087, right=.97, wspace=.21)
    fig.text(.047, .928, kicker, fontsize=10, color=TEAL, weight="bold")
    fig.text(.047, .856, title, fontsize=18, weight="bold")
    fig.legend(handles=legend, ncol=len(legend), bbox_to_anchor=(.04, .838),
               loc="upper left", frameon=False, handletextpad=.6, columnspacing=2.1)
    for ax in axes:
        ax.tick_params(length=0, pad=7, labelsize=9)
        ax.grid(axis="y", color=GRID, linewidth=.7)
    return fig, axes


def finish(fig, path, note):
    fig.text(.047, .032, note, size=9.3, color=SLATE)
    fig.savefig(path, facecolor="white")
    plt.close(fig)


@plt.rc_context(STYLE)
def scatter(panel, comparisons, folder: Path):
    inside = region(panel, PRIMARY_RADIUS)
    legend = [
        Line2D([], [], marker="o", ls="", color=TEAL, label=f"Outside window  ({(~inside).sum()})"),
        Line2D([], [], marker="o", ls="", color=ORANGE, label=f"APOE ±500 kb  ({inside.sum()})"),
        Line2D([], [], marker="D", ls="", color=INK, label="APOE anchor"),
    ]
    fig, axes = canvas("01   /   ALZHEIMER’S DISEASE     •     CSF BIOMARKERS",
                       f"Biomarker and diagnosis statistics across {len(panel)} shared variants",
                       legend)
    stats = comparisons.loc[comparisons.panel.eq("common")].set_index("trait")
    for ax, trait in zip(axes, TRAITS):
        for mask, color in [(~inside, TEAL), (inside, ORANGE)]:
            ax.scatter(panel.loc[mask, trait], panel.loc[mask, "dx"], s=17,
                       color=color, alpha=.55, edgecolors="white", linewidth=.22)
        ax.scatter(panel.at[ANCHOR, trait], panel.at[ANCHOR, "dx"], marker="D",
                   s=48, color=INK, edgecolors="white", linewidth=.85, zorder=5)
        ax.axhline(0, color="#A8BCC7", lw=.85, zorder=0)
        ax.axvline(0, color="#A8BCC7", lw=.85, zorder=0)
        ax.set_ylim(-10, 17.5)
        ax.set_yticks([-10, -5, 0, 5, 10, 15])
        ax.set_xlabel(f"{LABELS[trait]} test statistic", labelpad=9)
        ax.set_title(LABELS[trait], loc="left", weight="bold", pad=9, color=INK)
        r = stats.at[trait, "pearson_r"]
        ax.set_title(f"Pearson r = {r:+.3f}", loc="right", pad=9, size=10.5, color=SLATE)
    axes[0].set_ylabel("Diagnosis test statistic", labelpad=8)
    axes[0].set_xlim(-32, 16)
    axes[1].set_xlim(-8, 17.5)
    finish(fig, folder / "associations.png",
           "Each dot represents a variant in the published comparison subset. Multiple variants can overlap.")


@plt.rc_context(STYLE)
def sensitivity_plot(table, folder: Path):
    legend = [
        Line2D([], [], marker="o", lw=2, color=ORANGE, label="Equal weight per variant"),
        Line2D([], [], marker="s", lw=2, color=TEAL, label="Equal weight per 1 Mb bin"),
        Line2D([], [], color="#D6E2ED", lw=9, label="Primary exclusion"),
    ]
    fig, axes = canvas("02   /   SENSITIVITY ANALYSIS     •     CHROMOSOME 19",
                       "How much does the APOE region change the correlation?", legend)
    order = ["none", *[f"{r}bp" for r in RADII]]
    x = np.arange(len(order))
    primary = order.index(f"{PRIMARY_RADIUS}bp")
    for ax, trait in zip(axes, TRAITS):
        ax.axvspan(primary - .34, primary + .34, color="#E8EFF5", zorder=0)
        data = table[table.trait.eq(trait) & table.offset_bp.eq(0)]
        for width, color, marker in [(0, ORANGE, "o"), (1_000_000, TEAL, "s")]:
            vals = data[data.bin_bp.eq(width)].set_index("exclude").loc[order, "pearson_r"]
            ax.plot(x, vals.abs(), color=color, marker=marker, ms=6.8, lw=2.3,
                    markeredgecolor="white", markeredgewidth=.9)
        ax.set_title(LABELS[trait], loc="left", weight="bold", pad=10, color=INK)
        ax.set_title("Negative r" if trait == "abeta" else "Positive r",
                     loc="right", pad=10, size=10.5, color=SLATE)
        ax.set_ylim(.72, .90)
        ax.set_yticks(np.arange(.72, .901, .03))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.set_xticks(x, ["All", "Site", "50k", "100k", "250k", "500k", "1M", "2M"])
        ax.set_xlabel("Exclusion radius in base pairs", labelpad=9)
    axes[0].set_ylabel("Absolute Pearson correlation  |r|", labelpad=9)
    finish(fig, folder / "sensitivity.png",
           "All keeps every shared variant. Site removes the anchor alone. Radii are categorical. Physical bins approximate local density.")
