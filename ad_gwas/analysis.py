"""Descriptive analysis. The selected variants do not form independent samples."""

import numpy as np
import pandas as pd

from .sources import SOURCES

TRAITS = ("abeta", "ptau")
ANCHOR = "chr19:44908684:T:C"  # labelled APOE by the upstream tables
PRIMARY_RADIUS = 500_000
RADII = (0, 50_000, 100_000, 250_000, PRIMARY_RADIUS, 1_000_000, 2_000_000)
WIDTHS = (100_000, 250_000, 500_000, 1_000_000, 2_000_000)


def pearson(x, y, weights=None) -> float:
    """Weighted Pearson correlation with both means estimated under the same weights."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    w = np.ones_like(x) if weights is None else np.asarray(weights, float)
    if x.ndim != 1 or x.size < 2 or x.shape != y.shape or x.shape != w.shape:
        raise ValueError("Need aligned vectors with at least two entries")
    if not np.isfinite([x, y, w]).all() or (w <= 0).any():
        raise ValueError("Expected finite inputs and positive weights")
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        raise ValueError("Correlation is undefined for constant input")
    xc = x - np.average(x, weights=w)
    yc = y - np.average(y, weights=w)
    denom = np.sqrt(np.dot(w, xc**2) * np.dot(w, yc**2))
    return float(np.dot(w, xc * yc) / denom)


def match(tables, traits):
    """Exact inner join. Do not rescue discordant alleles by position alone."""
    panel = tables["dx"][["chrom", "pos", "snv", "stat", "P"]].rename(
        columns={"stat": "dx", "P": "p_dx"}
    )
    for trait in traits:
        sub = tables[trait][["stat", "P"]].rename(
            columns={"stat": trait, "P": f"p_{trait}"}
        )
        panel = panel.join(sub, how="inner", validate="one_to_one")
    return panel.sort_values(["chrom", "pos"], kind="stable")


def region(panel, radius):
    """Inclusive, centered on the original file coordinate, in base pairs."""
    if radius < 0:
        raise ValueError("Radius must be nonnegative")
    anchor = panel.loc[ANCHOR]
    return panel.chrom.eq(anchor.chrom) & panel.pos.sub(anchor.pos).abs().le(radius)


def inverse_density(panel, width, offset=0):
    """Every occupied physical bin contributes total weight one."""
    if width <= 0 or not 0 <= offset < width:
        raise ValueError("Width must be positive and offset in [0, width)")
    bin_id = (panel.pos - 1 + offset) // width
    groups = panel.groupby([panel.chrom, bin_id])
    return 1.0 / groups.pos.transform("size"), groups.ngroups


def metrics(panel, trait):
    x, y = panel[trait], panel.dx
    nonzero = x.ne(0) & y.ne(0)
    return {
        "n_variants": len(panel),
        "pearson_r": pearson(x, y),
        "spearman_rho": pearson(x.rank(), y.rank()),
        "logp_r": pearson(-np.log10(panel[f"p_{trait}"]), -np.log10(panel.p_dx)),
        "n_nonzero": int(nonzero.sum()),
        "same_sign_fraction": (np.sign(x[nonzero]) == np.sign(y[nonzero])).mean(),
    }


def quality_report(tables, common):
    for name, frame in tables.items():
        if ANCHOR not in frame.index or str(frame.at[ANCHOR, "gene"]) != "APOE":
            raise ValueError(f"APOE anchor missing or unlabelled in {name}")
        yield {
            "trait": name,
            "source_file": SOURCES[name].filename,
            "rows": len(frame),
            "unique_ids": frame.index.nunique(),
            "autosomes": frame.chrom.nunique(),
            "snvs": int(frame.snv.sum()),
            "other_variants": int((~frame.snv).sum()),
            "shared_with_dx": len(frame.index.intersection(tables["dx"].index)),
            "shared_by_all": len(common),
            "outside_common": len(frame) - len(common),
            "sha256": SOURCES[name].sha256,
        }


def comparisons(tables, common):
    for trait in TRAITS:
        # First reproduce the pair-specific upstream comparison. All extensions
        # start from the same three-way intersection for both biomarkers.
        panels = {
            "pairwise": match(tables, [trait]),
            "common": common,
            "outside_500kb": common.loc[~region(common, PRIMARY_RADIUS)],
            "snvs_only": common.loc[common.snv],
        }
        for label, frame in panels.items():
            yield {"trait": trait, "panel": label, **metrics(frame, trait)}


def sensitivity(common):
    """Cross APOE exclusion radius with weighting scheme and bin origin."""
    for radius in (None, *RADII):
        frame = common if radius is None else common.loc[~region(common, radius)]
        schemes = [("variant", 0, 0, None, None)]
        for width in WIDTHS:
            for offset in (0, width // 2):
                weights, count = inverse_density(frame, width, offset)
                schemes.append(("window", width, offset, weights, count))
        for unit, width, offset, weights, count in schemes:
            for trait in TRAITS:
                yield {
                    "trait": trait,
                    "exclude": "none" if radius is None else f"{radius}bp",
                    "n_variants": len(frame),
                    "n_removed": len(common) - len(frame),
                    "weighting": unit,
                    "bin_bp": width,
                    "offset_bp": offset,
                    "occupied_bins": count if count is not None else "",
                    "pearson_r": pearson(frame[trait], frame.dx, weights),
                }


def leave_one_out(common):
    """Omit one autosome at a time and refit variant-weighted correlations."""
    for trait in TRAITS:
        base = pearson(common[trait], common.dx)
        for chrom in sorted(common.chrom.unique()):
            keep = common.loc[common.chrom != chrom]
            r = pearson(keep[trait], keep.dx)
            yield {
                "trait": trait,
                "omit_chr": chrom,
                "n_removed": len(common) - len(keep),
                "n_retained": len(keep),
                "pearson_r": r,
                "delta_r": r - base,
                "delta_abs_r": abs(r) - abs(base),
            }


def analyze(tables):
    common = match(tables, TRAITS)
    results = {
        "quality": pd.DataFrame(quality_report(tables, common)),
        "comparisons": pd.DataFrame(comparisons(tables, common)),
        "sensitivity": pd.DataFrame(sensitivity(common)),
        "chromosomes": pd.DataFrame(leave_one_out(common)),
    }
    return common, results
