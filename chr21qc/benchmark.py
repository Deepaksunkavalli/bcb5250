"""Evaluate genotype agreement on a fixed panel and tune only on development sites."""

from collections import Counter

from .variants import Benchmark

TARGET = 0.99
MIN_ADDITIONS = 200
GRID = (0.5, 0, -0.5, -0.6, -0.75, -1, -1.25, -1.5, -1.75, -2, -2.5, -3,
        -4, -5, -10, -20)
RADIUS = 5
POLICIES = ("pass", "expanded", "all")


def outcome(site):
    """Classify before filtering. Both discordance types count as FP plus FN."""
    if site.query is None:
        return "missing"
    if site.truth is None:
        return "query_only"
    if site.query.alt != site.truth.alt:
        return "wrong_alt"
    if site.query.dosage != site.truth.dosage:
        return "wrong_gt"
    return "tp"


def include(call, policy, cutoff=None):
    if policy not in POLICIES:
        raise ValueError("Unknown filter policy")
    if call is None:
        return False
    if policy == "all" or call.flag == "PASS":
        return True
    return (policy == "expanded" and cutoff is not None
            and call.vqsr_only and call.lod >= cutoff)


def ratio(num, denom):
    return num / denom if denom else None


def score(sites, policy, cutoff=None):
    counts = Counter()
    for site in sites:
        if include(site.query, policy, cutoff):
            counts[outcome(site)] += 1
        elif site.truth is not None:
            counts["missing" if site.query is None else "filtered"] += 1
    tp = counts["tp"]
    discordant = counts["wrong_alt"] + counts["wrong_gt"]
    fp = discordant + counts["query_only"]
    fn = discordant + counts["missing"] + counts["filtered"]
    return dict(policy=policy, truth=tp + fn, called=tp + fp, tp=tp, fp=fp, fn=fn,
                query_only=counts["query_only"], wrong_alt=counts["wrong_alt"],
                wrong_gt=counts["wrong_gt"], missing=counts["missing"],
                filtered=counts["filtered"], precision=ratio(tp, tp + fp),
                recall=ratio(tp, tp + fn), f1=ratio(2 * tp, 2 * tp + fp + fn))


def added(sites, cutoff):
    candidates = [s for s in sites if s.query and s.query.vqsr_only and s.query.lod >= cutoff]
    matches = sum(outcome(s) == "tp" for s in candidates)
    total = len(candidates)
    return dict(cutoff=cutoff, added=total, correct=matches, errors=total - matches,
                added_precision=ratio(matches, total))


def select_cutoff(development):
    if not development or any(s.split != "development" for s in development):
        raise ValueError("Threshold selection requires only development sites")
    eligible = [s for s in development if s.query and s.query.vqsr_only]
    grid = [added(eligible, threshold) for threshold in GRID]
    for row in grid:
        row["qualifies"] = row["added"] >= MIN_ADDITIONS and row["added_precision"] >= TARGET
    # The stricter threshold wins a tie in added calls. If none qualify, keep PASS.
    candidates = [row for row in grid if row["qualifies"]]
    best = max(candidates, key=lambda row: (row["added"], row["cutoff"]), default=None)
    for row in grid:
        row["selected"] = row is best
    return (best["cutoff"] if best else None), grid


def compare(sites, cutoff):
    metrics = [score(sites, policy, cutoff) for policy in POLICIES]
    if len({r["truth"] for r in metrics}) != 1:
        raise ValueError("Truth denominator changed across policies")
    return metrics


def analyze(benchmark: Benchmark):
    main, audit = benchmark.eligible(RADIUS)
    dev = [s for s in main if s.split == "development"]
    test = [s for s in main if s.split == "holdout"]
    if not test:
        raise ValueError("Empty holdout")
    cutoff, grid = select_cutoff(dev)
    metrics, extra = [], []
    for name, sites in [("development", dev), ("holdout", test)]:
        metrics.extend(dict(split=name, **row) for row in compare(sites, cutoff))
        delta = (added(sites, cutoff) if cutoff is not None else
                 dict(cutoff=None, added=0, correct=0, errors=0, added_precision=None))
        extra.append(dict(split=name, **delta))
    sensitivity = []
    for flank in (0, RADIUS, 10):
        panel = test if flank == RADIUS else [
            s for s in benchmark.eligible(flank)[0] if s.split == "holdout"
        ]
        for row in compare(panel, cutoff):
            sensitivity.append(dict(flank_bp=flank, **row))
    qc = []
    for source, counters in [("truth", benchmark.truth.counts), ("query", benchmark.query.counts),
                             ("confidence", {"bases": benchmark.confident.bases}), ("panel", audit)]:
        qc.extend(dict(source=source, measure=k, count=v) for k, v in counters.items())
    return {"quality": qc, "thresholds": grid, "metrics": metrics,
            "additions": extra, "mask_sensitivity": sensitivity}
