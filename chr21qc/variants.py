"""Small, strict reader for the two single-sample hg19 chromosome 21 fixtures."""

from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass, field
import gzip
import math
from pathlib import Path
import re

from .data import BED, TRUTH, QUERY

CHROM = "chr21"
SPLIT = 30_000_000
BASES = set("ACGT")


class Regions:
    """Union of zero-based, half-open intervals, queried by one-based VCF POS."""

    def __init__(self, intervals):
        self.starts = []
        self.ends = []
        for start, end in sorted(intervals):
            if start < 0 or start >= end:
                raise ValueError("Invalid BED interval")
            if self.ends and start <= self.ends[-1]:
                self.ends[-1] = max(end, self.ends[-1])
            else:
                self.starts.append(start)
                self.ends.append(end)

    def __contains__(self, pos):
        base = pos - 1
        i = bisect_right(self.starts, base) - 1
        return i >= 0 and base < self.ends[i]

    @property
    def bases(self):
        return sum(b - a for a, b in zip(self.starts, self.ends))


def read_bed(path):
    intervals = []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            chrom, start, end, *_ = line.split()
            if chrom != CHROM:
                raise ValueError(f"Unexpected BED chromosome {chrom}")
            intervals.append((int(start), int(end)))
    if not intervals:
        raise ValueError("No confident intervals")
    return Regions(intervals)


@dataclass(frozen=True, slots=True)
class Call:
    ref: str
    alt: str
    dosage: int
    flag: str
    lod: float | None = None

    @property
    def vqsr_only(self):
        return self.flag.startswith("TruthSensitivityTranche") and ";" not in self.flag


@dataclass
class Callset:
    calls: dict[int, Call] = field(default_factory=dict)
    complex_spans: list[tuple[int, int]] = field(default_factory=list)
    ambiguous: set[int] = field(default_factory=set)
    counts: Counter = field(default_factory=Counter)


def dosage(gt):
    """Count alternate copies for a diploid biallelic SNV, ignoring phase."""
    if gt in {".", "./.", ".|.", "0", "1"}:
        return None
    if not re.fullmatch(r"[01.][/|][01.]", gt):
        raise ValueError(f"Bad biallelic genotype {gt!r}")
    return None if "." in gt else gt.count("1")


def read_vcf(path: Path, truth: bool):
    result = Callset()
    seen = set()
    sample = "NA12878" if truth else "NA12878NIST"
    build_ok = header_ok = False
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("##reference="):
                build_ok = "hg19" in line
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                cols = line.rstrip().split("\t")
                if len(cols) != 10 or cols[-1] != sample or not build_ok:
                    raise ValueError(f"Unexpected assembly or sample in {path.name}")
                header_ok = True
                continue
            if not header_ok:
                raise ValueError("Missing single-sample VCF header")
            chrom, p, _, ref, alt, _, flag, info, fmt, values = line.rstrip().split("\t")
            pos = int(p)
            if chrom != CHROM or pos <= 0 or not ref or ref == ".":
                raise ValueError("Unexpected VCF coordinates or REF")
            result.counts["vcf_rows"] += 1
            if ref not in BASES or alt not in BASES:
                result.complex_spans.append((pos - 1, pos - 1 + len(ref)))
                result.counts["other_rows"] += 1
                continue
            if ref == alt:
                raise ValueError("REF and ALT are identical")
            result.counts["snv_rows"] += 1
            if pos in seen:
                result.ambiguous.add(pos)
            seen.add(pos)
            gt = dict(zip(fmt.split(":"), values.split(":"), strict=True))["GT"]
            copies = dosage(gt)
            if truth and (flag != "PASS" or not copies):
                result.ambiguous.add(pos)
                result.counts["unusable_truth_snv_rows"] += 1
                continue
            if not copies:
                result.counts["nonvariant_or_unsupported_gt"] += 1
                continue
            lod = None
            if not truth:
                score = next((v[7:] for v in info.split(";") if v.startswith("VQSLOD=")), None)
                if score is None or not math.isfinite(float(score)):
                    raise ValueError(f"Missing or invalid query VQSLOD at {pos}")
                lod = float(score)
            result.calls[pos] = Call(ref, alt, copies, flag, lod)
    if not result.counts["vcf_rows"]:
        raise ValueError("Empty VCF")
    return result


@dataclass(frozen=True, slots=True)
class Site:
    pos: int
    truth: Call | None
    query: Call | None

    @property
    def split(self):
        return "development" if self.pos <= SPLIT else "holdout"


@dataclass
class Benchmark:
    truth: Callset
    query: Callset
    confident: Regions

    @classmethod
    def read(cls, folder):
        return cls(read_vcf(folder / TRUTH, True), read_vcf(folder / QUERY, False),
                   read_bed(folder / BED))

    def eligible(self, flank=5):
        """Freeze the evaluation sites before applying any query filter."""
        if flank < 0:
            raise ValueError("Negative exclusion radius")
        spans = self.truth.complex_spans + self.query.complex_spans
        masked = Regions((max(0, start - flank), end + flank) for start, end in spans)
        ambiguous = self.truth.ambiguous | self.query.ambiguous
        union = self.truth.calls.keys() | self.query.calls.keys()
        audit = Counter(candidate_sites=len(union))
        sites = []
        for pos in sorted(union):
            if pos not in self.confident:
                audit["outside_confidence"] += 1
            elif pos in ambiguous:
                audit["ambiguous"] += 1
            elif pos in masked:
                audit["complex_neighborhood"] += 1
            else:
                t = self.truth.calls.get(pos)
                q = self.query.calls.get(pos)
                if t and q and t.ref != q.ref:
                    raise ValueError(f"Discordant reference at {CHROM}:{pos}")
                sites.append(Site(pos, t, q))
        audit["eligible_sites"] = len(sites)
        return sites, audit
