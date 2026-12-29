# What does a PASS filter cost in human variant calling?

A reproducible Python benchmark of **single-nucleotide variant (SNV) genotypes** on chromosome 21. The analysis compares historical GATK calls for NA12878 with Illumina Platinum Genomes in high-confidence regions.

**On a held-out segment, relaxing the filter recovered 1,067 matching genotypes and added 15 errors.** Overall precision remained above 99.9%, but the extra calls alone reached 98.61% precision, below the 99% development target. Looking at the new calls separately changes how we judge the filter.

![Holdout false negatives fall from 1,632 to 565 when the filter expands. False positives rise from 5 to 20. All eligible calls give 64 false negatives and 54 false positives.](results/errors.png)

## Results on the held-out segment

All three rules use the same 25,799 benchmark SNVs beyond hg19 chr21 position 30,000,000.

| Rule | True positives | False positives | False negatives | Precision | Recall | F1 |
|---|---:|---:|---:|---:|---:|---:|
| PASS only | 24,167 | 5 | 1,632 | 99.979% | 93.674% | 0.9672 |
| Expanded | 25,234 | 20 | 565 | 99.921% | 97.810% | 0.9885 |
| All eligible | 25,735 | 54 | 64 | 99.791% | 99.752% | 0.9977 |

PASS retained the fewest false positives. Keeping all eligible calls produced the highest recall and F1 for this restricted panel. The expanded rule increased recall by **4.14 percentage points** over PASS. Of the 15 additional errors, nine calls lacked a benchmark variant and six had the wrong genotype.

## How the threshold was selected

The development segment ends at base 30,000,000. The holdout starts at 30,000,001. Both segments come from one individual. The split tests how well the rule transfers between regions of that genome.

1. Keep all PASS calls. Only consider adding a call if its sole filter is a variant quality score recalibration (VQSR) tranche. Calls with additional flags such as low mapping quality remain excluded.
2. Evaluate 16 cutoffs using the VCF’s `INFO/VQSLOD` score. Choose the cutoff admitting the most extra calls at ≥99% precision among those additions, with a minimum of 200 additions. Break ties in favor of a stricter cutoff.
3. Apply the selected **VQSLOD ≥ −3** rule to the holdout without retuning. It matched 1,640 of 1,656 additions in development and 1,067 of 1,082 on the holdout.

![Development precision of added calls at 16 thresholds, with the selected cutoff above 99 percent and the corresponding holdout result below it.](results/threshold.png)

## Evaluation design

- **Inputs.** The pinned [Illumina hap.py example](https://github.com/Illumina/hap.py/tree/84011695b2ff2406c16a335106db6831fb67fdfe/example/happy) supplies a 65,402-record Platinum Genomes VCF, a 101,524-record query VCF and a BED mask covering 33,466,476 bases. The [upstream example](https://github.com/Illumina/hap.py/blob/84011695b2ff2406c16a335106db6831fb67fdfe/doc/happy.md) identifies the query as GATK 1.6. This project starts with existing calls.
- **Eligible sites.** Check sample names and hg19 headers. Keep diploid biallelic SNVs within the BED intervals, converting one-based VCF positions to zero-based coordinates. Require PASS for benchmark variants. Exclude duplicate SNV positions, failed benchmark SNVs and sites within 5 bp of the reference span of a non-SNV or multiallelic record in either file. Exclusions apply before comparing query filters. The resulting union contains 51,848 sites.
- **Exact matching.** Compare position, REF, ALT and alternate-allele dosage, ignoring phase. A discordant ALT or dosage counts as one false positive and one false negative. A missing query call at a benchmark site counts as a false negative. Positions outside the confident region go unscored.
- **Metrics.** Precision is TP / (TP + FP). Recall is TP / (TP + FN). F1 is their harmonic mean. The added-call precision denominator includes only newly accepted calls. The 0 bp and 10 bp sensitivity runs keep the cutoff fixed.

## Reproduce

Tested with Python 3.12 on Linux. The first run downloads about 9 MB of compressed public data. Every run verifies all three SHA-256 checksums.

```bash
git clone --single-branch --branch chr21-variant-qc https://github.com/Deepaksunkavalli/bcb5250.git chr21-variant-qc
cd chr21-variant-qc
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m chr21qc --out rerun
python -m unittest discover -s tests -v
```

Use `python -m chr21qc --offline --out rerun` after the first download. The default output directory is `results/`. Five integration tests require cached data. The remaining tests run offline with small local fixtures.

| Inspect | What to look for |
|---|---|
| [Input checks and site exclusions](results/quality.csv) | Separate record counts from unique positions |
| [Development thresholds](results/thresholds.csv) | Which cutoffs met the precision and call-count targets |
| [Additional calls](results/additions.csv) | How the chosen threshold transferred to the holdout |
| [Genotype metrics](results/metrics.csv) | Missing calls, genotype mismatches and other error counts |
| [Mask sensitivity](results/mask_sensitivity.csv) | Holdout estimates under three exclusion radii |
| [Run settings and source hashes](results/run.json) | Exact input versions and analysis parameters |
| [Python package](chr21qc/) and [tests](tests/) | VCF parsing, interval logic, selection and regression tests |

## Limits

This is an exploratory, single-sample benchmark with a historical callset. Results apply to the selected chromosome 21 SNVs. The mask uses both input files, so the scores depend on which sites survive exclusion. The approach does not resolve haplotypes or compare alternative representations of complex variants. For formal whole-genome or indel evaluation, see [Krusche et al., Nature Biotechnology (2019)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6699627/) and [hap.py](https://github.com/Illumina/hap.py). The threshold is specific to this exercise. No individual variant calls are redistributed.
