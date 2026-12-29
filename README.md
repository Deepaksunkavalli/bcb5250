# How much does the APOE region influence Alzheimer’s GWAS signals?

A reanalysis of public summary statistics for two cerebrospinal fluid biomarkers, amyloid beta 42 (Aβ42) and phosphorylated tau (p-tau181), and Alzheimer’s disease diagnosis.

**One region accounts for 284 of the 821 shared variants.** Removing the single variant labelled *APOE* barely changes either correlation. Removing all variants within 500 kb on either side changes the Aβ42 correlation more than the p-tau181 correlation. Both retain their direction.

![Two scatter plots of signed test statistics. Aβ42 tracks diagnosis negatively and p-tau181 positively. Orange points fall within 500 kb of the APOE marker.](results/associations.png)

## What changes when dense regions have less weight?

An ordinary correlation gives every row equal weight. A densely sampled stretch of DNA can therefore dominate the result. A second analysis gives each occupied 1 Mb bin the same total weight, split among its variants.

| Weighting | Biomarker | All 821 variants | Outside APOE ±500 kb, 537 variants | Change in absolute r |
|---|---|---:|---:|---:|
| Per variant | Aβ42 | −0.882 | −0.768 | −0.113 |
| Per variant | p-tau181 | +0.871 | +0.836 | −0.035 |
| Per 1 Mb bin | Aβ42 | −0.815 | −0.810 | −0.005 |
| Per 1 Mb bin | p-tau181 | +0.822 | +0.815 | −0.007 |

Changes use unrounded estimates. The smaller changes under equal bin weighting show how much the comparison depends on the representation of dense regions. The two weighting schemes answer different questions. Neither resolves linkage disequilibrium (LD).

![Absolute correlations across seven exclusion settings and an unfiltered baseline. Per-bin correlations change less across radii.](results/sensitivity.png)

**Chromosome check.** Omitting chromosome 19 produces the largest absolute change for Aβ42. For p-tau181 the largest change comes from omitting chromosome 3, which increases the correlation from +0.871 to +0.924. No single chromosome omission reverses either sign. [Inspect all 44 comparisons](results/chromosomes.csv).

## Reproduce the analysis

Tested with Python 3.12 on Linux. From a terminal with Git and Python installed, run the following commands.

```bash
git clone --single-branch --branch alzheimers-gwas https://github.com/Deepaksunkavalli/bcb5250.git alzheimers-gwas
cd alzheimers-gwas
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m ad_gwas --out rerun
python -m unittest discover -s tests -v
```

The first run downloads three small CSV files from a pinned GitHub commit and verifies their SHA-256 checksums. Subsequent runs can use `python -m ad_gwas --offline --out rerun`. Omit `--out rerun` to regenerate the tracked results. The tests include a comparison against all 176 sensitivity estimates using NumPy covariance. Five data-dependent tests skip if the input cache is absent.

## Analysis decisions

1. **Reproduce the source comparison.** Match each biomarker separately to diagnosis by the complete variant ID. This yields 821 Aβ42 pairs (r = −0.882) and 835 p-tau181 pairs (r = +0.873). The inputs come from the authors’ [Supplementary Figure 16 analysis](https://github.com/NeuroGenomicsAndInformatics/GWAS-project/blob/3515bb22c1cdc4258801726824ae43c62f6473de/Effect_size_comparison.R).
2. **Compare like with like.** Restrict both analyses to the same 821 IDs across all three tables. Retain the 29 multi-base variants and repeat the analysis using only 792 single-nucleotide variants. Reject duplicate IDs, malformed alleles, nonfinite statistics and P values outside (0, 1].
3. **Vary the excluded interval.** Use the upstream *APOE* marker `chr19:44908684:T:C` as the center. Compare the common set with removal of that site alone, then apply inclusive radii from 50 kb to 2 Mb. No coordinate conversion is applied.
4. **Vary the weights.** Recompute bin counts after each exclusion. Within each chromosome, assign a variant to `floor((position - 1 + offset) / width)` and give it weight `1 / bin_count`. Repeat at 100, 250 and 500 kb, 1 Mb and 2 Mb, with zero and half-bin offsets. The figure uses 1 Mb bins with zero offset.
5. **Check individual chromosomes.** Drop each autosome in turn from the common set and recalculate ordinary Pearson correlations.

| Output | Contents |
|---|---|
| [Input quality](results/quality.csv) | File fingerprints, row counts, variant types and overlap |
| [Comparisons](results/comparisons.csv) | Pearson r, Spearman ρ, correlation of −log₁₀(P) and sign agreement among nonzero pairs |
| [Sensitivity grid](results/sensitivity.csv) | Exclusion radii, bin definitions, retained counts and signed correlations |
| [Chromosome omissions](results/chromosomes.csv) | Changes in signed and absolute correlation |
| [Python source](ad_gwas/) and [tests](tests/) | Data validation, estimators, plots and regression checks |

## Scope and sources

The unit of analysis is a **variant**. The selected tables contain signed association test statistics from overlapping samples. Selection, correlated variants and shared participants can all affect these correlations. They do not estimate genome-wide genetic correlation, biomarker concentrations, individual risk or causation. The analysis uses the supplied signs and assumes consistent coding across exact IDs. The subset lacks separate effect-allele fields for independent harmonization. No participant-level genotypes were used.

- Timsina et al., *Nature Communications* 17, 7385 (2026). [Article and methods](https://doi.org/10.1038/s41467-026-71682-8) · [Archived project](https://doi.org/10.5281/zenodo.17780074).
- [Public comparison tables from the NeuroGenomics and Informatics Center](https://github.com/NeuroGenomicsAndInformatics/GWAS-project/tree/3515bb22c1cdc4258801726824ae43c62f6473de/Input_Files). The pipeline reads `Z_AB`, `Z_pTau` and `Z_Diagnosis` as supplied and uses the reported P values separately. The [diagnosis file](https://github.com/NeuroGenomicsAndInformatics/GWAS-project/blob/3515bb22c1cdc4258801726824ae43c62f6473de/Input_Files/Diagnosis_sub.csv#L347) gives 15.489 at the anchor, while the article text reports 15.589. Calculations use the pinned file throughout.

This independent Python reanalysis extends the published comparison with shared-variant matching, regional exclusions, density weighting and chromosome omissions. The original study team produced the association statistics.
