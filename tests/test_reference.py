"""End-to-end verification on pinned upstream bytes after the first run."""

from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from ad_gwas.analysis import analyze, TRAITS
from ad_gwas.sources import load_inputs, SOURCES

CACHE = Path("inputs")


@unittest.skipUnless(all((CACHE / s.filename).exists() for s in SOURCES.values()),
                     "Run python -m ad_gwas first to populate inputs/")
class ReferenceChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tables = load_inputs(CACHE, offline=True)
        cls.panel, cls.result = analyze(cls.tables)

    def test_complete_case_counts(self):
        self.assertEqual(len(self.panel), 821)
        self.assertEqual(self.panel.snv.sum(), 792)
        self.assertEqual(self.panel.chrom.nunique(), 22)
        self.assertEqual(self.result["quality"].shared_with_dx.tolist(), [821, 835, 835])

    def test_pairwise_and_common_correlations(self):
        ref = self.result["comparisons"].set_index(["trait", "panel"])
        for key, expected in {
            ("abeta", "pairwise"): -0.8817314326,
            ("ptau", "pairwise"): 0.8732848544,
            ("ptau", "common"): 0.871283,
            ("abeta", "outside_500kb"): -0.768283,
            ("ptau", "outside_500kb"): 0.835966,
        }.items():
            self.assertAlmostEqual(ref.at[key, "pearson_r"], expected, places=6)
        for trait in TRAITS:
            self.assertEqual(ref.at[(trait, "outside_500kb"), "n_variants"], 537)
            direct = self.panel[trait].corr(self.panel.dx, method="pearson")
            self.assertAlmostEqual(ref.at[(trait, "common"), "pearson_r"], direct)

    def test_all_window_estimates_against_numpy(self):
        grid = self.result["sensitivity"]
        self.assertEqual(len(grid), 176)
        for row in grid.itertuples():
            d = self.panel
            if row.exclude != "none":
                radius = int(row.exclude.removesuffix("bp"))
                d = d[(d.chrom != 19) | ((d.pos - 44908684).abs() > radius)]
            self.assertEqual(len(d), row.n_variants)
            if row.bin_bp:
                idx = list(zip(d.chrom, (d.pos + row.offset_bp - 1) // row.bin_bp))
                counts = pd.Series(idx).value_counts().to_dict()
                self.assertEqual(row.occupied_bins, len(counts))
                w = np.array([1 / counts[i] for i in idx])
                cov = np.cov(d[row.trait], d.dx, aweights=w)
                r = cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1])
            else:
                r = np.corrcoef(d[row.trait], d.dx)[0, 1]
            self.assertAlmostEqual(r, row.pearson_r, places=12)

    def test_chromosome_omissions(self):
        frame = self.result["chromosomes"]
        for trait in TRAITS:
            subset = frame[frame.trait.eq(trait)]
            self.assertEqual(set(subset.omit_chr), set(range(1, 23)))
            self.assertEqual(subset.n_removed.sum(), len(self.panel))
            self.assertTrue(subset.pearson_r.mul(self.panel.dx.corr(self.panel[trait])).gt(0).all())

    def test_published_outputs_match_recalculation(self):
        for name, actual in self.result.items():
            saved = pd.read_csv(Path("results") / f"{name}.csv", keep_default_na=False)
            if name == "sensitivity":
                actual = actual.assign(occupied_bins=actual.occupied_bins.astype(str))
            pd.testing.assert_frame_equal(actual, saved, rtol=0, atol=5.1e-10)
