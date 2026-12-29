"""Offline checks for data integrity, matching, window boundaries and estimators."""

from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import hashlib

import numpy as np
import pandas as pd

from ad_gwas.analysis import ANCHOR, inverse_density, match, metrics, pearson, region
from ad_gwas.sources import SOURCES, Source, parse, read_bytes


def mini_table(rows):
    header = "ID,Z_AB,P,Nominated gene\n"
    return parse((header + rows).encode(), SOURCES["abeta"])


class InputChecks(unittest.TestCase):
    def test_indels_retained(self):
        t = mini_table("chr3:2:AC:A,1.1,0.04,NA\nchr3:5:C:T,-1.0,1,NA")
        self.assertEqual(t.snv.tolist(), [False, True])

    def test_reject_duplicate_key(self):
        with self.assertRaisesRegex(ValueError, "duplicate"):
            mini_table("chr1:15:A:G,1,0.4,NA\nchr1:15:A:G,2,0.2,NA")

    def test_reject_invalid_fields(self):
        for row in [
            "chr23:2:A:G,1,.2,NA", "chr1:0:C:T,1,.3,NA", "chr1:1:G:G,1,1,NA",
            "chr2:4:A:G,inf,1,NA", "chr1:1:A:T,1,0,NA", "chr1:1:A:T,1,1.2,NA",
            "chr1:1:A:T,1,NA,NA", "chr1:1:A:T,,.1,NA", "wrong,3,1,NA",
        ]:
            with self.subTest(row=row), self.assertRaises(ValueError):
                mini_table(row)

    def test_pinned_download_and_verified_cache(self):
        payload = b"test bytes"
        src = Source("test.csv", "test", hashlib.sha256(payload).hexdigest())
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaises(FileNotFoundError):
                read_bytes(root, src, True)
            with patch("ad_gwas.sources.urlopen", return_value=BytesIO(payload)) as fetch:
                self.assertEqual(read_bytes(root, src, False), payload)
                self.assertEqual(read_bytes(root, src, True), payload)
                fetch.assert_called_once_with(src.url, timeout=30)
            (root / src.filename).write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                read_bytes(root, src, False)
            self.assertEqual((root / src.filename).read_bytes(), b"changed")

    def test_reject_bad_download_before_writing(self):
        with TemporaryDirectory() as tmp:
            with patch("ad_gwas.sources.urlopen", return_value=BytesIO(b"bad")):
                with self.assertRaisesRegex(ValueError, "SHA-256"):
                    read_bytes(Path(tmp), SOURCES["dx"], False)
            self.assertEqual(list(Path(tmp).iterdir()), [])

    def test_exact_join_no_allele_guessing(self):
        dx = mini_table("chr1:9:A:G,1,.3,NA\nchr2:1:C:G,2,.4,NA")
        ab = mini_table("chr2:1:C:G,-2,.4,NA\nchr1:9:G:A,1,.3,NA")
        shared = match({"dx": dx, "abeta": ab}, ["abeta"])
        self.assertEqual(shared.index.tolist(), ["chr2:1:C:G"])
        self.assertEqual(shared.abeta.iloc[0], -2)


class EstimatorChecks(unittest.TestCase):
    def test_matches_numpy_with_weights(self):
        x, y, w = [2, 1, -2, 5], [4, 2, 9, 3], [1., .1, .3, .1]
        cov = np.cov(x, y, aweights=w)
        self.assertAlmostEqual(pearson(x, y, w), cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1]))
        self.assertAlmostEqual(pearson(x, y), np.corrcoef(x, y)[0, 1])
        self.assertAlmostEqual(pearson(x, y, w), pearson(x, y, np.array(w) * 7))

    def test_undefined_correlation(self):
        for x, y, w in [
            ([1, 1], [3, 4], None), ([1, 2], [1], None),
            ([1, 2], [3, 4], [1, 0]), ([np.nan, 2], [1, 5], None),
        ]:
            with self.assertRaises(ValueError):
                pearson(x, y, w)

    def test_boundaries_and_chromosome_specificity(self):
        anchor = int(ANCHOR.split(":")[1])
        df = pd.DataFrame({"chrom": [19, 19, 19, 19, 18],
                           "pos": [anchor, anchor + 5, anchor - 5, anchor - 6, anchor]},
                          index=[ANCHOR, "a", "b", "c", "d"])
        self.assertEqual(region(df, 5).tolist(), [True, True, True, False, False])
        self.assertEqual(region(df, 0).sum(), 1)

    def test_one_based_physical_bins(self):
        df = pd.DataFrame({"chrom": [1, 1, 1, 2], "pos": [1, 100, 101, 1]})
        w, count = inverse_density(df, 100)
        self.assertEqual(count, 3)
        np.testing.assert_allclose(w, [.5, .5, 1., 1.])
        shifted, _ = inverse_density(df, 100, 50)
        np.testing.assert_allclose(shifted, [1., .5, .5, 1.])

    def test_zero_statistics_excluded_only_from_sign_fraction(self):
        df = pd.DataFrame({"dx": [-1., 2., 3.], "abeta": [0., 1., -1.],
                           "p_dx": [.03, .5, .05], "p_abeta": [.6, .2, .2]})
        values = metrics(df, "abeta")
        self.assertEqual(values["n_variants"], 3)
        self.assertEqual(values["n_nonzero"], 2)
        self.assertEqual(values["same_sign_fraction"], .5)
