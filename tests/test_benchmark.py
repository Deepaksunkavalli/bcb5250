"""Integration checks using the verified input files in the default cache."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from chr21qc.benchmark import analyze
from chr21qc.data import DIGESTS, prepare
from chr21qc.report import write_tables
from chr21qc.variants import Benchmark

ROOT = Path("inputs")


@unittest.skipUnless(all((ROOT / f).exists() for f in DIGESTS),
                     "Run python -m chr21qc to cache the public inputs")
class TestPinnedExample(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        prepare(ROOT, offline=True)
        cls.benchmark = Benchmark.read(ROOT)
        cls.sites, cls.audit = cls.benchmark.eligible(5)
        cls.results = analyze(cls.benchmark)

    def test_site_accounting(self):
        c = self.audit
        self.assertEqual(c["candidate_sites"], c["outside_confidence"] + c["ambiguous"]
                         + c["complex_neighborhood"] + c["eligible_sites"])
        self.assertEqual(self.benchmark.confident.bases, 33_466_476)
        self.assertEqual(len(self.sites), 51848)
        self.assertEqual(len({s.pos for s in self.sites}), len(self.sites))

    def test_metrics_against_independent_genotype_sets(self):
        for row in self.results["metrics"]:
            sites = [s for s in self.sites if s.split == row["split"]]
            truth = {(s.pos, s.truth.ref, s.truth.alt, s.truth.dosage) for s in sites if s.truth}
            calls = set()
            for s in sites:
                q = s.query
                if not q:
                    continue
                recover = (row["policy"] == "expanded" and q.lod >= -3
                           and q.flag.startswith("TruthSensitivityTranche") and ";" not in q.flag)
                if row["policy"] == "all" or q.flag == "PASS" or recover:
                    calls.add((s.pos, q.ref, q.alt, q.dosage))
            self.assertEqual((row["tp"], row["fp"], row["fn"]),
                             (len(calls & truth), len(calls - truth), len(truth - calls)))

    def test_threshold_and_holdout(self):
        selected = [r for r in self.results["thresholds"] if r["selected"]]
        self.assertEqual([r["cutoff"] for r in selected], [-3])
        dev, test = self.results["additions"]
        self.assertEqual((dev["correct"], test["correct"], test["errors"]), (1640, 1067, 15))
        self.assertGreaterEqual(dev["added_precision"], .99)
        self.assertLess(test["added_precision"], .99)

    def test_sensitivity_keeps_the_fixed_cutoff(self):
        for flank in [0, 5, 10]:
            baseline, expanded, all_calls = [r for r in self.results["mask_sensitivity"]
                                             if r["flank_bp"] == flank]
            self.assertEqual(baseline["truth"], expanded["truth"])
            self.assertEqual(expanded["truth"], all_calls["truth"])
            self.assertLess(baseline["recall"], expanded["recall"])
            self.assertLess(expanded["recall"], all_calls["recall"])
            self.assertGreater(baseline["precision"], expanded["precision"])

    def test_saved_tables_reproduce(self):
        with TemporaryDirectory() as tmp:
            write_tables(self.results, Path(tmp))
            for p in Path(tmp).iterdir():
                self.assertEqual(p.read_text(), (Path("results") / p.name).read_text(), p.name)
