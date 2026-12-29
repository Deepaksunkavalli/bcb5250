"""Small in-memory examples. No external data required."""

from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch
import gzip
import hashlib

from chr21qc import data
from chr21qc.benchmark import added, include, score, select_cutoff
from chr21qc.variants import (
    Benchmark, Call, Callset, Regions, Site, SPLIT, dosage, read_vcf,
)

HET = Call("A", "C", 1, "PASS", 8)
HOM = Call("A", "C", 2, "PASS", 6)
FLAG = "TruthSensitivityTranche99.00to99.90"
OTHER = Call("A", "T", 1, "PASS", 4)
FAIL = Call("A", "C", 1, FLAG, -3)


class TestInput(TestCase):
    def test_half_open_conversion(self):
        bed = Regions([(9, 11), (10, 13), (17, 18)])
        self.assertEqual(bed.bases, 5)
        self.assertEqual([pos for pos in range(21) if pos in bed], [10, 11, 12, 13, 18])

    def test_invalid_bed(self):
        for span in [(-1, 2), (9, 9), (10, 6)]:
            with self.subTest(span=span), self.assertRaises(ValueError):
                Regions([span])

    def test_allele_dosage(self):
        for gt in ["0/1", "0|1", "1|0", "1/0"]:
            self.assertEqual(dosage(gt), 1)
        self.assertEqual(dosage("1|1"), 2)
        self.assertEqual(dosage("0/0"), 0)
        for gt in [".", ".|1", "./.", "1"]:
            self.assertIsNone(dosage(gt))
        with self.assertRaises(ValueError):
            dosage("1/2")

    def tiny_vcf(self, score="-1.3", sample="NA12878NIST", reference="hg19"):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "fixture.vcf.gz"
            with gzip.open(path, "wt") as out:
                out.write(f"##reference={reference}\n")
                out.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n")
                out.write(f"chr21\t10\t.\tA\tC\t.\t{FLAG}\tX=1;VQSLOD={score}\tGT\t1/0\n")
                out.write("chr21\t15\t.\tAA\tA\t.\tPASS\t.\tGT\t0/1\n")
            return read_vcf(path, truth=False)

    def test_read_query(self):
        q = self.tiny_vcf()
        self.assertEqual(q.calls[10].lod, -1.3)
        self.assertEqual(q.complex_spans, [(14, 16)])
        self.assertEqual(q.calls[10].dosage, 1)

    def test_bad_quality_sample_or_build(self):
        for kwargs in [{"sample": "other"}, {"score": "nan"}, {"reference": "hg38"}]:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                self.tiny_vcf(**kwargs)

    def test_offline_and_modified_cache(self):
        with TemporaryDirectory() as tmp:
            cache = Path(tmp)
            with self.assertRaises(FileNotFoundError):
                data.prepare(cache, offline=True)
            (cache / data.TRUTH).write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                data.prepare(cache, offline=True)

    def test_download_is_checked_before_publish(self):
        payload = b"binary example"
        with TemporaryDirectory() as tmp:
            cache = Path(tmp)
            expected = hashlib.sha256(payload).hexdigest()
            with patch.object(data, "DIGESTS", {"fixture": expected}):
                with patch.object(data, "urlopen", return_value=BytesIO(b"changed")):
                    with self.assertRaises(ValueError):
                        data.prepare(cache)
                self.assertFalse(list(cache.iterdir()))
                with patch.object(data, "urlopen", return_value=BytesIO(payload)):
                    data.prepare(cache)
                data.prepare(cache, offline=True)
                self.assertEqual((cache / "fixture").read_bytes(), payload)


class TestEvaluation(TestCase):
    def test_complex_spans_from_either_input(self):
        truth = Callset({pos: HET for pos in range(1, 13)}, [(2, 4)])
        query = Callset({}, [(7, 8)], {11})
        b = Benchmark(truth, query, Regions([(0, 11)]))
        sites, counts = b.eligible(1)
        self.assertEqual([s.pos for s in sites], [1, 6, 10])
        self.assertEqual(counts["outside_confidence"], 1)
        self.assertEqual(counts["ambiguous"], 1)
        self.assertEqual(counts["complex_neighborhood"], 7)

    def test_reference_disagreement(self):
        b = Benchmark(Callset({1: HET}), Callset({1: Call("T", "G", 1, "PASS")}),
                      Regions([(0, 10)]))
        with self.assertRaisesRegex(ValueError, "Discordant reference"):
            b.eligible()

    def test_genotype_and_alt_mismatch_count_in_both_directions(self):
        sites = [Site(1, HET, HOM), Site(2, HET, OTHER), Site(3, HET, HET),
                 Site(4, None, HOM), Site(5, HET, None), Site(6, HET, FAIL)]
        row = score(sites, "pass")
        self.assertEqual((row["tp"], row["fp"], row["fn"]), (1, 3, 4))
        self.assertEqual((row["wrong_alt"], row["wrong_gt"]), (1, 1))
        self.assertEqual(row["precision"], 1 / 4)
        self.assertEqual(row["recall"], 1 / 5)
        self.assertAlmostEqual(row["f1"], 2 / 9)
        self.assertEqual(score(sites, "all")["truth"], row["truth"])

    def test_cutoff_inclusive_and_other_filters_preserved(self):
        self.assertTrue(include(FAIL, "expanded", -3))
        self.assertFalse(include(FAIL, "expanded", -2.9))
        compound = Call("A", "C", 1, FLAG + ";LowQD", 3)
        self.assertFalse(include(compound, "expanded", -3))
        self.assertTrue(include(compound, "all"))
        self.assertTrue(include(HET, "expanded", 100))

    def test_zero_denominators(self):
        self.assertIsNone(score([], "all")["precision"])
        self.assertIsNone(added([], -3)["added_precision"])
        self.assertEqual(score([Site(1, HET, None)], "pass")["recall"], 0)

    def test_split_and_leakage_guard(self):
        self.assertEqual(Site(SPLIT, HET, HET).split, "development")
        future = Site(SPLIT + 1, HET, HET)
        with self.assertRaises(ValueError):
            select_cutoff([Site(1, HET, HET), future])

    def test_strict_tie_break_and_fallback(self):
        dev = [Site(i, HET, FAIL) for i in range(1, 202)]
        self.assertEqual(select_cutoff(dev)[0], -3)
        self.assertIsNone(select_cutoff(dev[:10])[0])
        self.assertFalse(include(FAIL, "expanded", None))
