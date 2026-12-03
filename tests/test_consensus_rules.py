"""Consensus step: when two reads are joined, how they are joined, and what is reported.

Run in the Codespace from the repository root:
    python3 -m unittest discover -s tests -v
"""

import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "modules"))
sys.path.insert(0, str(ROOT / "modules" / "consensus"))

from create_consensus import (  # noqa: E402
    MIN_IDENTITY,
    MIN_OVERLAP,
    fasta_description,
    iupac_merge,
    merge_pair,
    joins,
    overlap_identity,
    parse_qc_header,
    single_read,
)

random.seed(7)


def bases(n):
    return "".join(random.choice("ACGT") for _ in range(n))


def rc(seq):
    return str(Seq(seq).reverse_complement())


AMPLICON = bases(300)
X = bases(15)
Y = bases(15)


def info(q20=500, cut_end=None, status="not found"):
    return {"q20": q20, "primer_set": "hoque", "primer_status": status, "trim_start": 0, "cut_end": cut_end}


class TestSettings(unittest.TestCase):
    def test_values(self):
        self.assertEqual(MIN_OVERLAP, 100)
        self.assertEqual(MIN_IDENTITY, 95)


class TestIdentity(unittest.TestCase):
    def test_examples(self):
        self.assertEqual(overlap_identity("ACGT", "ACGT"), (4, 100.0))
        self.assertEqual(overlap_identity("ACGT", "ACGA"), (4, 75.0))
        self.assertEqual(overlap_identity("ACRT", "ACGT"), (4, 100.0))
        self.assertEqual(overlap_identity("ACNT", "ACGT"), (4, 100.0))
        self.assertEqual(overlap_identity("AC-T", "ACGT"), (4, 75.0))

    def test_overhangs_are_not_counted(self):
        self.assertEqual(overlap_identity("--ACGT", "TTACG-"), (3, 100.0))

    def test_codes_that_share_no_base_differ(self):
        self.assertEqual(overlap_identity("RA", "YA"), (2, 50.0))
        self.assertEqual(overlap_identity("ANA", "A-A"), (3, 66.7))   # N against a gap inside the overlap

    def test_boundary(self):
        f = "A" * 100
        r95 = "A" * 94 + "N" + "C" * 5
        r94 = "A" * 93 + "N" + "C" * 6
        self.assertEqual(overlap_identity(f, r95), (100, 95.0))
        self.assertEqual(overlap_identity(f, r94), (100, 94.0))


class TestIupac(unittest.TestCase):
    def test_pairs(self):
        expected = {"AG": "R", "CT": "Y", "AC": "M", "GT": "K", "AT": "W", "CG": "S"}
        for pair, code in expected.items():
            self.assertEqual(iupac_merge(pair[0], pair[1]), code)
            self.assertEqual(iupac_merge(pair[1], pair[0]), code)
        self.assertEqual(iupac_merge("A", "A"), "A")


class TestMerge(unittest.TestCase):
    def test_merged_pair_spans_both_reads(self):
        f = AMPLICON[30:]
        r = rc(AMPLICON[:270])
        result = merge_pair("S1", f, r, info(), info())
        self.assertEqual(result["source"], "merged")
        self.assertFalse(result["rejected_pair"])
        self.assertEqual(result["sequence"], AMPLICON)
        self.assertEqual(result["overlap"], 240)
        self.assertEqual(result["identity"], 100.0)
        self.assertEqual(result["ambiguity_codes"], 0)
        self.assertEqual(result["ends_from_primer"], "none")

    def test_disagreements_become_iupac_codes(self):
        f = list(AMPLICON[30:])
        for i in (50, 120):                       # positions 80 and 150 of the amplicon
            f[i] = {"A": "G", "G": "A", "C": "T", "T": "C"}[f[i]]
        result = merge_pair("S1", "".join(f), rc(AMPLICON[:270]), info(), info())
        self.assertEqual(result["source"], "merged")
        self.assertEqual(result["ambiguity_codes"], 2)
        for pos in (80, 150):
            self.assertIn(result["sequence"][pos], "RY")

    def test_forward_end_from_primer(self):
        result = merge_pair("S1", AMPLICON[30:], rc(AMPLICON + Y), info(cut_end=400), info())
        self.assertEqual(result["sequence"], AMPLICON)
        self.assertEqual(result["ends_from_primer"], "end")

    def test_reverse_end_from_primer(self):
        result = merge_pair("S1", X + AMPLICON[:270], rc(AMPLICON), info(), info(cut_end=400))
        self.assertEqual(result["sequence"], AMPLICON)
        self.assertEqual(result["ends_from_primer"], "start")

    def test_both_ends_from_primers(self):
        result = merge_pair("S1", X + AMPLICON, rc(AMPLICON + Y), info(cut_end=400), info(cut_end=400))
        self.assertEqual(result["sequence"], AMPLICON)
        self.assertEqual(result["ends_from_primer"], "both")

    def test_short_overlap_is_rejected(self):
        f = AMPLICON[:150]
        r = rc(AMPLICON[90:])                      # 60 bases of overlap
        result = merge_pair("S1", f, r, info(q20=140), info(q20=200))
        self.assertTrue(result["rejected_pair"])
        self.assertLess(result["overlap"], MIN_OVERLAP)
        self.assertEqual(result["source"], "single read (reverse)")
        self.assertEqual(result["sequence"], AMPLICON[90:])

    def test_identity_is_not_rounded_before_the_rule(self):
        """113 of 119 columns agree: 94.96%, shown as 95.0, but below MIN_IDENTITY."""
        self.assertFalse(joins(119, 113))
        self.assertTrue(joins(120, 114))  # exactly 95%
        self.assertFalse(joins(99, 99))  # overlap below MIN_OVERLAP

    def test_low_identity_is_rejected_forward_on_tie(self):
        other = bases(300)
        result = merge_pair("S1", AMPLICON, rc(other), info(q20=280), info(q20=280))
        self.assertTrue(result["rejected_pair"])
        self.assertLess(result["identity"], MIN_IDENTITY)
        self.assertEqual(result["source"], "single read (forward)")
        self.assertEqual(result["sequence"], AMPLICON)


class TestSingleReads(unittest.TestCase):
    def test_forward(self):
        result = single_read("S2", AMPLICON, "F", info())
        self.assertEqual((result["sequence"], result["source"]), (AMPLICON, "single read (forward)"))

    def test_reverse_is_reverse_complemented(self):
        result = single_read("S2", rc(AMPLICON), "R", info())
        self.assertEqual((result["sequence"], result["source"]), (AMPLICON, "single read (reverse)"))


class TestHeaders(unittest.TestCase):
    def test_qc_header(self):
        h = parse_qc_header("CZ1R_X q20=512 primer_set=hoque primer=low-quality_end_only trim_start=12 cut_end=none")
        self.assertEqual(h["q20"], 512)
        self.assertEqual(h["primer_set"], "hoque")
        self.assertEqual(h["primer_status"], "low-quality end only")
        self.assertEqual(h["trim_start"], 12)
        self.assertIsNone(h["cut_end"])
        h = parse_qc_header("A1F_x q20=9 primer_set=none primer=no_sample_sheet trim_start=0 cut_end=640")
        self.assertIsNone(h["primer_set"])
        self.assertEqual(h["cut_end"], 640)

    def test_old_header_without_fields(self):
        h = parse_qc_header("SMP01F_E02_008")
        self.assertIsNone(h["primer_set"])
        self.assertEqual(h["primer_status"], "no sample sheet")

    def test_consensus_description(self):
        merged = merge_pair("S1", AMPLICON[30:], rc(AMPLICON[:270]), info(), info())
        self.assertEqual(fasta_description(merged), "merged identity=100.0%")
        single = single_read("S2", AMPLICON, "F", info())
        self.assertEqual(fasta_description(single), "single read (forward)")


class TestReport(unittest.TestCase):
    def test_report_and_fasta(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fasta = tmp / "passed_sequences.fasta"
            fasta.write_text(
                f">S1F_A01_001 q20=270 primer_set=hoque primer=found trim_start=3 cut_end=303\n{AMPLICON[30:]}\n"
                f">S1R_B01_002 q20=270 primer_set=hoque primer=low-quality_end_only trim_start=0 cut_end=none\n{rc(AMPLICON[:270])}\n"
                f">S2R_C01_003 q20=250 primer_set=folmer primer=not_found trim_start=0 cut_end=none\n{rc(AMPLICON)}\n"
            )
            r = subprocess.run(
                ["python3", "modules/consensus/create_consensus.py", str(fasta), str(tmp / "out")],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            out = (tmp / "out" / "consensus_sequences.fasta").read_text()
            self.assertIn(">S1 merged identity=100.0%", out)
            self.assertIn(">S2 single read (reverse)", out)
            html = (tmp / "out" / "consensus_report.html").read_text()
            for text in ("MIN_OVERLAP", "MIN_IDENTITY", "low-quality end only", "not found",
                         "found", "hoque", "folmer", "303", "single read (reverse)"):
                self.assertIn(text, html)


if __name__ == "__main__":
    unittest.main()
