"""Primer matching and the sample sheet (modules/primers/primers.py).

Run in the Codespace from the repository root:
    python3 -m unittest discover -s tests -v
"""

import sys
import tempfile
import unittest
from pathlib import Path

from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "modules"))

from primers.primers import (  # noqa: E402
    PRIMER_ANCHOR,
    PRIMER_MAX_MISMATCHES,
    SampleSheetError,
    degenerate_match,
    find_opposite_primer,
    load_primers,
    load_sample_sheet,
    parse_read_name,
)

PRIMER_FILE = ROOT / "data" / "primer_sequences.tsv"
FILLER = "ACGT" * 30


def rc(seq):
    return str(Seq(seq).reverse_complement())


class TestPrimerFile(unittest.TestCase):
    def test_two_sets_one_forward_one_reverse(self):
        primers = load_primers(PRIMER_FILE)
        self.assertEqual(sorted(primers), ["folmer", "hoque"])
        self.assertEqual(primers["hoque"]["F"].name, "AU-COI-F")
        self.assertEqual(primers["hoque"]["R"].sequence, "TAWACTTCWGGRTGWCCRAARAATCA")
        self.assertEqual(primers["folmer"]["F"].name, "LCO1490")
        self.assertEqual(primers["folmer"]["R"].name, "HCO2198")

    def test_set_without_reverse_primer_is_an_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.tsv"
            path.write_text("primer_set\tdirection\tname\tsequence\nx\tF\tP1\tACGT\n")
            with self.assertRaises(ValueError):
                load_primers(path)


class TestMatching(unittest.TestCase):
    def test_iupac_code_matches_either_base(self):
        for base in "AT":
            self.assertEqual(degenerate_match("CCWGG", f"TTCC{base}GGTT"), (2, 0))

    def test_best_hit_is_fewest_mismatches_then_leftmost(self):
        primer = "ACGTACGTAC"
        one_off = "ACGTACGTAA"
        seq = "TTT" + one_off + "TTT" + primer + "TTT" + primer
        self.assertEqual(degenerate_match(primer, seq), (16, 0))

    def test_too_many_mismatches_is_not_found(self):
        primer = "ACGTACGTACGTACG"
        self.assertEqual((PRIMER_ANCHOR, PRIMER_MAX_MISMATCHES), (15, 1))
        two = "TCGTACGTACGTACC"                  # 2 mismatches
        self.assertIsNone(degenerate_match(primer, "GG" + two + "GG"))
        one = "TCGTACGTACGTACG"                  # 1 mismatch
        self.assertEqual(degenerate_match(primer, "GG" + one + "GG"), (2, 1))


class TestOppositePrimer(unittest.TestCase):
    def setUp(self):
        self.hoque = load_primers(PRIMER_FILE)["hoque"]

    def test_forward_read_ends_at_the_reverse_primer(self):
        read = FILLER + rc("TATACTTCAGGATGACCAAAAAATCA") + "GATC"
        hit = find_opposite_primer(read, self.hoque, "F")
        self.assertEqual(hit.name, "AU-COI-R")
        self.assertEqual(hit.position, len(FILLER))
        self.assertEqual(hit.mismatches, 0)
        self.assertEqual(read[: hit.position], FILLER)

    def test_reverse_read_ends_at_the_forward_primer(self):
        read = FILLER + rc("TATTTTCAACAAATCATAAAGATATTGGAAC") + "GATC"
        hit = find_opposite_primer(read, self.hoque, "R")
        self.assertEqual(hit.name, "AU-COI-F")
        self.assertEqual(hit.position, len(FILLER))

    def test_no_primer(self):
        self.assertIsNone(find_opposite_primer(FILLER, self.hoque, "F"))

    def test_read_runs_off_the_template_inside_the_primer(self):
        """As in the fall 2026 forward reads: the primer's 3' end is read exactly, then the read
        turns into miscalled A's where the template ends. Only the 3' end is matched."""
        site = rc("TATACTTCAGGATGACCAAAAAATCA")
        read = FILLER + site[:PRIMER_ANCHOR] + "A" * 30
        hit = find_opposite_primer(read, self.hoque, "F")
        self.assertEqual(hit.position, len(FILLER))
        self.assertEqual(hit.mismatches, 0)

    def test_read_ends_before_the_anchor(self):
        site = rc("TATACTTCAGGATGACCAAAAAATCA")
        self.assertIsNone(find_opposite_primer(FILLER + site[: PRIMER_ANCHOR - 3], self.hoque, "F"))


class TestReadNames(unittest.TestCase):
    def test_sample_and_direction(self):
        self.assertEqual(parse_read_name("SMP01F_E02_008"), ("SMP01", "F"))
        self.assertEqual(parse_read_name("SMP01R_F02_006.ab1"), ("SMP01", "R"))
        self.assertEqual(parse_read_name("CZ1R_EMPTYWELL_D05_041"), ("CZ1", "R"))
        self.assertIsNone(parse_read_name("notes"))


class TestSampleSheet(unittest.TestCase):
    def setUp(self):
        self.primers = load_primers(PRIMER_FILE)
        self.tmp = tempfile.TemporaryDirectory()
        self.sheet = Path(self.tmp.name) / "primers.tsv"

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, rows):
        self.sheet.write_text("# test sheet\nsample\tprimer_set\n" + "".join(f"{a}\t{b}\n" for a, b in rows))

    def test_absent_sheet_means_no_primer_sets(self):
        missing = Path(self.tmp.name) / "none.tsv"
        self.assertIsNone(load_sample_sheet(missing, ["A1F_x"], self.primers))
        self.assertIsNone(load_sample_sheet(None, ["A1F_x"], self.primers))

    def test_sheet_gives_each_sample_its_set(self):
        self.write([("A1", "hoque"), ("B2", "folmer"), ("C3", "hoque")])
        sheet = load_sample_sheet(self.sheet, ["A1F_x", "A1R_x", "B2F_x"], self.primers)
        self.assertEqual(sheet, {"A1": "hoque", "B2": "folmer", "C3": "hoque"})

    def test_read_of_unknown_sample_is_an_error(self):
        self.write([("A1", "hoque")])
        with self.assertRaises(SampleSheetError) as e:
            load_sample_sheet(self.sheet, ["Z9F_E01_001.ab1"], self.primers)
        self.assertIn("Z9F_E01_001.ab1", str(e.exception))
        self.assertIn(str(self.sheet), str(e.exception))

    def test_unknown_primer_set_is_an_error(self):
        self.write([("A1", "lepidoptera")])
        with self.assertRaises(SampleSheetError) as e:
            load_sample_sheet(self.sheet, ["A1F_x"], self.primers)
        self.assertIn("lepidoptera", str(e.exception))
        self.assertIn(str(self.sheet), str(e.exception))

    def test_duplicate_sample_is_an_error(self):
        self.write([("A1", "hoque"), ("A1", "folmer")])
        with self.assertRaises(SampleSheetError):
            load_sample_sheet(self.sheet, ["A1F_x"], self.primers)

    def test_course_sheets_match_their_reads(self):
        for folder, count in (("fall_2026", 37), ("class_reads", 15)):
            reads = sorted(p.name for p in (ROOT / "data" / folder).glob("*.ab1"))
            sheet = load_sample_sheet(ROOT / "data" / folder / "primers.tsv", reads, self.primers)
            self.assertEqual(len(sheet), count, folder)
        self.assertEqual(set(sheet.values()), {"hoque"})


if __name__ == "__main__":
    unittest.main()
