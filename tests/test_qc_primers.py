"""QC step: each passed read is cut just before the opposite PCR primer.

Run in the Codespace from the repository root:
    python3 -m unittest discover -s tests -v
"""

import json
import random
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "modules"))
sys.path.insert(0, str(ROOT / "modules" / "quality_control"))

from primers.primers import load_primers  # noqa: E402
from qc_chromatograms import fasta_header, primer_trim  # noqa: E402

PRIMERS = load_primers(ROOT / "data" / "primer_sequences.tsv")
HOQUE_R = "TATACTTCAGGATGACCAAAAAATCA"  # AU-COI-R with each IUPAC code resolved
random.seed(1)
GOOD = "".join(random.choice("ACGT") for _ in range(200))
TAIL = "".join(random.choice("ACGT") for _ in range(50))
READ = GOOD + str(Seq(HOQUE_R).reverse_complement()) + TAIL

HEADER = re.compile(
    r"^>(\S+) q20=(\d+) primer_set=(\w+) "
    r"primer=(found|low-quality_end_only|not_found|no_sample_sheet) "
    r"trim_start=(\d+) cut_end=(\d+|none)$"
)


class TestPrimerTrim(unittest.TestCase):
    def test_cut_before_the_opposite_primer(self):
        r = primer_trim(READ, 0, 0, "hoque", PRIMERS, "F")
        self.assertEqual(r["primer_status"], "found")
        self.assertTrue(r["primer_found"])
        self.assertEqual(r["opposite_primer"], "AU-COI-R")
        self.assertEqual(r["primer_mismatches"], 0)
        self.assertEqual(r["primer_cut"], 200)          # 1-based: the last kept base
        self.assertEqual(READ[r["kept_start"]:r["kept_end"]], GOOD)
        self.assertEqual(r["final_length"], 200)

    def test_cut_after_quality_trim(self):
        r = primer_trim(READ, 5, 10, "hoque", PRIMERS, "F")
        self.assertEqual(r["primer_status"], "found")
        self.assertEqual(READ[r["kept_start"]:r["kept_end"]], GOOD[5:])
        self.assertEqual(r["primer_cut"], 200)

    def test_primer_only_in_the_trimmed_end(self):
        """The quality trim already removed the primer: report it, cut nothing more."""
        trim_end = len(TAIL) + len(HOQUE_R) - 10   # keeps 10 primer bases, fewer than the anchor
        r = primer_trim(READ, 0, trim_end, "hoque", PRIMERS, "F")
        self.assertEqual(r["primer_status"], "low-quality end only")
        self.assertFalse(r["primer_found"])
        self.assertIsNone(r["primer_cut"])
        self.assertEqual((r["kept_start"], r["kept_end"]), (0, len(READ) - trim_end))

    def test_no_primer(self):
        r = primer_trim(GOOD + TAIL, 0, 0, "hoque", PRIMERS, "F")
        self.assertEqual(r["primer_status"], "not found")
        self.assertIsNone(r["primer_mismatches"])
        self.assertEqual(r["final_length"], 250)

    def test_reverse_read_uses_the_forward_primer(self):
        r = primer_trim(READ, 0, 0, "hoque", PRIMERS, "R")
        self.assertEqual(r["opposite_primer"], "AU-COI-F")
        self.assertNotEqual(r["primer_status"], "found")

    def test_no_sample_sheet(self):
        r = primer_trim(READ, 0, 0, None, None, "F")
        self.assertEqual(r["primer_status"], "no sample sheet")
        self.assertIsNone(r["primer_set"])
        self.assertEqual(r["final_length"], len(READ))

    def test_fasta_header(self):
        r = primer_trim(READ, 0, 0, "hoque", PRIMERS, "F")
        header = fasta_header("CZ1R_EMPTYWELL_D05_041", 180, 0, r)
        self.assertEqual(
            header,
            ">CZ1R_EMPTYWELL_D05_041 q20=180 primer_set=hoque primer=found trim_start=0 cut_end=200",
        )
        r = primer_trim(READ, 0, 0, None, None, "F")
        self.assertRegex(fasta_header("X1F_A01_001", 5, 3, r), HEADER)
        self.assertIn("primer_set=none primer=no_sample_sheet", fasta_header("X1F_A01_001", 5, 3, r))


class TestQcRun(unittest.TestCase):
    """QC on a copy of sample CZ1: its forward read fails QC, its reverse read passes."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        base = Path(cls.tmp.name)
        cls.reads = base / "reads"
        cls.reads.mkdir()
        for f in (ROOT / "data" / "fall_2026").glob("CZ1*.ab1"):
            shutil.copy2(f, cls.reads)
        cls.sheet = cls.reads / "primers.tsv"
        cls.sheet.write_text("# test sheet\nsample\tprimer_set\nCZ1\thoque\nZZ9\tfolmer\n")
        cls.out = base / "qc"
        cls.out_nosheet = base / "qc_nosheet"
        cls.result = cls.qc(cls.out, "--sample-sheet", str(cls.sheet))
        cls.result_nosheet = cls.qc(cls.out_nosheet, "--sample-sheet", str(base / "absent.tsv"))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    @classmethod
    def qc(cls, out, *extra):
        return subprocess.run(
            ["python3", "modules/quality_control/qc_chromatograms.py", str(cls.reads), str(out),
             "--primers", "data/primer_sequences.tsv", *extra],
            cwd=ROOT, capture_output=True, text=True,
        )

    def test_runs(self):
        self.assertEqual(self.result.returncode, 0, self.result.stdout + self.result.stderr)
        self.assertEqual(self.result_nosheet.returncode, 0, self.result_nosheet.stdout + self.result_nosheet.stderr)

    def test_passed_read_header(self):
        lines = [ln for ln in (self.out / "passed_sequences.fasta").read_text().splitlines() if ln.startswith(">")]
        self.assertEqual(len(lines), 1)
        m = HEADER.match(lines[0])
        self.assertIsNotNone(m, lines[0])
        self.assertTrue(m.group(1).startswith("CZ1R"))
        self.assertEqual(m.group(3), "hoque")

    def test_read_fields(self):
        results = json.loads((self.out / "qc_results.json").read_text())
        self.assertEqual(len(results), 2)
        for r in results:
            for key in ("primer_set", "opposite_primer", "primer_found", "primer_status",
                        "primer_mismatches", "primer_cut", "final_length"):
                self.assertIn(key, r)
            self.assertEqual(r["primer_set"], "hoque")
            self.assertEqual(r["opposite_primer"], "AU-COI-R" if "CZ1F" in r["file"] else "AU-COI-F")

    def test_samples_file(self):
        samples = {s["sample"]: s for s in json.loads((self.out / "qc_samples.json").read_text())}
        self.assertEqual(set(samples), {"CZ1", "ZZ9"})
        self.assertEqual(samples["CZ1"]["status"], "reads found")
        self.assertEqual(len(samples["CZ1"]["reads"]), 2)
        self.assertEqual(samples["ZZ9"]["status"], "no reads found")
        self.assertEqual(samples["ZZ9"]["primer_set"], "folmer")

    def test_report(self):
        html = (self.out / "qc_report.html").read_text()
        self.assertIn("PRIMER_MAX_MISMATCHES", html)
        self.assertIn("No reads found", html)
        self.assertIn("ZZ9", html)
        self.assertIn("Primer", html)

    def test_no_sample_sheet(self):
        html = (self.out_nosheet / "qc_report.html").read_text()
        self.assertIn("No sample sheet", html)
        header = (self.out_nosheet / "passed_sequences.fasta").read_text().splitlines()[0]
        self.assertIn("primer_set=none primer=no_sample_sheet", header)


if __name__ == "__main__":
    unittest.main()
