"""Each step of ./run-analysis.sh on the class reads writes what the next step needs.

Run in the Codespace from the repository root:
    python3 -m unittest discover -s tests -v

The image has no pytest, so these use Python's own unittest (pytest also runs them).
BLAST runs with --offline so the test does not depend on NCBI.
Pass and pair counts are checked only after the first Codespace run confirms them.
"""

import json
import re
import subprocess
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"


def run(*args):
    return subprocess.run(args, cwd=ROOT, capture_output=True, text=True)


def fasta_ids(path):
    return [
        line[1:].split()[0]
        for line in path.read_text().splitlines()
        if line.startswith(">")
    ]


class TestPipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.runs = {}
        for step in ("qc", "frame", "consensus", "align"):
            cls.runs[step] = run("./run-analysis.sh", step)
        cls.runs["blast"] = run(
            "python3",
            "modules/identification/identify_species.py",
            "results/consensus/consensus_sequences.fasta",
            "results/blast/",
            "--offline",
        )

    def check_ok(self, step):
        r = self.runs[step]
        self.assertEqual(r.returncode, 0, f"{step} failed:\n{r.stdout}\n{r.stderr}")

    def test_qc(self):
        self.check_ok("qc")
        for name in ("qc_report.html", "qc_results.json", "passed_sequences.fasta"):
            self.assertTrue((RESULTS / "qc" / name).is_file(), name)
        results = json.loads((RESULTS / "qc" / "qc_results.json").read_text())
        reads = sorted((ROOT / "data" / "class_reads").glob("*.ab1"))
        self.assertEqual(len(results), len(reads))
        html = (RESULTS / "qc" / "qc_report.html").read_text()
        self.assertIn("Trace problems", html)

    def test_frame(self):
        self.check_ok("frame")
        self.assertTrue((RESULTS / "frame" / "frame_report.html").is_file())
        frame = json.loads((RESULTS / "frame" / "frame_results.json").read_text())
        passed = fasta_ids(RESULTS / "qc" / "passed_sequences.fasta")
        self.assertEqual(sorted(e["read"] for e in frame), sorted(passed))
        for e in frame:
            self.assertEqual(set(e["stops"]), {"1", "2", "3"})

    def test_consensus(self):
        self.check_ok("consensus")
        self.assertTrue((RESULTS / "consensus" / "consensus_report.html").is_file())
        ids = fasta_ids(RESULTS / "consensus" / "consensus_sequences.fasta")
        passed = fasta_ids(RESULTS / "qc" / "passed_sequences.fasta")
        both = {
            s
            for s in {p.split("_")[0][:-1] for p in passed}
            if any(p.startswith(s + "F_") for p in passed)
            and any(p.startswith(s + "R_") for p in passed)
        }
        self.assertEqual(sorted(ids), sorted(both))
        for i in ids:
            self.assertRegex(i, r"^SMP\d{2}$")

    def test_align(self):
        self.check_ok("align")
        aligned = RESULTS / "alignment" / "aligned_sequences.fasta"
        self.assertTrue(aligned.is_file())
        self.assertTrue((RESULTS / "alignment" / "alignment_report.html").is_file())
        refs = fasta_ids(
            ROOT / "data" / "reference_sequences" / "socal_mosquitoes.fasta"
        )
        cons = fasta_ids(RESULTS / "consensus" / "consensus_sequences.fasta")
        self.assertEqual(len(fasta_ids(aligned)), len(refs) + len(cons))
        lengths = {
            len(s.replace("\n", ""))
            for s in re.split(r">.*\n", aligned.read_text())
            if s.strip()
        }
        self.assertEqual(len(lengths), 1, "aligned sequences differ in length")

    def test_blast_offline(self):
        self.check_ok("blast")
        self.assertTrue((RESULTS / "blast" / "blast_report.html").is_file())


if __name__ == "__main__":
    unittest.main()
