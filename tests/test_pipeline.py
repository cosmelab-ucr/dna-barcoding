"""Each step of ./run-analysis.sh on the class reads writes what the next step needs.

Run in the Codespace from the repository root:
    python3 -m unittest discover -s tests -v

The image has no pytest, so these use Python's own unittest (pytest also runs them).
BLAST is not run here: it asks NCBI over the internet.
"""

import json
import re
import subprocess
import time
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


def passed_samples(results):
    """Samples with at least one read that passed QC: the samples that must have a sequence."""
    qc = json.loads((results / "qc" / "qc_results.json").read_text())
    return {re.match(r"(.+?)[FR](_|\.|$)", r["file"]).group(1) for r in qc if r["qc_status"] == "PASS"}


def check_tree(test, results, r, started):
    """The tree has one tip per sample with a passed read plus every reference sequence, and
    this run drew it: a new tree.png, and support values on the rectangular picture."""
    test.assertEqual(r.returncode, 0, f"tree failed:\n{r.stdout}\n{r.stderr}")
    tree = (results / "tree" / "tree.treefile").read_text()
    tips = set(re.findall(r"[(,]([^(),:;]+):", tree))
    refs = fasta_ids(ROOT / "data" / "reference_sequences" / "socal_mosquitoes.fasta")
    test.assertEqual(len(refs), 46)
    test.assertEqual(tips, passed_samples(results) | set(refs))
    test.assertTrue((results / "tree" / "tree_report.html").is_file())
    png = results / "tree" / "tree.png"
    test.assertGreater(png.stat().st_size, 0)
    test.assertGreaterEqual(png.stat().st_mtime, started, "tree.png is from an earlier run")
    supports = re.findall(r"\)(\d+(?:\.\d+)?):", tree)
    svg = (results / "tree" / "tree_rectangular.svg").read_text()
    test.assertEqual(svg.count("<text"), len(tips) + len(supports), "support values missing from the picture")
    red = set(re.findall(r'<text[^>]*fill:rgb\(100\.0%,42\.0%,42\.0%\)[^>]*>([^<]+)</text>', svg))
    test.assertEqual(red, passed_samples(results), "class samples (and only they) are drawn in red")


class TestPipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.runs = {}
        cls.started = time.time()
        for step in ("qc", "frame", "consensus", "align", "tree"):
            cls.runs[step] = run("./run-analysis.sh", step)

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
        """Every sample with at least one read that passed QC has a sequence (merged or single)."""
        self.check_ok("consensus")
        self.assertTrue((RESULTS / "consensus" / "consensus_report.html").is_file())
        ids = fasta_ids(RESULTS / "consensus" / "consensus_sequences.fasta")
        self.assertEqual(sorted(ids), sorted(passed_samples(RESULTS)))
        for i in ids:
            self.assertRegex(i, r"^SMP\d{2}$")

    def test_class_read_outcome(self):
        """Last year's reads: 12 of 30 pass; four pairs merge, four samples have one read."""
        results = json.loads((RESULTS / "qc" / "qc_results.json").read_text())
        self.assertEqual(sum(r["qc_status"] == "PASS" for r in results), 12)
        self.assertEqual(
            sorted(passed_samples(RESULTS)),
            ["SMP02", "SMP03", "SMP04", "SMP06", "SMP10", "SMP13", "SMP14", "SMP15"],
        )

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

    def test_tree(self):
        check_tree(self, RESULTS, self.runs["tree"], self.started)


RESULTS_FALL = ROOT / "results_fall_2026"


def snapshot(folder):
    """Every file under a folder with its size and change time."""
    return {
        p.relative_to(folder).as_posix(): (p.stat().st_size, p.stat().st_mtime_ns)
        for p in folder.rglob("*")
        if p.is_file()
    } if folder.is_dir() else {}


class TestFall2026(unittest.TestCase):
    """./lab10-analysis.sh on the fall 2026 reads, in results_fall_2026/ only."""

    @classmethod
    def setUpClass(cls):
        cls.before = snapshot(RESULTS)
        cls.runs = {}
        cls.started = time.time()
        for step in ("qc", "frame", "consensus", "align", "tree"):
            cls.runs[step] = run("./lab10-analysis.sh", step)
        cls.after = snapshot(RESULTS)

    def check_ok(self, step):
        r = self.runs[step]
        self.assertEqual(r.returncode, 0, f"{step} failed:\n{r.stdout}\n{r.stderr}")

    def test_qc(self):
        self.check_ok("qc")
        results = json.loads((RESULTS_FALL / "qc" / "qc_results.json").read_text())
        self.assertEqual(len(results), 74)
        samples = json.loads((RESULTS_FALL / "qc" / "qc_samples.json").read_text())
        self.assertEqual(len(samples), 37)

    def test_consensus(self):
        self.check_ok("frame")
        self.check_ok("consensus")
        fasta = (RESULTS_FALL / "consensus" / "consensus_sequences.fasta").read_text()
        ids = fasta_ids(RESULTS_FALL / "consensus" / "consensus_sequences.fasta")
        self.assertEqual(sorted(ids), sorted(passed_samples(RESULTS_FALL)))
        self.assertIn(">CZ1 single read (reverse)", fasta)

    def test_align(self):
        self.check_ok("align")
        aligned = fasta_ids(RESULTS_FALL / "alignment" / "aligned_sequences.fasta")
        cons = fasta_ids(RESULTS_FALL / "consensus" / "consensus_sequences.fasta")
        refs = fasta_ids(ROOT / "data" / "reference_sequences" / "socal_mosquitoes.fasta")
        self.assertEqual(len(aligned), len(cons) + len(refs))

    def test_tree(self):
        check_tree(self, RESULTS_FALL, self.runs["tree"], self.started)

    def test_class_results_untouched(self):
        self.assertEqual(self.before, self.after)


if __name__ == "__main__":
    unittest.main()
