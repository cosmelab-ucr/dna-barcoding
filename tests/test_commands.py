"""./run-analysis.sh: a step whose input is missing names the step to run first and exits 1.

Runs on a copy of the repository without results/, so the student's own results are untouched.
    python3 -m unittest discover -s tests -v
"""

import shutil
import subprocess
import tempfile
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# step -> the step the message must tell the student to run first
NEEDS = {
    "frame": "qc",
    "consensus": "qc",
    "align": "consensus",
    "blast": "consensus",
    "zip": "qc",
}


class TestCommands(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.repo = Path(cls.tmp.name) / "repo"
        shutil.copytree(
            ROOT, cls.repo, ignore=shutil.ignore_patterns("results", ".git")
        )

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def run_step(self, *args):
        return subprocess.run(
            ["./run-analysis.sh", *args],
            cwd=self.repo,
            capture_output=True,
            text=True,
        )

    def test_missing_input(self):
        for step, first in NEEDS.items():
            with self.subTest(step=step):
                r = self.run_step(step)
                self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
                self.assertIn(f"./run-analysis.sh {first}", r.stdout + r.stderr)

    def test_zip(self):
        """Step 6 packs results/ and a README.txt into dna-barcoding-results.zip."""
        report = self.repo / "results/qc/qc_report.html"
        report.parent.mkdir(parents=True, exist_ok=True)
        report.write_text("<html></html>")
        try:
            r = self.run_step("zip")
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            with zipfile.ZipFile(self.repo / "dna-barcoding-results.zip") as z:
                names = z.namelist()
            self.assertIn("README.txt", names)
            self.assertIn("results/qc/qc_report.html", names)
        finally:
            shutil.rmtree(self.repo / "results")
            (self.repo / "dna-barcoding-results.zip").unlink(missing_ok=True)

    def test_six_steps(self):
        """README, step banners, report badges and run-analysis.sh all count six steps."""
        import re

        readme = (ROOT / "README.md").read_text()
        self.assertIn("## 🧬 The Six Steps", readme)
        self.assertNotIn("five steps", readme.lower())
        self.assertIn(
            "total_steps: int = 6", (ROOT / "modules/show_welcome.py").read_text()
        )
        badges = []
        for f in (ROOT / "modules").rglob("*.py"):
            badges += re.findall(r"Step \d of (\d)", f.read_text())
        self.assertEqual(len(badges), 5)
        self.assertEqual(set(badges), {"6"})
        self.assertIn(
            "qc | frame | consensus | align | blast | zip",
            (ROOT / "run-analysis.sh").read_text(),
        )

    def test_unknown_step(self):
        r = self.run_step("tree")
        self.assertEqual(r.returncode, 1)


if __name__ == "__main__":
    unittest.main()
