"""./run-analysis.sh: a step whose input is missing names the step to run first and exits 1.

Runs on a copy of the repository without results/, so the student's own results are untouched.
    python3 -m unittest discover -s tests -v
"""

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# step -> the step the message must tell the student to run first
NEEDS = {"frame": "qc", "consensus": "qc", "align": "consensus", "blast": "consensus"}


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

    def test_unknown_step(self):
        r = self.run_step("tree")
        self.assertEqual(r.returncode, 1)


if __name__ == "__main__":
    unittest.main()
