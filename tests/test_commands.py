"""./run-analysis.sh and ./lab10-analysis.sh: steps, missing inputs, results folders and the zip.

Runs on a copy of the repository without results, so the student's own results are untouched.
    python3 -m unittest discover -s tests -v
"""

import os
import re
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
    "tree": "align",
    "zip": "qc",
}

# script -> (results folder, zip file, reads folder)
SCRIPTS = {
    "./run-analysis.sh": ("results", "dna-barcoding-results.zip", "data/class_reads"),
    "./lab10-analysis.sh": ("results_fall_2026", "dna-barcoding-results-fall2026.zip", "data/fall_2026"),
}

STEPS = "qc | frame | consensus | align | blast | tree | zip"


class TestCommands(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.repo = Path(cls.tmp.name) / "repo"
        shutil.copytree(
            ROOT,
            cls.repo,
            ignore=shutil.ignore_patterns(
                "results", "results_fall_2026", ".git", ".apptainer", ".worktrees", "*.zip"
            ),
        )

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def tearDown(self):
        for results, zip_file, _ in SCRIPTS.values():
            shutil.rmtree(self.repo / results, ignore_errors=True)
            (self.repo / zip_file).unlink(missing_ok=True)

    def run_script(self, script, *args, env=None):
        return subprocess.run(
            [script, *args],
            cwd=self.repo,
            capture_output=True,
            text=True,
            env=dict(os.environ, **(env or {})),
        )

    def test_step_list(self):
        self.assertIn(STEPS, (ROOT / "run-analysis.sh").read_text())

    def test_unknown_step(self):
        for script in SCRIPTS:
            with self.subTest(script=script):
                r = self.run_script(script, "nonsense")
                self.assertEqual(r.returncode, 1)
                self.assertIn("qc, frame, consensus, align, blast, tree or zip", r.stdout + r.stderr)

    def test_missing_input(self):
        for script, (results, _, _) in SCRIPTS.items():
            for step, first in NEEDS.items():
                with self.subTest(script=script, step=step):
                    r = self.run_script(script, step)
                    out = r.stdout + r.stderr
                    self.assertEqual(r.returncode, 1, out)
                    self.assertIn(f"{script} {first} first", out)
                    self.assertIn(f"{results}/", out)

    def test_module_messages_name_the_script(self):
        """A module that finds no input names the script the student typed."""
        modules = {
            "modules/reading_frame/check_frame.py": "qc",
            "modules/consensus/create_consensus.py": "qc",
            "modules/alignment/align_sequences.py": "consensus",
            "modules/identification/identify_species.py": "consensus",
        }
        for module, first in modules.items():
            with self.subTest(module=module):
                r = subprocess.run(
                    ["python3", module, "missing.fasta", "out_dir"],
                    cwd=self.repo,
                    capture_output=True,
                    text=True,
                    env=dict(os.environ, SCRIPT_NAME="./lab10-analysis.sh"),
                )
                self.assertEqual(r.returncode, 1)
                out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)  # Rich colours
                self.assertIn(f"./lab10-analysis.sh {first}", out)
                shutil.rmtree(self.repo / "out_dir", ignore_errors=True)
        # every other mention of the Lab 9 command in a module is the default of SCRIPT_NAME
        for f in (ROOT / "modules").rglob("*.py"):
            for line in f.read_text().splitlines():
                if "./run-analysis.sh" in line and not line.strip().startswith("#"):
                    self.assertIn("SCRIPT_NAME", line, f"{f}: {line.strip()}")

    def test_zip(self):
        """zip packs the script's results folder, the tree, and a README.txt naming the reads."""
        for script, (results, zip_file, reads) in SCRIPTS.items():
            with self.subTest(script=script):
                for path in ("qc/qc_report.html", "tree/tree_report.html"):
                    f = self.repo / results / path
                    f.parent.mkdir(parents=True, exist_ok=True)
                    f.write_text("<html></html>")
                r = self.run_script(script, "zip")
                self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
                with zipfile.ZipFile(self.repo / zip_file) as z:
                    names = z.namelist()
                    readme = z.read("README.txt").decode()
                self.assertIn(f"{results}/qc/qc_report.html", names)
                self.assertIn(f"{results}/tree/tree_report.html", names)
                self.assertIn(reads, readme)
                self.assertIn(f"{results}/tree/", readme)

    def test_seven_steps(self):
        """README, step headers, report badges and the completion screen count seven steps."""
        self.assertIn("## 🧬 The Seven Steps", (ROOT / "README.md").read_text())
        self.assertIn("total_steps: int = 7", (ROOT / "modules/show_welcome.py").read_text())
        badges = {}
        for f in (ROOT / "modules").rglob("*.py"):
            for n in re.findall(r"Step (\d) of 7", f.read_text()):
                badges[n] = f.relative_to(ROOT).as_posix()
        self.assertEqual(sorted(badges), ["1", "2", "3", "4", "5", "6"], badges)
        for f in (ROOT / "modules").rglob("*.py"):
            self.assertNotRegex(f.read_text(), r"Step \d of [56]\b", f.name)
        r = subprocess.run(["python3", "modules/show_welcome.py", "--step", "6"],
                           cwd=self.repo, capture_output=True, text=True)
        out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout)
        self.assertIn("6 of 7", out)
        self.assertIn("Tree", out)
        for script, (results, _, _) in SCRIPTS.items():
            with self.subTest(script=script):
                self.assertIn('show_welcome.py --complete "$OUTPUT_DIR" "$SCRIPT_NAME"',
                              (ROOT / "run-analysis.sh").read_text())
                r = subprocess.run(["python3", "modules/show_welcome.py", "--complete", results, script],
                                   cwd=self.repo, capture_output=True, text=True)
                out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout)
                self.assertEqual(r.returncode, 0, r.stderr)
                self.assertIn(f"{results}/", out)
                self.assertIn("tree/", out)
                if results != "results":
                    self.assertNotIn(" results/ ", out)

    def test_lab10_writes_only_its_own_files(self):
        before = {p.name for p in self.repo.iterdir()}
        report = self.repo / "results_fall_2026/qc/qc_report.html"
        report.parent.mkdir(parents=True)
        report.write_text("<html></html>")
        for step in ("frame", "zip"):
            self.run_script("./lab10-analysis.sh", step)
        new = {p.name for p in self.repo.iterdir()} - before
        self.assertEqual(new, {"results_fall_2026", "dna-barcoding-results-fall2026.zip"})


if __name__ == "__main__":
    unittest.main()
