"""hpc/run-in-container.sh: runs a command in the course image and records which image ran.

The HPC scripts are for the instructor only; students never use them. This test needs no
Apptainer: a stub named apptainer stands in for it and prints the arguments it was given.
    python3 -m unittest discover -s tests -v
"""

import hashlib
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
STUB = """#!/usr/bin/env bash
echo "STUB ARGS: $*"
exit "${STUB_EXIT:-0}"
"""


class TestRunInContainer(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        base = Path(self.tmp.name)
        self.checkout = base / "checkout"
        (self.checkout / "hpc").mkdir(parents=True)
        shutil.copy2(ROOT / "hpc" / "run-in-container.sh", self.checkout / "hpc")
        self.image_dir = self.checkout / ".apptainer"
        self.image_dir.mkdir()
        self.sif = self.image_dir / "dna-barcoding-analysis.sif"
        self.sif.write_bytes(b"not a real image")
        self.record = self.image_dir / "dna-barcoding-analysis.sif.sha256"
        bin_dir = base / "bin"
        bin_dir.mkdir()
        stub = bin_dir / "apptainer"
        stub.write_text(STUB)
        stub.chmod(0o755)
        self.env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")

    def tearDown(self):
        self.tmp.cleanup()

    def write_record(self, digest=None):
        digest = digest or hashlib.sha256(self.sif.read_bytes()).hexdigest()
        self.record.write_text(
            f"sha256 {digest}\npulled 2026-12-02T12:34:00\n"
            "image docker://ghcr.io/cosmelab/dna-barcoding-analysis:latest\n"
        )
        return digest

    def run_script(self, *args, stub_exit=0):
        env = dict(self.env, STUB_EXIT=str(stub_exit))
        return subprocess.run(
            ["bash", str(self.checkout / "hpc" / "run-in-container.sh"), *args],
            cwd=self.checkout,
            env=env,
            capture_output=True,
            text=True,
        )

    def test_missing_image(self):
        self.sif.unlink()
        r = self.run_script("true")
        self.assertEqual(r.returncode, 1)
        self.assertIn("hpc/pull-image.sh", r.stdout + r.stderr)

    def test_missing_record(self):
        r = self.run_script("true")
        self.assertEqual(r.returncode, 1)
        self.assertIn("hpc/pull-image.sh", r.stdout + r.stderr)
        self.assertNotIn("STUB ARGS", r.stdout)

    def test_record_does_not_match(self):
        self.write_record(digest="0" * 64)
        r = self.run_script("true")
        self.assertEqual(r.returncode, 1)
        self.assertIn("does not match", r.stdout + r.stderr)
        self.assertNotIn("STUB ARGS", r.stdout)

    def test_runs_with_checkout_at_workspace(self):
        digest = self.write_record()
        r = self.run_script("./lab10-analysis.sh", "qc")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn(digest, r.stdout)
        self.assertIn("ghcr.io/cosmelab/dna-barcoding-analysis:latest", r.stdout)
        self.assertIn("Commit:", r.stdout)
        self.assertIn(
            f"STUB ARGS: exec --cleanenv --bind {self.checkout.resolve()}:/workspace "
            f"--pwd /workspace {self.sif.resolve()} ./lab10-analysis.sh qc",
            r.stdout,
        )

    def test_passes_ncbi_email(self):
        self.write_record()
        self.env["NCBI_EMAIL"] = "someone@example.org"
        r = self.run_script("true")
        self.assertIn("STUB ARGS: exec --cleanenv --env NCBI_EMAIL=someone@example.org --bind", r.stdout)

    def test_default_command(self):
        self.write_record()
        r = self.run_script()
        self.assertIn("./run-analysis.sh all", r.stdout)

    def test_exit_status_is_the_commands(self):
        self.write_record()
        r = self.run_script("false", stub_exit=3)
        self.assertEqual(r.returncode, 3)


    def test_scratch_folder_is_removed(self):
        """The run's own tmp and cache folders are deleted after a run that passes or fails."""
        self.write_record()
        for stub_exit in (0, 3):
            self.run_script("true", stub_exit=stub_exit)
            left = list((self.image_dir / "tmp").glob("*")) if (self.image_dir / "tmp").exists() else []
            self.assertEqual(left, [], f"left after exit {stub_exit}")


class TestPullImage(unittest.TestCase):
    def test_writes_the_image_record(self):
        text = (ROOT / "hpc" / "pull-image.sh").read_text()
        self.assertIn("dna-barcoding-analysis.sif.sha256", text)
        self.assertIn("sha256sum", text)


if __name__ == "__main__":
    unittest.main()
