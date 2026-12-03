"""No 2025 sample name and no 2025 course machinery is left in the repository.

The 2025 sample names are not in this repository. To run the name check, put them,
comma separated, in the variable SAMPLE_NAMES_2025 before running the tests:
    python3 -m unittest discover -s tests -v
"""

import os
import re
import unittest
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent
OLD_WORDS = re.compile(
    r"Classroom|autograd|git push|\bsubmit\b|submission/|Fall 2025",
    re.I,
)
NAMES = [n for n in os.getenv("SAMPLE_NAMES_2025", "").split(",") if n]


# Spec Kit and instructor folders describe the course machinery itself, so they are not checked.
# The tree step is part of the course again (Lab 10), so tree words are no longer banned.
NOT_COURSE = (".specify", "specs", ".claude", ".agents", "hpc", ".apptainer", ".worktrees")


def repo_files(skip=(".git", "results", "results_fall_2026", "tests")):
    for p in ROOT.rglob("*"):
        parts = p.relative_to(ROOT).parts
        if (
            p.is_file()
            and parts[0] not in skip + NOT_COURSE + (".ruff_cache",)
            and "__pycache__" not in parts
        ):
            yield p


class TestClean(unittest.TestCase):
    def test_no_2025_course_words(self):
        found = []
        for p in repo_files():
            if p.relative_to(ROOT).parts[0] == "container" or p.suffix == ".ab1":
                continue
            try:
                text = p.read_text()
            except UnicodeDecodeError:
                continue
            for n, line in enumerate(text.splitlines(), 1):
                m = OLD_WORDS.search(line)
                if m:
                    found.append(f"{p.relative_to(ROOT)}:{n}: {m.group(0)}")
        self.assertEqual(found, [], "\n".join(found))

    @unittest.skipUnless(NAMES, "SAMPLE_NAMES_2025 not set")
    def test_no_2025_sample_names(self):
        found = []
        for p in repo_files(skip=(".git", "results")):
            rel = str(p.relative_to(ROOT))
            data = p.read_bytes()
            for name in NAMES:
                if name in rel or name.encode() in data:
                    found.append(f"{rel}: {name}")
            if p.suffix == ".ab1":
                smpl = SeqIO.read(p, "abi").annotations["abif_raw"].get("SMPL1", b"")
                if not re.fullmatch(rb"SMP\d{2}", smpl):
                    found.append(f"{rel}: SMPL1 {smpl!r}")
        self.assertEqual(found, [], "\n".join(found))


if __name__ == "__main__":
    unittest.main()
