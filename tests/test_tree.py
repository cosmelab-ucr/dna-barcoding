"""Tree step (modules/phylogeny/build_tree.py, the 2025 course script with this year's changes).

Run in the Codespace from the repository root:
    python3 -m unittest discover -s tests -v

tests/data/tree_example.fasta was made by tests/data/make_tree_example.py.
"""

import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import toytree

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "modules" / "phylogeny"))

from build_tree import IQTREE_OPTIONS, single_read_samples, support_labels  # noqa: E402

EXAMPLE = ROOT / "tests" / "data" / "tree_example.fasta"


class TestHelpers(unittest.TestCase):
    def test_support_values_land_on_their_split(self):
        """toytree 3 keeps support values in node.support and draws nodes in node.idx order."""
        expected_by_tips = {frozenset("ab"): "90", frozenset("cd"): "75", frozenset("fg"): "0"}
        tree = toytree.tree("((a:1,b:1)90:1,(c:1,d:1)75:1,((f:1,g:1)0:1,h:1):1);", internal_labels="support")
        labels = support_labels(tree)
        self.assertEqual(len(labels), tree.nnodes)
        for node in tree.traverse():
            tips = frozenset(node.get_leaf_names())
            self.assertEqual(labels[node.idx], expected_by_tips.get(tips, ""), sorted(tips))

    def test_single_read_samples(self):
        self.assertEqual(single_read_samples(EXAMPLE), [("SMP03", "single read (reverse)")])

    def test_options(self):
        self.assertEqual(" ".join(IQTREE_OPTIONS), "-m MFP -B 1000 -T 1 --seed 1")


class TestTreeRun(unittest.TestCase):
    """Two runs of the script on the same alignment, in a folder inside the checkout."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(dir=ROOT)
        base = Path(cls.tmp.name)
        cls.out = [base / "one", base / "two"]
        cls.runs = [
            subprocess.run(
                ["python3", "modules/phylogeny/build_tree.py", str(EXAMPLE), str(out)],
                cwd=ROOT, capture_output=True, text=True,
            )
            for out in cls.out
        ]

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_runs(self):
        for r in self.runs:
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_outputs(self):
        for name in ("tree.treefile", "tree.png", "tree_rectangular.svg", "tree_report.html", "iqtree_run.log"):
            self.assertTrue((self.out[0] / name).is_file(), name)

    def test_same_tree_twice(self):
        self.assertEqual(
            (self.out[0] / "tree.treefile").read_text(), (self.out[1] / "tree.treefile").read_text()
        )

    def test_support_values_are_drawn(self):
        """One text per tip plus one per support value in the tree file."""
        tree = (self.out[0] / "tree.treefile").read_text()
        tips = re.findall(r"[(,]([^(),:;]+):", tree)
        supports = re.findall(r"\)(\d+(?:\.\d+)?):", tree)
        self.assertTrue(supports)
        svg = (self.out[0] / "tree_rectangular.svg").read_text()
        self.assertEqual(svg.count("<text"), len(tips) + len(supports))

    def test_report(self):
        html = (self.out[0] / "tree_report.html").read_text()
        self.assertIn("Step 6 of 7", html)
        self.assertIn("no root", html)
        self.assertIn(" ".join(IQTREE_OPTIONS), html)
        self.assertIn("95 or more:</strong> strong support", html)
        self.assertNotIn("considered reliable", html)
        self.assertNotIn("Good support", html)
        single = re.search(r'<ul id="single-reads">(.*?)</ul>', html, re.S)
        self.assertIn("SMP03", single.group(1))
        self.assertNotIn("SMP02", single.group(1))
        for old in ("Step 4 of 5", "abbreviate_tree_names", "~79 bootstrap"):
            self.assertNotIn(old, html)


if __name__ == "__main__":
    unittest.main()
