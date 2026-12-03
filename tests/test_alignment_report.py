"""Alignment report: every sequence is shown, and each sample says how its sequence was made.

Run in the Codespace from the repository root:
    python3 -m unittest discover -s tests -v
"""

import random
import re
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "modules"))
sys.path.insert(0, str(ROOT / "modules" / "alignment"))

from align_sequences import generate_alignment_stats, generate_html_report  # noqa: E402

random.seed(3)


class TestAlignmentReport(unittest.TestCase):
    def test_all_sequences_and_labels(self):
        with tempfile.TemporaryDirectory() as tmp:
            aligned = Path(tmp) / "aligned_sequences.fasta"
            lines = []
            for i in range(1, 26):
                desc = {1: " merged identity=99.5%", 25: " single read (reverse)"}.get(i, "")
                seq = "".join(random.choice("ACGT-") for _ in range(120))
                lines.append(f">SEQ{i:02d}{desc}\n{seq}\n")
            aligned.write_text("".join(lines))
            report = Path(tmp) / "alignment_report.html"
            generate_html_report(generate_alignment_stats(aligned), aligned, report)
            html = report.read_text()
            self.assertIn("SEQ25", html)
            self.assertIn("single read (reverse)", html)
            self.assertIn("merged", html)
            self.assertNotIn("first 20 of", html)
            # every sequence has a row in every block of the alignment picture in the report
            blocks = html.split('<div class="alignment-chunk">')[1:]
            self.assertEqual(len(blocks), 2)  # 120 columns in blocks of 100
            for block in blocks:
                ids = re.findall(r'<span class="seq-id">([^<]+)</span>', block)
                self.assertEqual(ids, [f"SEQ{i:02d}" for i in range(1, 26)])

    def test_labels_are_escaped(self):
        with tempfile.TemporaryDirectory() as tmp:
            aligned = Path(tmp) / "aligned_sequences.fasta"
            aligned.write_text(">S1 single read (forward)<b>x</b>\nACGT\n>S2\nACGA\n")
            report = Path(tmp) / "alignment_report.html"
            generate_html_report(generate_alignment_stats(aligned), aligned, report)
            html = report.read_text()
            self.assertNotIn("<b>x</b>", html)
            self.assertIn("&lt;b&gt;x&lt;/b&gt;", html)


if __name__ == "__main__":
    unittest.main()
