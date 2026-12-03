"""Species step resumes: each answer is saved as it arrives, and a re-run searches only the samples
without a saved answer (spec FR-023). NCBI is replaced by a stub, so no internet is used.
    python3 -m unittest discover -s tests -v
"""

import io
import json
import random
import sys
import tempfile
import time
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "data"
sys.path.insert(0, str(ROOT / "modules"))
sys.path.insert(0, str(ROOT / "modules" / "identification"))

import identify_species  # noqa: E402

random.seed(11)
EXAMPLE = (DATA / "blast_example.xml").read_text()   # answer to a 681-base query
NO_HITS = (DATA / "blast_no_hits.xml").read_text()   # answer to a 300-base query
S1 = "".join(random.choice("ACGT") for _ in range(681))
S2 = "".join(random.choice("ACGT") for _ in range(300))
S3 = "".join(random.choice("ACGT") for _ in range(681))


class Stub:
    """Stands in for NCBIWWW.qblast: answers by sequence, or fails for sequences in `fail`."""

    def __init__(self, out_dir, fail=()):
        self.out_dir = out_dir
        self.fail = set(fail)
        self.calls = []
        self.times = []
        self.previous_at_call = []
        self.saved_before_call = []
        self.previous = 0

    def __call__(self, program, database, sequence, **kwargs):
        self.calls.append(sequence)
        self.times.append(time.time())
        self.previous_at_call.append(self.previous)
        self.saved_before_call.append(sorted(p.name for p in self.out_dir.glob("*.json")))
        if sequence in self.fail:
            raise ValueError("Error message from NCBI: CPU usage limit was exceeded")
        return io.StringIO(EXAMPLE if len(sequence) == 681 else NO_HITS)


class TestResume(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        base = Path(self.tmp.name)
        self.fasta = base / "consensus_sequences.fasta"
        self.write_fasta(S1, S2, S3)
        self.out = base / "blast"
        self.saved = (identify_species.NCBIWWW.qblast, identify_species.BLAST_SPACING,
                      identify_species.BLAST_RETRY_PAUSE)
        identify_species.BLAST_SPACING = 0.2
        identify_species.BLAST_RETRY_PAUSE = 0

    def tearDown(self):
        (identify_species.NCBIWWW.qblast, identify_species.BLAST_SPACING,
         identify_species.BLAST_RETRY_PAUSE) = self.saved
        self.tmp.cleanup()

    def write_fasta(self, s1, s2, s3):
        self.fasta.write_text(
            f">S1 merged identity=99.0%\n{s1}\n>S2 single read (forward)\n{s2}\n>S3 single read (reverse)\n{s3}\n"
        )

    def run_step(self, stub):
        identify_species.NCBIWWW.qblast = stub
        return identify_species.run_blast_step(self.fasta, self.out)

    def test_one_failure_does_not_stop_the_others(self):
        stub = Stub(self.out, fail={S3})
        code = self.run_step(stub)
        self.assertEqual(code, 1)
        results = {r["sequence_id"]: r for r in json.loads((self.out / "blast_results.json").read_text())}
        self.assertEqual(results["S1"]["status"], "SUCCESS")
        self.assertEqual(results["S2"]["status"], "SUCCESS")
        self.assertIsNone(results["S2"]["top_hit"])
        self.assertEqual(results["S3"]["status"], "ERROR")
        self.assertEqual(stub.calls.count(S3), identify_species.BLAST_ATTEMPTS)
        html = (self.out / "blast_report.html").read_text()
        self.assertIn("no answer from NCBI", html)
        self.assertIn("S3", html)
        self.assertTrue((self.out / "S1.xml").is_file() and (self.out / "S1.json").is_file())
        self.assertFalse((self.out / "S3.json").exists())

    def test_each_answer_is_saved_before_the_next_search(self):
        stub = Stub(self.out)
        self.assertEqual(self.run_step(stub), 0)
        self.assertEqual(stub.saved_before_call, [[], ["S1.json"], ["S1.json", "S2.json"]])

    def test_rerun_searches_only_samples_without_an_answer(self):
        self.run_step(Stub(self.out, fail={S3}))
        stub = Stub(self.out)
        self.assertEqual(self.run_step(stub), 0)
        self.assertEqual(stub.calls, [S3])           # S2's saved "no match" is not sent again
        results = {r["sequence_id"]: r for r in json.loads((self.out / "blast_results.json").read_text())}
        self.assertTrue(results["S1"]["reused"])
        self.assertTrue(results["S2"]["reused"])
        self.assertFalse(results["S3"]["reused"])

    def test_changed_sequence_is_searched_again(self):
        self.run_step(Stub(self.out))
        new_s1 = S1[:-1] + ("A" if S1[-1] != "A" else "C")
        self.write_fasta(new_s1, S2, S3)
        stub = Stub(self.out)
        self.run_step(stub)
        self.assertEqual(stub.calls, [new_s1])

    def test_damaged_answers_are_searched_again(self):
        self.run_step(Stub(self.out))
        xml = self.out / "S1.xml"
        xml.write_text(xml.read_text()[:500])            # cut short
        other = self.out / "S2.xml"
        other.write_text(other.read_text().replace("<Iteration_iter-num>1", "<Iteration_iter-num>01"))
        stub = Stub(self.out)
        self.run_step(stub)
        self.assertEqual(sorted(stub.calls), sorted([S1, S2]))

    def test_spacing_and_biopython_wait(self):
        stub = Stub(self.out)
        self.run_step(stub)
        gaps = [b - a for a, b in zip(stub.times, stub.times[1:])]
        self.assertTrue(all(g >= identify_species.BLAST_SPACING for g in gaps), gaps)
        for at_call, called in zip(stub.previous_at_call, stub.times):
            self.assertAlmostEqual(at_call, called, delta=0.5)


if __name__ == "__main__":
    unittest.main()
