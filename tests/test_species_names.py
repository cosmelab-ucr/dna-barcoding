"""Species step: names, identity and coverage read from saved NCBI BLAST answers (no internet).

The answers were fetched with tests/data/fetch_blast_examples.py.
    python3 -m unittest discover -s tests -v
"""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "data"
sys.path.insert(0, str(ROOT / "modules"))
sys.path.insert(0, str(ROOT / "modules" / "identification"))

from identify_species import extract_species_name, generate_html_report, parse_blast_xml  # noqa: E402


class TestNames(unittest.TestCase):
    def test_current_titles(self):
        self.assertEqual(
            extract_species_name(
                "Dasyhelea sp. BIOUG21253-A08 cytochrome oxidase subunit 1 (COI) gene, partial cds; mitochondrial"
            ),
            "Dasyhelea sp.",
        )
        self.assertEqual(
            extract_species_name("Aedes aegypti isolate X cytochrome oxidase subunit I (COI) gene"),
            "Aedes aegypti",
        )

    def test_qualified_names_are_kept(self):
        """Titles from the fall 2026 answers: qualifiers are part of the name as recorded."""
        cases = {
            "Peucetia cf. viridans isolate SPDOM1206-13 cytochrome c oxidase subunit I (COX1) gene, "
            "partial cds; mitochondrial": "Peucetia cf. viridans",
            "Culex pipiens sensu lato isolate M18B007921 cytochrome c oxidase subunit I (COX1) gene, "
            "partial cds; mitochondrial": "Culex pipiens sensu lato",
            "Cloning vector pMosEYFP-exu-Cre, complete sequence": "Cloning vector pMosEYFP-exu-Cre",
            "Culex pipiens genome assembly, organelle: mitochondrion": "Culex pipiens",
            "Culex pipiens pallens isolate gm3 cytochrome c oxidase subunit I (COX1) gene": "Culex pipiens pallens",
            "Hymenoptera sp. voucher RH-198 cytochrome oxidase subunit 1 (COI) gene, partial cds; "
            "mitochondrial": "Hymenoptera sp.",
            "Culex pipiens voucher MD8 cytochrome c oxidase subunit I (COX1) gene, partial cds; "
            "mitochondrial": "Culex pipiens",
        }
        for title, name in cases.items():
            self.assertEqual(extract_species_name(title), name, title)

    def test_old_titles_with_identifiers(self):
        self.assertEqual(
            extract_species_name("gi|123|gb|AB1234.1| Culex pipiens cytochrome oxidase"),
            "Culex pipiens",
        )


class TestSavedAnswers(unittest.TestCase):
    def test_hits(self):
        answer = parse_blast_xml((DATA / "blast_example.xml").read_text())
        self.assertEqual(answer["query_length"], 681)
        hits = answer["hits"]
        self.assertEqual(len(hits), 5)
        top = hits[0]
        self.assertEqual(extract_species_name(top["definition"]), "Dasyhelea sp.")
        self.assertEqual(top["percent_identity"], round(100 * 562 / 620, 2))
        self.assertEqual(top["query_coverage"], round(100 * (641 - 22 + 1) / 681, 1))

    def test_no_hits(self):
        answer = parse_blast_xml((DATA / "blast_no_hits.xml").read_text())
        self.assertEqual(answer["hits"], [])
        self.assertEqual(answer["query_length"], 300)


class TestReport(unittest.TestCase):
    def test_report(self):
        example = parse_blast_xml((DATA / "blast_example.xml").read_text())
        results = [
            {"sequence_id": "CD4", "label": "single read (forward)", "status": "SUCCESS",
             "top_hit": example["hits"][0], "all_hits": example["hits"], "reused": False},
            {"sequence_id": "ZZ1", "label": "merged identity=99.0%", "status": "SUCCESS",
             "top_hit": None, "all_hits": [], "reused": True},
            {"sequence_id": "ZZ2", "label": "merged identity=98.0%", "status": "ERROR",
             "error": "timed out", "reused": False},
        ]
        with tempfile.TemporaryDirectory() as tmp:
            report = Path(tmp) / "blast_report.html"
            generate_html_report(results, report)
            html = report.read_text()
        for text in ("Dasyhelea sp.", "91.0", "single read (forward)", "no match",
                     "no answer from NCBI", "timed out", "coverage", "BLAST_SPACING",
                     "BLAST_ATTEMPTS", "BLAST_RETRY_PAUSE", "BLAST_TIME_LIMIT"):
            self.assertIn(text, html)

    def test_hit_rows_are_escaped(self):
        hit = {"definition": "Genus <b>bad</b> isolate X", "accession": "AB<1>",
               "percent_identity": 99.0, "query_coverage": "100%", "e_value": 0.0}
        results = [{"sequence_id": "S1", "label": "merged identity=99.0%", "status": "SUCCESS",
                    "top_hit": hit, "all_hits": [hit], "reused": False}]
        with tempfile.TemporaryDirectory() as tmp:
            report = Path(tmp) / "blast_report.html"
            generate_html_report(results, report)
            html = report.read_text()
        self.assertNotIn("<b>bad</b>", html)
        self.assertNotIn("AB<1>", html)
        self.assertIn("AB&lt;1&gt;", html)



class TestContact(unittest.TestCase):
    """NCBI asks programs for a tool name and a contact email; the email comes only from NCBI_EMAIL."""

    def contact(self, **extra):
        code = ("import sys; sys.path.insert(0, 'modules'); sys.path.insert(0, 'modules/identification');"
                "import identify_species as s; print(s.NCBIWWW.tool, s.NCBIWWW.email)")
        env = {k: v for k, v in os.environ.items() if k != "NCBI_EMAIL"}
        env.update(extra)
        r = subprocess.run([sys.executable, "-c", code], cwd=ROOT, env=env, capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        return r.stdout.split()

    def test_no_email_unless_set(self):
        self.assertEqual(self.contact(), ["ENTM201L-dna-barcoding", "None"])

    def test_email_from_environment(self):
        self.assertEqual(self.contact(NCBI_EMAIL="someone@example.org"),
                         ["ENTM201L-dna-barcoding", "someone@example.org"])

if __name__ == "__main__":
    unittest.main()
