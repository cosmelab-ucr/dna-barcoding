#!/usr/bin/env python3
"""
Species Identification using BLAST
Queries sequences against NCBI GenBank database
"""

import contextlib
import hashlib
import html as html_lib
import os
import signal
import sys
import tempfile
from pathlib import Path
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML
import time
import json
from io import StringIO

# Add modules directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent))

# The command the student typed (./run-analysis.sh or ./lab10-analysis.sh), for messages
SCRIPT_NAME = os.environ.get("SCRIPT_NAME", "./run-analysis.sh")
try:
    from pipeline_ui import (
        print_success,
        print_error,
        print_info,
        print_warning,
        RICH_AVAILABLE,
    )

    if RICH_AVAILABLE:
        from rich.console import Console

        # force_terminal=True ensures colors work even when piped through tee
        console = Console(force_terminal=True)
    else:
        console = None
except ImportError:
    RICH_AVAILABLE = False
    console = None

    def print_success(msg):
        print(f"✓ {msg}")

    def print_error(msg):
        print(f"✗ {msg}")

    def print_info(msg):
        print(f"ℹ {msg}")

    def print_warning(msg):
        print(f"⚠ {msg}")


REPO_ROOT = Path(__file__).parent.parent.parent
RANKING_NOTE = "BLAST ranks hits by score, so read every hit, not only the first, before naming a species."



# NCBI's own guidelines (https://blast.ncbi.nlm.nih.gov/doc/blast-help/developerinfo.html)
# NCBI guideline: do not contact the server more often than once every 10 seconds.
BLAST_SPACING = 10
# Program choice: one retry covers a brief network or NCBI error without doubling the class's load on NCBI.
BLAST_ATTEMPTS = 2
# Program choice: longer than the NCBI spacing rule, so a brief error has time to clear.
BLAST_RETRY_PAUSE = 30
# Biopython's own warning point (it warns after 600 s but never stops); here the search is stopped (signal.alarm).
BLAST_TIME_LIMIT = 600

# NCBI asks programs for a tool name and a contact email, so it can write before blocking a
# program that overloads the server. The email is read from NCBI_EMAIL (the instructor sets it);
# it is not written in this public repository. Unset: no email is sent.
NCBIWWW.tool = "ENTM201L-dna-barcoding"
NCBIWWW.email = os.environ.get("NCBI_EMAIL") or None

SETTINGS_TEXT = [
    ("BLAST_SPACING", "seconds", "NCBI guideline: no more than one contact with the server every 10 seconds"),
    ("BLAST_ATTEMPTS", "tries", "program choice: one retry covers a brief network or NCBI error without doubling the load on NCBI"),
    ("BLAST_RETRY_PAUSE", "seconds", "program choice: longer than the NCBI spacing rule, so a brief error has time to clear"),
    ("BLAST_TIME_LIMIT", "seconds", "Biopython warns after 600 s but never stops; the search is stopped at this limit"),
]

SEARCH_SETTINGS = {"program": "blastn", "database": "nt", "hitlist_size": 5, "megablast": True}

_last_contact = 0.0


def _sha256(data):
    if isinstance(data, str):
        data = data.encode()
    return hashlib.sha256(data).hexdigest()


def parse_blast_xml(text):
    """Read a saved NCBI BLAST XML answer: query length and the top hits (first HSP of each)."""
    record = NCBIXML.read(StringIO(text))
    query_length = record.query_letters
    hits = []
    for alignment in record.alignments[:5]:
        if not alignment.hsps:
            continue
        hsp = alignment.hsps[0]
        hits.append(
            {
                "accession": alignment.accession,
                "definition": alignment.hit_def or alignment.title,
                "length": alignment.length,
                "e_value": hsp.expect,
                "bit_score": hsp.bits,
                "identity": hsp.identities,
                "alignment_length": hsp.align_length,
                "percent_identity": round(100 * hsp.identities / hsp.align_length, 2),
                "query_start": hsp.query_start,
                "query_end": hsp.query_end,
                "query_coverage": round(
                    100 * (hsp.query_end - hsp.query_start + 1) / query_length, 1
                ),
            }
        )
    return {"query_length": query_length, "hits": hits}


def _wait_for_spacing():
    """Wait until BLAST_SPACING seconds have passed since the last contact with NCBI."""
    last = max(_last_contact, getattr(NCBIWWW.qblast, "previous", 0) or 0)
    while True:
        remaining = last + BLAST_SPACING - time.time()
        if remaining <= 0:
            return
        time.sleep(remaining)


class _TimeLimit(Exception):
    pass


def _one_search(sequence):
    """One BLAST search with spacing, Biopython's wait reset and the time limit. Returns XML text."""
    global _last_contact
    _wait_for_spacing()

    def on_alarm(signum, frame):
        raise _TimeLimit(f"no answer within {BLAST_TIME_LIMIT} seconds")

    old = signal.signal(signal.SIGALRM, on_alarm)
    signal.alarm(int(BLAST_TIME_LIMIT))
    try:
        # Biopython spaces its status checks from qblast.previous (20 s, then 60 s)
        NCBIWWW.qblast.previous = time.time()
        handle = NCBIWWW.qblast("blastn", "nt", sequence, hitlist_size=5, megablast=True)
        return handle.read()
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, old)
        _last_contact = max(time.time(), getattr(NCBIWWW.qblast, "previous", 0) or 0)


def _check_xml(xml_text, sequence):
    """Parse the answer and confirm it is for a query of this length. Returns the parsed answer."""
    answer = parse_blast_xml(xml_text)
    if answer["query_length"] != len(sequence):
        raise ValueError(
            f"answer is for a {answer['query_length']}-base query, the sequence has {len(sequence)}"
        )
    return answer


def _load_saved(seq_id, sequence, output_dir):
    """Return the parsed saved answer if every check passes, else None."""
    xml_file = output_dir / f"{seq_id}.xml"
    json_file = output_dir / f"{seq_id}.json"
    try:
        if not (xml_file.is_file() and json_file.is_file()):
            return None
        meta = json.loads(json_file.read_text())
        xml_bytes = xml_file.read_bytes()
        if meta.get("query_sha256") != _sha256(sequence):
            return None
        if meta.get("settings") != SEARCH_SETTINGS:
            return None
        if meta.get("xml_sha256") != _sha256(xml_bytes):
            return None
        return _check_xml(xml_bytes.decode(), sequence)
    except Exception:
        return None


def _save_answer(seq_id, sequence, xml_text, output_dir):
    """Save in the order that leaves either no .json or a .json that matches its XML."""
    xml_file = output_dir / f"{seq_id}.xml"
    json_file = output_dir / f"{seq_id}.json"
    json_file.unlink(missing_ok=True)
    tmp_xml = output_dir / f"{seq_id}.xml.tmp"
    tmp_xml.write_text(xml_text)
    answer = _check_xml(tmp_xml.read_text(), sequence)
    os.replace(tmp_xml, xml_file)
    meta = {
        "query_sha256": _sha256(sequence),
        "settings": SEARCH_SETTINGS,
        "xml_sha256": _sha256(xml_file.read_bytes()),
    }
    tmp_json = output_dir / f"{seq_id}.json.tmp"
    tmp_json.write_text(json.dumps(meta, indent=2))
    os.replace(tmp_json, json_file)
    return answer


def blast_sequence(sequence, seq_id, output_dir, label=""):
    """Reuse a saved answer or search NCBI (BLAST_ATTEMPTS tries); save each answer before returning."""
    output_dir = Path(output_dir)
    start_time = time.time()
    result = {"sequence_id": seq_id, "label": label}
    answer = _load_saved(seq_id, sequence, output_dir)
    reused = answer is not None
    error = None
    if not reused:
        for attempt in range(1, BLAST_ATTEMPTS + 1):
            try:
                xml_text = _one_search(sequence)
                answer = _save_answer(seq_id, sequence, xml_text, output_dir)
                break
            except Exception as e:
                error = f"{type(e).__name__}: {e}" if not str(e) else str(e)
                answer = None
                if attempt < BLAST_ATTEMPTS:
                    time.sleep(BLAST_RETRY_PAUSE)
    elapsed = time.time() - start_time
    if answer is None:
        result.update({"status": "ERROR", "error": error, "reused": False})
    else:
        hits = answer["hits"]
        result.update(
            {
                "status": "SUCCESS",
                "top_hit": hits[0] if hits else None,
                "all_hits": hits,
                "reused": reused,
            }
        )
    result["elapsed_time"] = elapsed
    return result


# Words that start the description after the organism name in a GenBank title
DESCRIPTION_WORDS = {
    "isolate", "voucher", "strain", "clone", "haplotype", "specimen", "culture", "mitochondrion",
    "mitochondrial", "cytochrome", "COI", "COX1", "gene", "partial", "complete", "genomic",
    "genome", "chromosome", "whole",
}


def extract_species_name(definition):
    """The organism name of a BLAST title, as recorded: the words before the description.

    'Aedes aegypti isolate X ...' -> 'Aedes aegypti'; 'Peucetia cf. viridans isolate ...' ->
    'Peucetia cf. viridans'; 'Culex pipiens sensu lato isolate ...' keeps 'sensu lato'. An
    unnamed species ends at 'sp.' ('Dasyhelea sp. BIOUG21253-A08 ...' -> 'Dasyhelea sp.').
    Old titles start with identifiers ('gi|123|gb|AB1234.1| Culex pipiens ...'); those are skipped.
    """
    words = [w for w in definition.split() if "|" not in w and w not in ("ID:", "UNVERIFIED:")]
    name = []
    for word in words:
        bare = word.rstrip(",;")
        if bare in DESCRIPTION_WORDS or bare.startswith("("):
            break
        name.append(bare)
        if bare == "sp." or word != bare:  # 'sp.' or a comma ends the name
            break
    return " ".join(name)




def get_common_name(species):
    """Get common name for known species"""
    common_names = {
        "Aedes albopictus": "Asian tiger mosquito",
        "Aedes aegypti": "Yellow fever mosquito",
        "Culex pipiens": "Northern house mosquito",
        "Culex quinquefasciatus": "Southern house mosquito",
        "Culex tarsalis": "Western encephalitis mosquito",
        "Anopheles gambiae": "African malaria mosquito",
        "Anopheles stephensi": "Asian malaria mosquito",
        "Culex erraticus": "Swamp mosquito",
    }
    for sci_name, common in common_names.items():
        if sci_name.lower() in species.lower():
            return common
    return ""


def generate_html_report(results, output_file):
    """Generate HTML report with BLAST results using new design system"""
    from datetime import datetime
    from pathlib import Path

    # Calculate summary statistics
    success = sum(1 for r in results if r["status"] == "SUCCESS" and r["top_hit"])
    errors = sum(1 for r in results if r["status"] == "ERROR")

    # Get unique species
    species_found = set()
    for result in results:
        if result["status"] == "SUCCESS" and result["top_hit"]:
            species = extract_species_name(result["top_hit"]["definition"])
            species_found.add(species)

    # Average identity
    identities = [
        r["top_hit"]["percent_identity"]
        for r in results
        if r["status"] == "SUCCESS" and r["top_hit"]
    ]
    avg_identity = sum(identities) / len(identities) if identities else 0

    # Read CSS files and embed them
    project_root = Path(__file__).parent.parent.parent
    base_css = (project_root / "modules/styles/base.css").read_text()
    components_css = (project_root / "modules/styles/components.css").read_text()
    reports_css = (project_root / "modules/styles/reports.css").read_text()

    # Build HTML
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Species Identification Report - DNA Barcoding</title>

    <!-- Embedded CSS for reliable loading -->
    <style>
{base_css}

{components_css}

{reports_css}
    </style>
</head>
<body>
    <!-- Report Header -->
    <header class="report-header">
        <h1>🔬 Species Identification Report</h1>
        <div class="progress-badge">Step 5 of 7</div>
        <div class="report-date">Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</div>
    </header>

    <!-- Summary Dashboard -->
    <section class="summary-dashboard">
        <div class="metric-card metric-success">
            <div class="metric-value">{success}</div>
            <div class="metric-label">Successfully Identified</div>
            <div class="metric-icon">✓</div>
        </div>

        <div class="metric-card metric-primary">
            <div class="metric-value">{len(species_found)}</div>
            <div class="metric-label">Unique Species</div>
            <div class="metric-icon">🦟</div>
        </div>

        <div class="metric-card metric-primary">
            <div class="metric-value">{avg_identity:.1f}%</div>
            <div class="metric-label">Avg. Identity</div>
            <div class="metric-icon">🎯</div>
        </div>

        <div class="metric-card metric-{"fail" if errors > 0 else "success"}">
            <div class="metric-value">{errors}</div>
            <div class="metric-label">Errors</div>
            <div class="metric-icon">{"⚠" if errors > 0 else "✓"}</div>
        </div>
    </section>

    <!-- Main Content -->
    <main class="report-content">
        <div class="content-section">
            <h2>Identification Results</h2>
            <p>BLAST search against NCBI GenBank nucleotide database (nt)</p>

            <div class="info-box info-tip">
                <strong>💡 How to interpret results:</strong>
                <p>{RANKING_NOTE}</p>
            </div>
"""

    # Generate results for each sequence
    for result in results:
        seq_id = html_lib.escape(str(result["sequence_id"]))
        label = html_lib.escape(str(result.get("label", "")))
        saved_note = " (saved answer reused)" if result.get("reused") else ""

        if result["status"] == "ERROR":
            html += f"""
            <div class="collapsible-section">
                <button class="collapsible-toggle">
                    <span class="toggle-icon">▶</span>
                    <strong>{seq_id}</strong> <span>{label}</span>
                    <span class="badge badge-fail">no answer from NCBI</span>
                </button>
                <div class="collapsible-content">
                    <div class="info-box info-error">
                        <strong>⚠️ no answer from NCBI:</strong> {html_lib.escape(str(result.get("error", "")))}
                        <p>Run {SCRIPT_NAME} blast again; only the samples without an answer are sent.</p>
                    </div>
                </div>
            </div>
"""
            continue

        if not result["top_hit"]:
            html += f"""
            <div class="collapsible-section">
                <button class="collapsible-toggle">
                    <span class="toggle-icon">▶</span>
                    <strong>{seq_id}</strong> <span>{label}</span>
                    <span class="badge badge-warning">no match</span>
                </button>
                <div class="collapsible-content">
                    <div class="info-box info-warning">
                        <strong>⚠️ no match: NCBI found no similar sequence.</strong>
                        This sequence may be too short or of poor quality.
                    </div>
                </div>
            </div>
"""
            continue

        # Successful identification
        top = result["top_hit"]
        species = html_lib.escape(extract_species_name(top["definition"]))
        common = html_lib.escape(get_common_name(species))
        identity = top["percent_identity"]

        # Determine badge color
        badge_class = (
            "badge-success"
            if identity >= 97
            else "badge-warning"
            if identity >= 90
            else "badge-fail"
        )

        html += f"""
            <div class="collapsible-section expanded">
                <button class="collapsible-toggle">
                    <span class="toggle-icon">▶</span>
                    <strong>{seq_id}</strong> <span>{label}{saved_note}</span>
                    <span class="badge {badge_class}">{identity}% match</span>
                    <em style="margin-left: auto; color: var(--text-secondary);">{species}</em>
                </button>
                <div class="collapsible-content">
                    <!-- Top Match Summary -->
                    <div class="info-box info-success">
                        <strong>🎯 Top Match:</strong>
                        <div style="margin-top: 0.5rem;">
                            <div style="font-size: 1.1rem; font-weight: 600; font-style: italic;">
                                {species}
                            </div>
                            {f'<div style="color: var(--text-secondary); margin-top: 0.25rem;">{common}</div>' if common else ""}
                            <div style="margin-top: 0.5rem;">
                                <span class="badge {badge_class}">{identity}% identity</span>
                                <span class="badge badge-secondary">query coverage: {top["query_coverage"]}%</span>
                                <span class="badge badge-secondary">E-value: {top["e_value"]:.2e}</span>
                                <span class="badge badge-secondary">Accession: {html_lib.escape(top["accession"])}</span>
                            </div>
                        </div>
                    </div>

                    <!-- All BLAST Hits Table -->
                    <h4 style="margin-top: 1.5rem;">All BLAST Hits (Top 5)</h4>
                    <table class="data-table">
                        <thead>
                            <tr>
                                <th>Rank</th>
                                <th>Species</th>
                                <th>Accession</th>
                                <th>Identity %</th>
                                <th>Query coverage %</th>
                                <th>E-value</th>
                            </tr>
                        </thead>
                        <tbody>
"""

        # Add all hits
        for i, hit in enumerate(result["all_hits"], 1):
            hit_species = html_lib.escape(extract_species_name(hit["definition"]))
            hit_identity = hit["percent_identity"]
            row_class = (
                "row-pass"
                if hit_identity >= 97
                else "row-warning"
                if hit_identity >= 90
                else "row-fail"
            )
            badge_class = (
                "badge-success"
                if hit_identity >= 97
                else "badge-warning"
                if hit_identity >= 90
                else "badge-fail"
            )

            html += f"""
                            <tr class="{row_class}">
                                <td>{i}</td>
                                <td><em>{hit_species}</em></td>
                                <td><code>{html_lib.escape(hit["accession"])}</code></td>
                                <td><span class="badge {badge_class}">{hit_identity}%</span></td>
                                <td>{hit["query_coverage"]}</td>
                                <td>{hit["e_value"]:.2e}</td>
                            </tr>
"""

        html += """
                        </tbody>
                    </table>
                </div>
            </div>
"""

    settings_rows = "".join(
        f"<tr><td><code>{n}</code></td><td>{globals()[n]} {u}</td><td>{html_lib.escape(r)}</td></tr>"
        for n, u, r in SETTINGS_TEXT
    )
    html += f"""
            <h4 style="margin-top: 1.5rem;">Search settings</h4>
            <table class="data-table">
                <thead><tr><th>Setting</th><th>Value</th><th>Reason</th></tr></thead>
                <tbody>{settings_rows}</tbody>
            </table>
"""

    html += """
        </div>
    </main>

    <!-- Footer with Help -->
    <footer class="report-footer">
        <div class="help-section">
            <h3>Understanding Your Results</h3>

            <h4>What is BLAST?</h4>
            <p>BLAST (Basic Local Alignment Search Tool) compares your DNA sequence against millions of sequences in GenBank to find the closest matches.</p>

            <h4>Why do multiple hits have identical % identity?</h4>
            <div class="info-box info-success">
                <strong>✓ This is completely normal!</strong>
                <p style="margin-top: 0.5rem;">You might see several BLAST hits with the exact same % identity (e.g., 99.24%). This happens because:</p>
                <ul style="margin-top: 0.5rem; margin-bottom: 0;">
                    <li><strong>Same species, different database entries:</strong> GenBank contains multiple entries for the same species from different studies, locations, or researchers</li>
                    <li><strong>COI is conserved:</strong> The COI barcode region is highly conserved within species, so individuals have nearly identical sequences</li>
                    <li><strong>Different voucher specimens:</strong> Each entry represents a different specimen (e.g., RMNH.INS.1271356, Cx_pip_2) but from the same species</li>
                    <li><strong>Multiple accessions:</strong> The same organism's genome may be submitted multiple times with different accession numbers</li>
                </ul>
                <p style="margin-top: 0.5rem; margin-bottom: 0;"><strong>What to do:</strong> Look at the species names - if they're the same across the top hits, you have a confident identification! The multiple entries actually increase your confidence that the match is correct.</p>
            </div>

            <h4>What if my top match isn't a mosquito?</h4>
            <p>This could indicate:</p>
            <ul>
                <li>Contamination in your sample</li>
                <li>Poor sequence quality leading to incorrect matches</li>
                <li>A novel or undescribed species</li>
            </ul>
            <p>Review your chromatograms and quality scores if results seem unexpected.</p>
        </div>
    </footer>

    <!-- JavaScript for collapsible sections -->
    <script>
        document.querySelectorAll('.collapsible-toggle').forEach(button => {
            button.addEventListener('click', () => {
                const section = button.parentElement;
                section.classList.toggle('expanded');
            });
        });
    </script>
</body>
</html>
"""

    with open(output_file, "w") as f:
        f.write(html)


def _say(rich_text, plain_text):
    if RICH_AVAILABLE and console:
        console.print(rich_text)
    else:
        print(plain_text)


def run_blast_step(input_fasta, output_dir):
    """Identify every consensus sequence. Returns 0 when all have an answer, 1 otherwise."""
    input_fasta = Path(input_fasta)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    with open(input_fasta) as handle:
        sequences = list(SeqIO.parse(handle, "fasta"))
    total = len(sequences)

    _say("\n[bold cyan]🔬 BLAST Species Identification[/]", "\n🔬 BLAST Species Identification")
    _say(f"Found [bold]{total}[/] sequence(s) to identify\n", f"Found {total} sequence(s) to identify\n")

    results = []
    for i, record in enumerate(sequences, 1):
        seq_id = record.id
        label = record.description[len(seq_id):].strip()
        _say(
            f"[bold cyan]━━━ Sequence {i}/{total}: {seq_id} ━━━[/]",
            f"━━━ Sequence {i}/{total}: {seq_id} ━━━",
        )
        # Spinner while NCBI works, as in Lab 9, so students can see the search is running
        if RICH_AVAILABLE and console:
            waiting = console.status(
                f"[bold purple]BLASTing {seq_id}...[/] [dim](this can take a minute or more)[/]",
                spinner="dots",
            )
        else:
            print(f"  BLASTing {seq_id}... (this can take a minute or more)", flush=True)
            waiting = contextlib.nullcontext()
        with waiting:
            result = blast_sequence(str(record.seq), seq_id, output_dir, label)
        results.append(result)
        elapsed = result.get("elapsed_time", 0)
        if result["status"] == "ERROR":
            _say(
                f"  [bold red]✗[/] no answer from NCBI: {result['error']} [dim]({elapsed:.1f}s)[/]",
                f"  ✗ no answer from NCBI: {result['error']} [{elapsed:.1f}s]",
            )
        elif result["top_hit"]:
            top = result["top_hit"]
            species = extract_species_name(top["definition"])
            note = " (saved answer)" if result["reused"] else ""
            _say(
                f"  [bold green]✓[/] Found: [italic]{species}[/] {top['percent_identity']}% identity, "
                f"{top['query_coverage']}% coverage{note}",
                f"  ✓ Found: {species} ({top['percent_identity']}% identity, "
                f"{top['query_coverage']}% coverage){note}",
            )
        else:
            _say("  [bold yellow]⚠[/] no match", "  ⚠ no match")

    with open(output_dir / "blast_results.json", "w") as f:
        json.dump(results, f, indent=2)
    html_file = output_dir / "blast_report.html"
    generate_html_report(results, html_file)
    print_success(f"HTML report: {html_file}")
    print_success(f"JSON results: {output_dir / 'blast_results.json'}")

    failed = [r["sequence_id"] for r in results if r["status"] == "ERROR"]
    if failed:
        print_error(f"{len(failed)} sample(s) have no answer: {', '.join(failed)}")
        print_error(f"NCBI BLAST did not answer. Run {SCRIPT_NAME} blast again.")
        return 1
    return 0


def main():
    """Command line: identify_species.py CONSENSUS_FASTA OUTPUT_DIR"""
    args = sys.argv[1:]
    if len(args) < 2:
        print(
            "Usage: python3 modules/identification/identify_species.py CONSENSUS_FASTA OUTPUT_DIR"
        )
        sys.exit(1)

    input_fasta = Path(args[0])
    if not input_fasta.exists():
        print(f"No consensus sequences found. Run {SCRIPT_NAME} consensus first.")
        sys.exit(1)
    sys.exit(run_blast_step(input_fasta, Path(args[1])))


if __name__ == "__main__":
    main()
