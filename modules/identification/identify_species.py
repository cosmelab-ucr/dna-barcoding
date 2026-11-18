#!/usr/bin/env python3
"""
Species Identification using BLAST
Queries sequences against NCBI GenBank database
"""

import sys
from pathlib import Path
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML
import signal
import time
import json
from io import StringIO

# Add modules directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent))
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
FALLBACK_MESSAGE = "NCBI BLAST did not answer, so this report uses the saved results in data/blast_saved/."
RANKING_NOTE = "BLAST ranks hits by score, so read every hit, not only the first, before naming a species."


# This program's setting: stop waiting for NCBI after this many seconds and use the saved results
NCBI_WAIT_SECONDS = 300


class NCBINoAnswer(Exception):
    """Not an OSError, so socket connection retries cannot swallow it"""


def _no_answer(signum, frame):
    raise NCBINoAnswer(f"NCBI BLAST did not answer within {NCBI_WAIT_SECONDS} seconds")


def blast_sequence(sequence, seq_id, show_progress=True, xml_file=None, saved_dir=None):
    """BLAST a single sequence against GenBank (or read a saved XML from saved_dir)"""
    start_time = time.time()

    try:
        if saved_dir is not None:
            result_handle = open(Path(saved_dir) / f"{seq_id}.xml")
        else:
            # Run BLAST (this takes time - it's querying NCBI)
            signal.signal(signal.SIGALRM, _no_answer)
            signal.alarm(NCBI_WAIT_SECONDS)
            try:
                result_handle = NCBIWWW.qblast(
                    "blastn", "nt", sequence, hitlist_size=5, megablast=True
                )
            finally:
                signal.alarm(0)
            # Save the XML so the result can be read again without NCBI
            xml_text = result_handle.read()
            Path(xml_file).write_text(xml_text)
            result_handle = StringIO(xml_text)

        # Parse results
        blast_record = NCBIXML.read(result_handle)

        hits = []
        for alignment in blast_record.alignments[:5]:
            for hsp in alignment.hsps:
                hits.append(
                    {
                        "accession": alignment.accession,
                        "definition": alignment.title,
                        "length": alignment.length,
                        "e_value": hsp.expect,
                        "identity": hsp.identities,
                        "alignment_length": hsp.align_length,
                        "percent_identity": round(
                            100 * hsp.identities / hsp.align_length, 2
                        ),
                    }
                )
                break  # Only get first HSP per alignment

        elapsed = time.time() - start_time
        return {
            "sequence_id": seq_id,
            "status": "SUCCESS",
            "top_hit": hits[0] if hits else None,
            "all_hits": hits,
            "elapsed_time": elapsed,
        }

    except Exception as e:
        elapsed = time.time() - start_time
        return {
            "sequence_id": seq_id,
            "status": "ERROR",
            "error": str(e),
            "elapsed_time": elapsed,
        }


def extract_species_name(definition):
    """Extract species name from BLAST definition"""
    # Definition format: "gi|xxx|gb|YYY| Genus species ..."
    parts = definition.split()
    # Find genus and species (usually after accession info)
    for i, part in enumerate(parts):
        if not part.startswith(("gi|", "gb|", "ref|")) and len(part) > 2:
            # Found genus, get genus + species
            if i + 1 < len(parts):
                return f"{parts[i]} {parts[i + 1]}"
            return parts[i]
    return " ".join(parts[1:3])  # Fallback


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
        <div class="progress-badge">Step 5 of 5</div>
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
        seq_id = result["sequence_id"]

        if result["status"] == "ERROR":
            html += f"""
            <div class="collapsible-section">
                <button class="collapsible-toggle">
                    <span class="toggle-icon">▶</span>
                    <strong>{seq_id}</strong>
                    <span class="badge badge-fail">ERROR</span>
                </button>
                <div class="collapsible-content">
                    <div class="info-box info-error">
                        <strong>⚠️ BLAST Error:</strong> {result["error"]}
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
                    <strong>{seq_id}</strong>
                    <span class="badge badge-warning">NO HITS</span>
                </button>
                <div class="collapsible-content">
                    <div class="info-box info-warning">
                        <strong>⚠️ No BLAST hits found</strong>
                        This sequence may be too short or of poor quality.
                    </div>
                </div>
            </div>
"""
            continue

        # Successful identification
        top = result["top_hit"]
        species = extract_species_name(top["definition"])
        common = get_common_name(species)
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
                    <strong>{seq_id}</strong>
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
                                <span class="badge badge-secondary">E-value: {top["e_value"]:.2e}</span>
                                <span class="badge badge-secondary">Accession: {top["accession"]}</span>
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
                                <th>E-value</th>
                            </tr>
                        </thead>
                        <tbody>
"""

        # Add all hits
        for i, hit in enumerate(result["all_hits"], 1):
            hit_species = extract_species_name(hit["definition"])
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
                                <td><code>{hit["accession"]}</code></td>
                                <td><span class="badge {badge_class}">{hit_identity}%</span></td>
                                <td>{hit["e_value"]:.2e}</td>
                            </tr>
"""

        html += """
                        </tbody>
                    </table>
                </div>
            </div>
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


def main():
    """Main identification function"""
    args = sys.argv[1:]
    offline = "--offline" in args
    saved_dir = REPO_ROOT / "data" / "blast_saved"
    if "--saved" in args:
        i = args.index("--saved")
        saved_dir = Path(args[i + 1])
        del args[i : i + 2]
    args = [a for a in args if a != "--offline"]
    if len(args) < 2:
        print(
            "Usage: python3 modules/identification/identify_species.py CONSENSUS_FASTA OUTPUT_DIR [--offline] [--saved DIR]"
        )
        sys.exit(1)

    input_fasta = Path(args[0])
    output_dir = Path(args[1])
    output_dir.mkdir(parents=True, exist_ok=True)

    if not input_fasta.exists():
        print("No consensus sequences found. Run ./run-analysis.sh consensus first.")
        sys.exit(1)

    # Read sequences
    sequences = list(SeqIO.parse(input_fasta, "fasta"))
    total = len(sequences)

    if RICH_AVAILABLE and console:
        console.print("\n[bold cyan]🔬 BLAST Species Identification[/]")
        console.print("[dim]Querying NCBI GenBank database...[/]\n")
        console.print(f"Found [bold]{total}[/] sequence(s) to identify\n")
    else:
        print("\n🔬 BLAST Species Identification")
        print("Querying NCBI GenBank database...\n")
        print(f"Found {total} sequence(s) to identify\n")

    # BLAST each sequence with progress feedback
    results = []
    total_time = 0

    for i, record in enumerate(sequences, 1):
        seq_id = record.id

        # Show progress with Rich if available
        if RICH_AVAILABLE and console:
            console.print(f"[bold cyan]━━━ Sequence {i}/{total}: {seq_id} ━━━[/]")

            # Use spinner while BLASTing
            with console.status(
                f"[bold purple]BLASTing {seq_id}...[/] [dim](this may take 10-30 seconds)[/]",
                spinner="dots",
            ):
                result = blast_sequence(
                    str(record.seq),
                    seq_id,
                    xml_file=output_dir / f"{seq_id}.xml",
                    saved_dir=saved_dir if offline else None,
                )
        else:
            print(f"━━━ Sequence {i}/{total}: {seq_id} ━━━")
            print(f"  BLASTing {seq_id}... (this may take 10-30 seconds)")
            result = blast_sequence(
                str(record.seq),
                seq_id,
                xml_file=output_dir / f"{seq_id}.xml",
                saved_dir=saved_dir if offline else None,
            )

        # No answer from NCBI: say so once and use the saved results from here on
        if result["status"] == "ERROR" and not offline:
            if not saved_dir.is_dir():
                print(
                    "NCBI BLAST did not answer and there are no saved results. Run ./run-analysis.sh blast again later."
                )
                sys.exit(1)
            print(FALLBACK_MESSAGE)
            offline = True
            result = blast_sequence(str(record.seq), seq_id, saved_dir=saved_dir)

        results.append(result)
        elapsed = result.get("elapsed_time", 0)
        total_time += elapsed

        # Show result for this sequence
        if result["status"] == "SUCCESS" and result["top_hit"]:
            top = result["top_hit"]
            species = extract_species_name(top["definition"])
            identity = top["percent_identity"]

            if RICH_AVAILABLE and console:
                badge_color = (
                    "green" if identity >= 97 else "yellow" if identity >= 90 else "red"
                )
                console.print(
                    f"  [bold green]✓[/] Found: [italic]{species}[/] [{badge_color}]{identity}%[/] [dim]({elapsed:.1f}s)[/]"
                )
            else:
                print(f"  ✓ Found: {species} ({identity}%) [{elapsed:.1f}s]")
        elif result["status"] == "ERROR":
            if RICH_AVAILABLE and console:
                console.print(
                    f"  [bold red]✗[/] Error: {result['error']} [dim]({elapsed:.1f}s)[/]"
                )
            else:
                print(f"  ✗ Error: {result['error']} [{elapsed:.1f}s]")
        else:
            if RICH_AVAILABLE and console:
                console.print(
                    f"  [bold yellow]⚠[/] No hits found [dim]({elapsed:.1f}s)[/]"
                )
            else:
                print(f"  ⚠ No hits found [{elapsed:.1f}s]")

        # NCBI asks for no more than one request every 10 seconds:
        # https://blast.ncbi.nlm.nih.gov/doc/blast-help/developerinfo.html
        if i < total and not offline:
            wait_time = 10
            if RICH_AVAILABLE and console:
                console.print(
                    f"  [dim]Waiting {wait_time}s before next query (NCBI rate limit)...[/]\n"
                )
            else:
                print(
                    f"  Waiting {wait_time}s before next query (NCBI rate limit)...\n"
                )
            time.sleep(wait_time)

    # Generate outputs
    if RICH_AVAILABLE and console:
        console.print("\n[bold cyan]━━━ Generating Reports ━━━[/]")
    else:
        print("\n━━━ Generating Reports ━━━")

    # HTML report
    html_file = output_dir / "blast_report.html"
    generate_html_report(results, html_file)
    if offline and any(r["status"] == "ERROR" for r in results):
        print("Some saved results could not be read; see the report.")
        sys.exit(1)
    print_success(f"HTML report: {html_file}")

    # JSON report
    json_file = output_dir / "identification_results.json"
    with open(json_file, "w") as f:
        json.dump(results, f, indent=2)
    print_success(f"JSON report: {json_file}")

    # Summary
    success = sum(1 for r in results if r["status"] == "SUCCESS" and r["top_hit"])
    errors = sum(1 for r in results if r["status"] == "ERROR")

    if RICH_AVAILABLE and console:
        console.print("\n[bold cyan]━━━ Summary ━━━[/]")
        console.print(f"  Total sequences: [bold]{len(results)}[/]")
        console.print(f"  Successfully identified: [bold green]{success}[/]")
        if errors > 0:
            console.print(f"  Errors: [bold red]{errors}[/]")
        console.print(f"  Total BLAST time: [bold]{total_time:.1f}s[/]")
    else:
        print("\n━━━ Summary ━━━")
        print(f"  Total sequences: {len(results)}")
        print(f"  Successfully identified: {success}")
        print(f"  Errors: {errors}")
        print(f"  Total BLAST time: {total_time:.1f}s")

    if success > 0:
        if RICH_AVAILABLE and console:
            console.print("\n[bold cyan]🦟 Species Identified:[/]")
        else:
            print("\n🦟 Species Identified:")

        for result in results:
            if result["status"] == "SUCCESS" and result["top_hit"]:
                top = result["top_hit"]
                species = extract_species_name(top["definition"])
                identity = top["percent_identity"]
                common = get_common_name(species)

                if RICH_AVAILABLE and console:
                    badge_color = (
                        "green"
                        if identity >= 97
                        else "yellow"
                        if identity >= 90
                        else "red"
                    )
                    common_str = f" [dim]({common})[/]" if common else ""
                    console.print(
                        f"  [bold]{result['sequence_id']}[/]: [italic]{species}[/]{common_str} [{badge_color}]{identity}%[/]"
                    )
                else:
                    common_str = f" ({common})" if common else ""
                    print(
                        f"  {result['sequence_id']}: {species}{common_str} ({identity}%)"
                    )


if __name__ == "__main__":
    main()
