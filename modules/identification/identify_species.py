#!/usr/bin/env python3
"""
Species Identification using BLAST (Step 5 of 5)
Queries consensus sequences against NCBI GenBank, or reads saved results.
"""

import html as html_lib
import sys
import time
from datetime import datetime
from pathlib import Path

from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

# Add modules directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent))
try:
    from pipeline_ui import (  # noqa: E402
        RICH_AVAILABLE,
        print_error,
        print_success,
    )

    if RICH_AVAILABLE:
        from rich.console import Console  # noqa: E402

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


REPO_ROOT = Path(__file__).parent.parent.parent
DEFAULT_SAVED_DIR = REPO_ROOT / "data" / "blast_saved"

# NCBI asks for no more than one request every 10 seconds:
# https://blast.ncbi.nlm.nih.gov/doc/blast-help/developerinfo.html
NCBI_PAUSE_SECONDS = 10

FALLBACK_MESSAGE = "NCBI BLAST did not answer, so this report uses the saved results in data/blast_saved/."
RANKING_NOTE = (
    "BLAST ranks hits by score, so read every hit, not only the first, "
    "before naming a species."
)


def parse_blast_xml(xml_path):
    """Parse a saved BLAST XML file into a list of up to 5 hits (BLAST's own order)."""
    with open(xml_path) as handle:
        blast_record = NCBIXML.read(handle)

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
    return hits


def blast_online(sequence, seq_id, xml_path):
    """BLAST a single sequence against GenBank and save the XML. Raises on no answer."""
    # Run BLAST (this takes time - it's querying NCBI)
    result_handle = NCBIWWW.qblast(
        "blastn",
        "nt",
        sequence,
        hitlist_size=5,
        megablast=True,
    )
    xml_text = result_handle.read()
    if not xml_text or not xml_text.strip():
        raise RuntimeError("empty result from NCBI")
    Path(xml_path).write_text(xml_text)
    return parse_blast_xml(xml_path)


def read_saved(seq_id, saved_dir):
    """Read a saved BLAST XML for one sample."""
    xml_path = Path(saved_dir) / f"{seq_id}.xml"
    if not xml_path.exists():
        return {"sequence_id": seq_id, "status": "NO_SAVED", "hits": []}
    try:
        hits = parse_blast_xml(xml_path)
    except Exception as e:
        return {"sequence_id": seq_id, "status": "ERROR", "error": str(e), "hits": []}
    return {"sequence_id": seq_id, "status": "SUCCESS", "hits": hits}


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


def generate_html_report(results, output_file, source_label):
    """Generate HTML report with BLAST results using new design system"""
    esc = html_lib.escape

    with_hits = [r for r in results if r["status"] == "SUCCESS" and r["hits"]]
    no_result = sum(1 for r in results if r["status"] in ("NO_SAVED", "ERROR"))

    # Unique species among all listed hits
    species_found = set()
    for result in with_hits:
        for hit in result["hits"]:
            species_found.add(extract_species_name(hit["definition"]))

    # Average identity of the rank 1 hits
    identities = [r["hits"][0]["percent_identity"] for r in with_hits]
    avg_identity = sum(identities) / len(identities) if identities else 0

    # Read CSS files and embed them
    base_css = (REPO_ROOT / "modules/styles/base.css").read_text()
    components_css = (REPO_ROOT / "modules/styles/components.css").read_text()
    reports_css = (REPO_ROOT / "modules/styles/reports.css").read_text()

    # Build HTML
    page = f"""<!DOCTYPE html>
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
            <div class="metric-value">{len(with_hits)}</div>
            <div class="metric-label">Samples With Hits</div>
            <div class="metric-icon">✓</div>
        </div>

        <div class="metric-card metric-primary">
            <div class="metric-value">{len(species_found)}</div>
            <div class="metric-label">Species Among Listed Hits</div>
            <div class="metric-icon">🦟</div>
        </div>

        <div class="metric-card metric-primary">
            <div class="metric-value">{avg_identity:.1f}%</div>
            <div class="metric-label">Avg. Identity of Rank 1 Hits</div>
            <div class="metric-icon">🎯</div>
        </div>

        <div class="metric-card metric-{"fail" if no_result > 0 else "success"}">
            <div class="metric-value">{no_result}</div>
            <div class="metric-label">No Result</div>
            <div class="metric-icon">{"⚠" if no_result > 0 else "✓"}</div>
        </div>
    </section>

    <!-- Main Content -->
    <main class="report-content">
        <div class="content-section">
            <h2>Identification Results</h2>
            <p>BLAST search against NCBI GenBank nucleotide database (nt). Source: {esc(source_label)}.</p>

            <div class="info-box info-tip">
                <strong>💡 How to read results:</strong>
                <p style="margin-top: 0.5rem; margin-bottom: 0;">{RANKING_NOTE}</p>
            </div>
"""

    # Generate results for each sequence
    for result in results:
        seq_id = esc(result["sequence_id"])

        if result["status"] == "NO_SAVED":
            page += f"""
            <div class="collapsible-section">
                <button class="collapsible-toggle">
                    <span class="toggle-icon">▶</span>
                    <strong>{seq_id}</strong>
                    <span class="badge badge-secondary">no saved result</span>
                </button>
                <div class="collapsible-content">
                    <div class="info-box info-warning">
                        <strong>⚠️ No saved result</strong>
                        There is no saved BLAST file for this sample.
                    </div>
                </div>
            </div>
"""
            continue

        if result["status"] == "ERROR":
            page += f"""
            <div class="collapsible-section">
                <button class="collapsible-toggle">
                    <span class="toggle-icon">▶</span>
                    <strong>{seq_id}</strong>
                    <span class="badge badge-secondary">ERROR</span>
                </button>
                <div class="collapsible-content">
                    <div class="info-box info-error">
                        <strong>⚠️ BLAST Error:</strong> {esc(str(result["error"]))}
                    </div>
                </div>
            </div>
"""
            continue

        if not result["hits"]:
            page += f"""
            <div class="collapsible-section">
                <button class="collapsible-toggle">
                    <span class="toggle-icon">▶</span>
                    <strong>{seq_id}</strong>
                    <span class="badge badge-secondary">NO HITS</span>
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

        page += f"""
            <div class="collapsible-section expanded">
                <button class="collapsible-toggle">
                    <span class="toggle-icon">▶</span>
                    <strong>{seq_id}</strong>
                </button>
                <div class="collapsible-content">
                    <h4 style="margin-top: 1rem;">Top 5 BLAST Hits, in BLAST's own order</h4>
                    <table class="data-table">
                        <thead>
                            <tr>
                                <th>Rank</th>
                                <th>Species</th>
                                <th>Accession</th>
                                <th>Identity %</th>
                                <th>Alignment length</th>
                                <th>E-value</th>
                            </tr>
                        </thead>
                        <tbody>
"""

        for i, hit in enumerate(result["hits"], 1):
            hit_species = esc(extract_species_name(hit["definition"]))
            page += f"""
                            <tr>
                                <td>{i}</td>
                                <td><em>{hit_species}</em></td>
                                <td><code>{esc(hit["accession"])}</code></td>
                                <td><span class="badge badge-secondary">{hit["percent_identity"]}%</span></td>
                                <td>{hit["alignment_length"]}</td>
                                <td>{hit["e_value"]:.2e}</td>
                            </tr>
"""

        page += f"""
                        </tbody>
                    </table>
                    <p style="margin-top: 0.75rem;">{RANKING_NOTE}</p>
                </div>
            </div>
"""

    page += """
        </div>
    </main>

    <!-- Footer with Help -->
    <footer class="report-footer">
        <div class="help-section">
            <h3>Understanding Your Results</h3>

            <h4>What is BLAST?</h4>
            <p>BLAST (Basic Local Alignment Search Tool) compares your DNA sequence against millions of sequences in GenBank to find the closest matches.</p>

            <h4>What does % identity mean?</h4>
            <p>Percent identity is the number of identical bases in the aligned region divided by the length of that aligned region. It is computed from the BLAST file for each hit.</p>

            <h4>Why do multiple hits have identical % identity?</h4>
            <div class="info-box info-success">
                <p style="margin-bottom: 0;">Several hits can have the same % identity because GenBank holds many entries for the same species from different studies, specimens and accessions. Look at the species names across all the hits before you name a species.</p>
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
        f.write(page)


def say(rich_text, plain_text=None):
    """Print with Rich if available, plain otherwise."""
    if RICH_AVAILABLE and console:
        console.print(rich_text)
    else:
        print(plain_text if plain_text is not None else rich_text)


def show_result(result, elapsed=None):
    """Print the one-line terminal result for a sample."""
    timing = f" ({elapsed:.1f}s)" if elapsed is not None else ""
    if result["status"] == "SUCCESS" and result["hits"]:
        top = result["hits"][0]
        species = extract_species_name(top["definition"])
        identity = top["percent_identity"]
        say(
            f"  [bold green]✓[/] Rank 1 hit: [italic]{species}[/] [cyan]{identity}%[/] [dim]{timing}[/]",
            f"  ✓ Rank 1 hit: {species} ({identity}%){timing}",
        )
    elif result["status"] == "NO_SAVED":
        say("  [bold yellow]⚠[/] no saved result", "  ⚠ no saved result")
    elif result["status"] == "ERROR":
        say(
            f"  [bold red]✗[/] Error: {result['error']}",
            f"  ✗ Error: {result['error']}",
        )
    else:
        say("  [bold yellow]⚠[/] No hits found", "  ⚠ No hits found")


def parse_args(argv):
    """Minimal parser: CONSENSUS_FASTA OUTPUT_DIR [--offline] [--saved DIR]"""
    offline = False
    saved_dir = DEFAULT_SAVED_DIR
    positional = []
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg == "--offline":
            offline = True
        elif arg == "--saved":
            i += 1
            if i >= len(argv):
                print("--saved needs a folder name.")
                sys.exit(1)
            saved_dir = Path(argv[i])
        else:
            positional.append(arg)
        i += 1
    if len(positional) != 2:
        print(
            "Usage: python3 modules/identification/identify_species.py "
            "CONSENSUS_FASTA OUTPUT_DIR [--offline] [--saved DIR]"
        )
        sys.exit(1)
    return Path(positional[0]), Path(positional[1]), offline, saved_dir


def main():
    """Main identification function"""
    input_fasta, output_dir, offline, saved_dir = parse_args(sys.argv[1:])

    if not input_fasta.exists():
        print("No consensus sequences found. Run ./run-analysis.sh consensus first.")
        sys.exit(1)

    output_dir.mkdir(parents=True, exist_ok=True)

    # Read sequences
    sequences = list(SeqIO.parse(input_fasta, "fasta"))
    total = len(sequences)

    say(
        "\n[bold cyan]🔬 BLAST Species Identification[/]",
        "\n🔬 BLAST Species Identification",
    )
    if offline:
        say(
            f"[dim]Reading saved results from {saved_dir}[/]\n",
            f"Reading saved results from {saved_dir}\n",
        )
    else:
        say(
            "[dim]Querying NCBI GenBank database...[/]\n",
            "Querying NCBI GenBank database...\n",
        )
    say(
        f"Found [bold]{total}[/] sequence(s) to identify\n",
        f"Found {total} sequence(s) to identify\n",
    )

    results = []
    total_time = 0

    if not offline:
        for i, record in enumerate(sequences, 1):
            seq_id = record.id
            say(
                f"[bold cyan]━━━ Sequence {i}/{total}: {seq_id} ━━━[/]",
                f"━━━ Sequence {i}/{total}: {seq_id} ━━━",
            )
            start_time = time.time()
            xml_path = output_dir / f"{seq_id}.xml"
            try:
                if RICH_AVAILABLE and console:
                    with console.status(
                        f"[bold purple]BLASTing {seq_id}...[/]", spinner="dots"
                    ):
                        hits = blast_online(str(record.seq), seq_id, xml_path)
                else:
                    print(f"  BLASTing {seq_id}...")
                    hits = blast_online(str(record.seq), seq_id, xml_path)
            except Exception:
                print(FALLBACK_MESSAGE)
                offline = True
                break

            elapsed = time.time() - start_time
            total_time += elapsed
            result = {"sequence_id": seq_id, "status": "SUCCESS", "hits": hits}
            results.append(result)
            show_result(result, elapsed)

            # NCBI asks for one request every 10 seconds at most (see NCBI_PAUSE_SECONDS)
            if i < total:
                say(
                    f"  [dim]Waiting {NCBI_PAUSE_SECONDS}s before next query (NCBI asks for this)...[/]\n",
                    f"  Waiting {NCBI_PAUSE_SECONDS}s before next query (NCBI asks for this)...\n",
                )
                time.sleep(NCBI_PAUSE_SECONDS)

    if offline:
        results = []
        for i, record in enumerate(sequences, 1):
            say(
                f"[bold cyan]━━━ Sequence {i}/{total}: {record.id} ━━━[/]",
                f"━━━ Sequence {i}/{total}: {record.id} ━━━",
            )
            result = read_saved(record.id, saved_dir)
            results.append(result)
            show_result(result)
        source_label = "saved results in data/blast_saved/"
    else:
        source_label = "live NCBI BLAST search, XML saved in results/blast/"

    # Generate outputs
    say("\n[bold cyan]━━━ Generating Report ━━━[/]", "\n━━━ Generating Report ━━━")

    html_file = output_dir / "blast_report.html"
    generate_html_report(results, html_file, source_label)
    print_success(f"HTML report: {html_file}")

    # Summary
    with_hits = [r for r in results if r["status"] == "SUCCESS" and r["hits"]]
    missing = sum(1 for r in results if r["status"] in ("NO_SAVED", "ERROR"))

    say("\n[bold cyan]━━━ Summary ━━━[/]", "\n━━━ Summary ━━━")
    say(
        f"  Total sequences: [bold]{len(results)}[/]",
        f"  Total sequences: {len(results)}",
    )
    say(
        f"  Samples with hits: [bold]{len(with_hits)}[/]",
        f"  Samples with hits: {len(with_hits)}",
    )
    if missing > 0:
        say(f"  No result: [bold red]{missing}[/]", f"  No result: {missing}")
    if not offline:
        say(
            f"  Total BLAST time: [bold]{total_time:.1f}s[/]",
            f"  Total BLAST time: {total_time:.1f}s",
        )

    if with_hits:
        say(
            "\n[bold cyan]🦟 Rank 1 hit for each sample:[/]",
            "\n🦟 Rank 1 hit for each sample:",
        )
        for result in with_hits:
            top = result["hits"][0]
            species = extract_species_name(top["definition"])
            identity = top["percent_identity"]
            common = get_common_name(species)
            common_str = f" ({common})" if common else ""
            say(
                f"  [bold]{result['sequence_id']}[/]: [italic]{species}[/]{common_str} [cyan]{identity}%[/]",
                f"  {result['sequence_id']}: {species}{common_str} ({identity}%)",
            )
        say(f"\n{RANKING_NOTE}")


if __name__ == "__main__":
    main()
