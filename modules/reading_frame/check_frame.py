#!/usr/bin/env python3
"""
Reading frame check for passing Sanger reads (step 2 of 7).

Usage: python3 modules/reading_frame/check_frame.py INPUT_FASTA OUTPUT_DIR

Each read is translated in three forward frames with NCBI genetic code table 5
(invertebrate mitochondrial). A COI read should have one frame with no stop codon.
Reverse reads are reverse complemented first so every read runs on the same strand.
"""

import html
import json
import sys
from datetime import datetime
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).parent.parent))
from rich_utils import (  # noqa: E402
    SCRIPT_NAME,
    print_complete,
    print_error,
    print_header,
    print_info,
    print_step,
    print_success,
)

TABLE = 5
CODONS_PER_LINE = 20  # layout setting for the report only


def is_reverse(read_id):
    """A read is reverse when the part before the first underscore ends in R."""
    return read_id.split("_")[0].endswith("R")


def translate_frame(seq, frame):
    """Translate one forward frame (1, 2 or 3), dropping the trailing partial codon."""
    sub = seq[frame - 1 :]
    sub = sub[: len(sub) - (len(sub) % 3)]
    return str(Seq(sub).translate(table=TABLE))


def analyze_read(record):
    seq = record.seq.upper()
    reverse = is_reverse(record.id)
    if reverse:
        seq = seq.reverse_complement()
    seq = str(seq)
    stops = {}
    proteins = {}
    for frame in (1, 2, 3):
        protein = translate_frame(seq, frame)
        proteins[frame] = protein
        stops[str(frame)] = [i + 1 for i, aa in enumerate(protein) if aa == "*"]
    open_frames = [f for f in (1, 2, 3) if not stops[str(f)]]
    best = open_frames[0] if open_frames else None
    result = {
        "read": record.id,
        "strand": "reverse complemented" if reverse else "forward",
        "best_frame": best,
        "open_frames": open_frames,
        "stops": stops,
        "flagged": best is None,
    }
    return result, seq, proteins


def codon_blocks(seq, frame, protein):
    """HTML for codons in groups of three bases with the amino acid under each."""
    start = frame - 1
    cells = []
    for i, aa in enumerate(protein):
        codon = seq[start + 3 * i : start + 3 * i + 3]
        cls = "codon stop" if aa == "*" else "codon"
        cells.append(
            f'<span class="{cls}"><span class="bases">{html.escape(codon)}</span>'
            f'<span class="aa">{html.escape(aa)}</span></span>'
        )
    lines = []
    for i in range(0, len(cells), CODONS_PER_LINE):
        lines.append(
            f'<div class="codon-line"><span class="codon-num">{i + 1}</span>'
            + "".join(cells[i : i + CODONS_PER_LINE])
            + "</div>"
        )
    return "\n".join(lines)


def generate_html_report(results, details, output_file):
    project_root = Path(__file__).parent.parent.parent
    base_css = (project_root / "modules/styles/base.css").read_text()
    components_css = (project_root / "modules/styles/components.css").read_text()
    reports_css = (project_root / "modules/styles/reports.css").read_text()

    total = len(results)
    flagged = sum(1 for r in results if r["flagged"])
    ok = total - flagged

    rows = []
    for r in results:
        stops = r["stops"]
        stop_cells = "".join(f"<td>{len(stops[str(f)])}</td>" for f in (1, 2, 3))
        if r["flagged"]:
            best = "none"
            badge = '<span class="badge badge-fail">FLAGGED</span>'
        else:
            best = ", ".join(str(f) for f in r["open_frames"])
            badge = '<span class="badge badge-success">OK</span>'
        rows.append(
            f"<tr><td>{html.escape(r['read'])}</td><td>{r['strand']}</td>"
            f"<td>{best}</td>{stop_cells}<td>{badge}</td></tr>"
        )

    sections = []
    for r in results:
        seq, proteins = details[r["read"]]
        frame = r["best_frame"] or 1
        if r["flagged"]:
            note = (
                f"Every frame has a stop codon. Frame {frame} is shown. "
                "This read may hold a read error or come from a NUMT "
                "(a nuclear copy of the mitochondrial gene)."
            )
        else:
            note = f"Frame {frame} has no stop codon."
            if len(r["open_frames"]) > 1:
                others = " and ".join(str(f) for f in r["open_frames"])
                note = f"Frames {others} have no stop codon. Frame {frame} is shown."
        sections.append(
            f"""<div class="content-section">
            <h3>{html.escape(r["read"])}</h3>
            <p>{note}</p>
            <div class="codon-view">
{codon_blocks(seq, frame, proteins[frame])}
            </div>
        </div>"""
        )

    page = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Reading Frame Report - DNA Barcoding</title>
    <style>
{base_css}

{components_css}

{reports_css}

.codon-view {{ font-family: 'Courier New', Courier, monospace; overflow-x: auto; }}
.codon-line {{ white-space: nowrap; margin-bottom: 0.6rem; }}
.codon-num {{ display: inline-block; width: 3.5em; color: #888; text-align: right; margin-right: 0.8em; }}
.codon {{ display: inline-block; text-align: center; margin-right: 0.5em; }}
.codon .bases {{ display: block; }}
.codon .aa {{ display: block; font-weight: bold; }}
.codon.stop .bases, .codon.stop .aa {{ color: #d00; font-weight: bold; }}
    </style>
</head>
<body>
    <header class="report-header">
        <h1>Reading Frame Report</h1>
        <div class="progress-badge">Step 2 of 7</div>
        <div class="report-date">Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</div>
    </header>

    <section class="summary-dashboard">
        <div class="metric-card metric-primary">
            <div class="metric-value">{total}</div>
            <div class="metric-label">Reads checked</div>
        </div>
        <div class="metric-card metric-success">
            <div class="metric-value">{ok}</div>
            <div class="metric-label">With an open frame</div>
        </div>
        <div class="metric-card metric-{"fail" if flagged else "success"}">
            <div class="metric-value">{flagged}</div>
            <div class="metric-label">Flagged</div>
        </div>
    </section>

    <main class="report-content">
        <div class="content-section">
            <h2>Reading Frames and Stop Codons</h2>
            <p>DNA is read in groups of three bases called codons. A read can start in
            the middle of a codon, so it is translated in three forward frames: frame 1
            starts at the first base, frame 2 at the second and frame 3 at the third.
            The translation uses genetic code table {TABLE}, the invertebrate
            mitochondrial code, where TAA and TAG are stop codons and TGA codes for
            tryptophan. A COI read should have one frame with no stop codon. Reverse
            reads are reverse complemented first so every read runs on the same strand.</p>
            <p>A read where every frame has a stop codon is flagged. It may hold a read
            error or come from a NUMT (a nuclear copy of the mitochondrial gene).</p>
        </div>

        <div class="content-section">
            <h2>Summary</h2>
            <table>
                <thead>
                    <tr><th>Read</th><th>Strand</th><th>Best frame</th>
                    <th>Stops in frame 1</th><th>Stops in frame 2</th><th>Stops in frame 3</th>
                    <th>Flagged</th></tr>
                </thead>
                <tbody>
{chr(10).join(rows)}
                </tbody>
            </table>
        </div>

        <div class="content-section">
            <h2>Codons by Read</h2>
            <p>Bases are shown in groups of three with the amino acid under each codon.
            Stop codons are red. The number at the start of a line is the codon number.</p>
        </div>
{chr(10).join(sections)}
    </main>
</body>
</html>
"""
    Path(output_file).write_text(page, encoding="utf-8")


def main():
    if len(sys.argv) != 3:
        print(
            "Usage: python3 modules/reading_frame/check_frame.py INPUT_FASTA OUTPUT_DIR"
        )
        sys.exit(1)
    input_fasta = Path(sys.argv[1])
    output_dir = Path(sys.argv[2])

    print_header("DNA BARCODING READING FRAME CHECK")
    if not input_fasta.exists():
        print_error(f"No passed reads found. Run {SCRIPT_NAME} qc first.")
        sys.exit(1)

    print_info(f"Input: {input_fasta}", indent=False)
    print_info(f"Output: {output_dir}", indent=False)

    print_step(1, 2, "Reading passed sequences")
    records = list(SeqIO.parse(str(input_fasta), "fasta"))
    if not records:
        print_error(f"No passed reads found. Run {SCRIPT_NAME} qc first.")
        sys.exit(1)
    print_success(f"Found {len(records)} reads")

    print_step(2, 2, "Translating in three frames (table 5)")
    results = []
    details = {}
    for record in records:
        result, seq, proteins = analyze_read(record)
        results.append(result)
        details[result["read"]] = (seq, proteins)
        if result["flagged"]:
            print_info(f"{result['read']}: FLAGGED (stop codon in every frame)")
        else:
            frames = ", ".join(str(f) for f in result["open_frames"])
            print_info(
                f"{result['read']}: best frame {result['best_frame']} (open: {frames})"
            )

    output_dir.mkdir(parents=True, exist_ok=True)
    json_file = output_dir / "frame_results.json"
    html_file = output_dir / "frame_report.html"
    json_file.write_text(json.dumps(results, indent=2), encoding="utf-8")
    generate_html_report(results, details, html_file)

    print_info(f"Report: {html_file}", indent=False)
    print_complete("Reading Frame Check", str(output_dir))


if __name__ == "__main__":
    main()
