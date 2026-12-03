#!/usr/bin/env python3
"""
Quality Control for Sanger Chromatograms
Analyzes .ab1 files and generates QC report with chromatogram visualization
"""

import sys
from pathlib import Path
from Bio import SeqIO
from Bio.SeqIO import AbiIO
import json
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import base64
from io import BytesIO
import argparse
import csv
import html as html_lib

# Import Rich utilities (with fallback)
sys.path.insert(0, str(Path(__file__).parent.parent))
from rich_utils import print_header, print_step, print_success, print_info  # noqa: E402
from primers.primers import (  # noqa: E402
    PRIMER_ANCHOR,
    PRIMER_MAX_MISMATCHES,
    SampleSheetError,
    find_opposite_primer,
    load_primers,
    load_sample_sheet,
    parse_read_name,
)

# This program's own settings (its choices, not a universal standard).
# The report tells students which lines of this file hold them.
MIN_AVG_QUALITY = 20  # a read fails if its average quality is below this
MIN_FRACTION_HIGH_QUALITY = (
    0.8  # a read fails if fewer bases than this have quality 20 or more
)
HIGH_QUALITY_CUTOFF = 20  # a base counts as high quality at this quality or above
TRIM_MIN_QUALITY = 20  # end trimming stops when the window average reaches this
TRIM_WINDOW = 10  # sliding window size (bases) used for end trimming


def settings_line_numbers():
    """Find, in this file, the lines that hold the settings named in the report"""
    names = [
        "MIN_AVG_QUALITY",
        "MIN_FRACTION_HIGH_QUALITY",
        "HIGH_QUALITY_CUTOFF",
        "TRIM_MIN_QUALITY",
        "TRIM_WINDOW",
    ]
    found = {}
    try:
        lines = Path(__file__).read_text().splitlines()
    except Exception:
        return found
    for name in names:
        for number, line in enumerate(lines, 1):
            if line.startswith(name + " = "):
                found[name] = number
                break
    return found


def extract_trace_data(ab1_file):
    """Extract complete trace data for interactive viewer"""
    try:
        with open(ab1_file, "rb") as f:
            record = AbiIO.AbiIterator(f).__next__()

        # Get base calls and quality
        seq_record = SeqIO.read(ab1_file, "abi")
        sequence = str(seq_record.seq)
        quality = seq_record.letter_annotations.get("phred_quality", [])

        # Get peak positions
        peak_positions = record.annotations["abif_raw"].get("PLOC1", [])

        # Get trace data for all channels
        channels_data = {}
        channels = {"DATA9": "G", "DATA10": "A", "DATA11": "T", "DATA12": "C"}

        for channel, base in channels.items():
            if channel in record.annotations["abif_raw"]:
                # Downsample trace data for performance (every 2nd point)
                trace = record.annotations["abif_raw"][channel][::2]
                # Convert to list (handles both numpy arrays and tuples)
                channels_data[base] = list(trace)

        # Downsample peak positions too (divide by 2 since we downsampled traces)
        peak_positions_downsampled = (
            [int(p / 2) for p in peak_positions] if peak_positions else []
        )

        return {
            "sequence": sequence,
            "quality": quality,
            "peak_positions": peak_positions_downsampled[
                : len(sequence)
            ],  # Match sequence length
            "traces": channels_data,
            "trace_length": len(channels_data.get("A", [])),
        }
    except Exception as e:
        print(f"  Warning: Could not extract trace data: {e}")
        return None


def plot_chromatogram(
    ab1_file, start_base=50, num_bases=150, trim_start=0, trim_end=0, title=None
):
    """Generate chromatogram plot with sequence overlay

    Shows middle region by default (skipping poor quality start/end).
    Trimmed 5' and 3' ends (trim_start, trim_end bases) are shaded grey.
    title replaces the default plot title when given.
    """
    try:
        with open(ab1_file, "rb") as f:
            record = AbiIO.AbiIterator(f).__next__()

        # Get trace data and base calls
        channels = {"DATA9": "G", "DATA10": "A", "DATA11": "T", "DATA12": "C"}
        colors = {"G": "black", "A": "green", "T": "red", "C": "blue"}

        # Get base calls and positions
        seq_record = SeqIO.read(ab1_file, "abi")
        sequence = str(seq_record.seq)
        quality = seq_record.letter_annotations.get("phred_quality", [])

        # Get peak positions (where each base was called)
        peak_positions = record.annotations["abif_raw"].get("PLOC1", [])

        # Determine region to show
        end_base = min(start_base + num_bases, len(sequence))
        if start_base >= len(sequence):
            start_base = max(0, len(sequence) - num_bases)
            end_base = len(sequence)

        # Get trace region
        if peak_positions and len(peak_positions) >= end_base:
            trace_start = (
                peak_positions[start_base] if start_base < len(peak_positions) else 0
            )
            trace_end = (
                peak_positions[end_base - 1]
                if end_base - 1 < len(peak_positions)
                else len(record.annotations["abif_raw"]["DATA9"])
            )
        else:
            # Approximate if no peak positions
            trace_start = start_base * 10
            trace_end = end_base * 10

        fig, ax = plt.subplots(figsize=(18, 5))

        # Plot traces
        for channel, base in channels.items():
            if channel in record.annotations["abif_raw"]:
                trace = record.annotations["abif_raw"][channel][trace_start:trace_end]
                ax.plot(trace, color=colors[base], label=base, linewidth=0.8, alpha=0.7)

        # Shade the trimmed ends (grey) for the bases shown
        if peak_positions and len(peak_positions) >= end_base:
            n_bases = len(sequence)
            last = end_base - 1
            if trim_start > start_base:
                hi = min(trim_start, last)
                ax.axvspan(
                    peak_positions[start_base] - trace_start,
                    peak_positions[hi] - trace_start,
                    color="grey",
                    alpha=0.3,
                    zorder=0,
                )
            lo = max(start_base, n_bases - trim_end)
            if trim_end > 0 and lo <= last:
                ax.axvspan(
                    peak_positions[lo] - trace_start,
                    peak_positions[last] - trace_start,
                    color="grey",
                    alpha=0.3,
                    zorder=0,
                )

        # Add base calls on top
        if peak_positions and len(peak_positions) >= end_base:
            for i in range(start_base, end_base):
                if i < len(sequence) and i < len(peak_positions):
                    pos = peak_positions[i] - trace_start
                    base = sequence[i]

                    # Color code by quality
                    qual = quality[i] if i < len(quality) else 0
                    if qual >= 30:
                        qual_color = "darkgreen"
                    elif qual >= 20:
                        qual_color = "orange"
                    else:
                        qual_color = "red"

                    ax.text(
                        pos,
                        ax.get_ylim()[1] * 0.95,
                        base,
                        ha="center",
                        va="top",
                        fontsize=8,
                        color=qual_color,
                        fontweight="bold",
                    )

        ax.set_xlabel("Trace Data Position (arbitrary units)", fontsize=10)
        ax.set_ylabel("Fluorescence Signal Intensity", fontsize=10)
        if title is None:
            title = (
                f"{ab1_file.name} - Region showing bases {start_base + 1}-{end_base}\n"
                "(Base call colors: green=Q≥30, orange=Q≥20, red=Q<20; grey=trimmed ends)"
            )
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.legend(loc="upper right")
        ax.grid(True, alpha=0.2)

        # Convert to base64
        buf = BytesIO()
        plt.savefig(buf, format="png", dpi=120, bbox_inches="tight")
        buf.seek(0)
        img_base64 = base64.b64encode(buf.read()).decode("utf-8")
        plt.close()

        return img_base64
    except Exception as e:
        print(f"  Warning: Could not generate chromatogram plot: {e}")
        return None


def trim_low_quality_ends(
    sequence, quality_scores, min_quality=TRIM_MIN_QUALITY, window_size=TRIM_WINDOW
):
    """
    Trim low-quality bases from sequence ends using a sliding window approach.

    Trimming ends is common in Sanger sequencing because the 5' end often has
    primer or low signal artifacts and the 3' end degrades as the reaction progresses.
    The window size and quality are this program's settings (see top of file).

    Args:
        sequence: DNA sequence string
        quality_scores: List of Phred quality scores
        min_quality: Minimum average quality in window (TRIM_MIN_QUALITY)
        window_size: Size of sliding window in bases (TRIM_WINDOW)

    Returns:
        tuple: (trimmed_sequence, trimmed_qualities, trim_start, trim_end)
    """
    if not quality_scores or len(sequence) != len(quality_scores):
        return sequence, quality_scores, 0, 0

    seq_len = len(sequence)

    # Find start position - slide window until avg quality >= min_quality
    trim_start = 0
    for i in range(seq_len - window_size):
        window_avg = sum(quality_scores[i : i + window_size]) / window_size
        if window_avg >= min_quality:
            trim_start = i
            break
    else:
        # No good quality region found
        trim_start = 0

    # Find end position - slide window from end until avg quality >= min_quality
    trim_end = 0
    for i in range(seq_len - 1, window_size - 1, -1):
        window_avg = sum(quality_scores[i - window_size + 1 : i + 1]) / window_size
        if window_avg >= min_quality:
            trim_end = seq_len - i - 1
            break
    else:
        # No good quality region found at end
        trim_end = 0

    # Apply trimming
    end_pos = seq_len - trim_end
    trimmed_seq = sequence[trim_start:end_pos]
    trimmed_qual = quality_scores[trim_start:end_pos]

    # Don't trim if result is too short
    if len(trimmed_seq) < 100:
        return sequence, quality_scores, 0, 0

    return trimmed_seq, trimmed_qual, trim_start, trim_end


def primer_trim(original_seq, trim_start, trim_end, primer_set, primers, direction):
    """Cut a quality-trimmed read just before the opposite PCR primer.

    The read is searched only inside the part kept by the quality trim. If the primer is found
    there, the read ends just before it. If it is found only in the trimmed-away end, the status
    is "low-quality end only" and nothing more is cut.

    Returns the read's primer fields (data-model.md, Read) plus kept_start and kept_end, the
    0-based slice of the original read that is kept.
    """
    kept_start, kept_end = trim_start, len(original_seq) - trim_end
    fields = {
        "primer_set": primer_set,
        "opposite_primer": None,
        "primer_found": False,
        "primer_status": "no sample sheet",
        "primer_mismatches": None,
        "primer_cut": None,
    }
    if primer_set and primers and direction in ("F", "R"):
        pair = primers[primer_set]
        fields["opposite_primer"] = pair["R" if direction == "F" else "F"].name
        hit = find_opposite_primer(original_seq[kept_start:kept_end], pair, direction)
        if hit is not None:
            kept_end = kept_start + hit.position
            fields.update(
                primer_found=True,
                primer_status="found",
                primer_mismatches=hit.mismatches,
                primer_cut=kept_end,  # 1-based position of the last kept base
            )
        elif find_opposite_primer(original_seq, pair, direction) is not None:
            fields["primer_status"] = "low-quality end only"
        else:
            fields["primer_status"] = "not found"
    fields.update(kept_start=kept_start, kept_end=kept_end, final_length=kept_end - kept_start)
    return fields


def fasta_header(read_id, q20, trim_start, fields):
    """FASTA header of a passed read (contracts/data-files.md): what consensus needs to know."""
    cut_end = fields["primer_cut"] if fields["primer_cut"] is not None else "none"
    return (
        f">{read_id} q20={q20} primer_set={fields['primer_set'] or 'none'} "
        f"primer={fields['primer_status'].replace(' ', '_')} "
        f"trim_start={trim_start} cut_end={cut_end}"
    )


def analyze_chromatogram(ab1_file, output_dir=None, primer_set=None, primers=None):
    """Analyze a single .ab1 chromatogram file"""
    try:
        record = SeqIO.read(ab1_file, "abi")

        # Extract quality scores
        quality_scores = record.letter_annotations.get("phred_quality", [])

        # Calculate QC metrics
        seq_length = len(record.seq)
        avg_quality = sum(quality_scores) / len(quality_scores) if quality_scores else 0
        high_quality_bases = sum(1 for q in quality_scores if q >= HIGH_QUALITY_CUTOFF)
        low_quality_bases = sum(1 for q in quality_scores if q < HIGH_QUALITY_CUTOFF)

        # Determine pass/fail with specific reasons
        fail_reasons = []
        if avg_quality < MIN_AVG_QUALITY:
            fail_reasons.append(
                f"low avg quality ({avg_quality:.1f} < {MIN_AVG_QUALITY})"
            )
        if high_quality_bases / seq_length < MIN_FRACTION_HIGH_QUALITY:
            pct = 100 * high_quality_bases / seq_length
            fail_reasons.append(
                f"fewer than {MIN_FRACTION_HIGH_QUALITY:.0%} of bases at Q{HIGH_QUALITY_CUTOFF} or more ({pct:.0f}%)"
            )

        qc_pass = len(fail_reasons) == 0

        # Quality-based end trimming. Passed reads are written trimmed.
        # Failed reads get the same trim for display only (grey shading); the
        # failed read itself is never written to the FASTA file.
        original_seq = str(record.seq)
        trimmed_seq, trimmed_qual, trim_start, trim_end = trim_low_quality_ends(
            original_seq, quality_scores
        )
        # Then cut just before the opposite primer (for every read; only passed reads are written)
        parsed = parse_read_name(ab1_file.name)
        direction = parsed[1] if parsed else None
        primer_fields = primer_trim(
            original_seq, trim_start, trim_end, primer_set, primers, direction
        )
        kept_start, kept_end = primer_fields.pop("kept_start"), primer_fields.pop("kept_end")
        if qc_pass:
            trimmed_seq = original_seq[kept_start:kept_end]
            trimmed_qual = quality_scores[kept_start:kept_end]
        else:
            trimmed_seq = original_seq
            trimmed_qual = quality_scores

        result = {
            "file": ab1_file.name,
            "length": seq_length,
            "avg_quality": round(avg_quality, 2),
            "high_quality_bases": high_quality_bases,
            "low_quality_bases": low_quality_bases,
            "percent_high_quality": round(100 * high_quality_bases / seq_length, 2),
            "qc_status": "PASS" if qc_pass else "FAIL",
            "fail_reason": "; ".join(fail_reasons) if fail_reasons else None,
            "sequence": original_seq,
            "quality_scores": quality_scores,
            # Trimming info
            "trimmed_sequence": trimmed_seq,
            "trimmed_length": len(trimmed_seq),
            "trim_start": trim_start,
            "trim_end": trim_end,
            # bases_trimmed counts only bases removed from the FASTA output (passed reads)
            "bases_trimmed": (seq_length - len(trimmed_seq)) if qc_pass else 0,
            # bases at Q20 or more in the written read (consensus uses it to pick a single read)
            "q20_written": sum(1 for q in trimmed_qual if q >= HIGH_QUALITY_CUTOFF),
            **primer_fields,
        }

        # Generate chromatogram plot if output_dir provided
        if output_dir:
            result["chromatogram_img"] = plot_chromatogram(
                ab1_file, trim_start=trim_start, trim_end=trim_end
            )
            # Also extract full trace data for interactive viewer
            trace_data = extract_trace_data(ab1_file)
            if trace_data:
                trace_data["trim_start"] = trim_start
                trace_data["trim_end"] = trim_end
            result["trace_data"] = trace_data

        return result
    except Exception as e:
        return {"file": ab1_file.name, "error": str(e), "qc_status": "ERROR"}


def build_trace_panels(tsv_path, input_dir):
    """Read the trace examples file and draw one panel per row.

    Columns (tab separated): read, problem, start, end, note.
    start and end are 1-based positions in the base calls.
    Returns a list of dicts (title, image, note); empty if the file is
    missing or has no usable rows.
    """
    tsv_path = Path(tsv_path)
    if not tsv_path.is_file():
        return []
    panels = []
    with open(tsv_path, newline="") as f:
        lines = [ln for ln in f if ln.strip() and not ln.lstrip().startswith("#")]
    for row in csv.DictReader(lines, delimiter="\t"):
        read = (row.get("read") or "").strip()
        problem = (row.get("problem") or "").strip()
        note = (row.get("note") or "").strip()
        try:
            start = int(row.get("start"))
            end = int(row.get("end"))
        except (TypeError, ValueError):
            print(
                f"  Warning: skipping trace example for {read or '(no read)'}: start and end must be whole numbers"
            )
            continue
        ab1_path = Path(input_dir) / read
        if not read or not ab1_path.is_file():
            print(
                f"  Warning: skipping trace example, read file not found in {input_dir}: {read}"
            )
            continue
        if end < start or start < 1:
            print(
                f"  Warning: skipping trace example for {read}: bad base range {start} to {end}"
            )
            continue
        title = f"{problem}: {read}, bases {start} to {end}"
        image = plot_chromatogram(
            ab1_path, start_base=start - 1, num_bases=end - start + 1, title=title
        )
        if image is None:
            continue
        panels.append({"title": title, "image": image, "note": note})
    return panels


def generate_quality_heatmap(quality_scores):
    """Generate HTML for quality heatmap visualization"""
    if not quality_scores:
        return ""

    # Divide sequence into segments for heatmap
    segment_size = max(1, len(quality_scores) // 50)  # Show ~50 segments
    segments = []

    for i in range(0, len(quality_scores), segment_size):
        segment_quals = quality_scores[i : i + segment_size]
        avg_qual = sum(segment_quals) / len(segment_quals) if segment_quals else 0

        if avg_qual >= 30:
            qual_class = "q-high"
        elif avg_qual >= 20:
            qual_class = "q-medium"
        elif avg_qual > 0:
            qual_class = "q-low"
        else:
            qual_class = "q-none"

        segments.append(qual_class)

    heatmap_html = '<div class="quality-heatmap">'
    for qual_class in segments:
        heatmap_html += f'<div class="quality-segment {qual_class}"></div>'
    heatmap_html += "</div>"

    return heatmap_html


def generate_html_report(results, output_file, trace_panels=None, samples=None, sheet_used=True):
    """Generate HTML report with chromatogram visualizations using new design system

    trace_panels: list of dicts (title, image, note) for the Trace problems page.
    samples: the qc_samples.json entries (one per sample); sheet_used: False when the read set
    has no sample sheet, so no primer was cut.
    """
    from datetime import datetime

    # Calculate summary statistics
    passed = sum(1 for r in results if r["qc_status"] == "PASS")
    failed = sum(1 for r in results if r["qc_status"] == "FAIL")
    errors = sum(1 for r in results if r["qc_status"] == "ERROR")

    # Average quality of passed sequences
    passed_results = [
        r for r in results if r["qc_status"] == "PASS" and "avg_quality" in r
    ]
    avg_quality = (
        sum(r["avg_quality"] for r in passed_results) / len(passed_results)
        if passed_results
        else 0
    )

    # Read CSS files and embed them
    project_root = Path(__file__).parent.parent.parent
    base_css = (project_root / "modules/styles/base.css").read_text()
    components_css = (project_root / "modules/styles/components.css").read_text()
    reports_css = (project_root / "modules/styles/reports.css").read_text()
    chromatogram_css = (project_root / "modules/styles/chromatogram.css").read_text()

    settings_lines = settings_line_numbers()
    samples = samples or []
    no_reads = [s for s in samples if s["status"] == "no reads found"]

    if sheet_used:
        primer_html = f"""
                    <li>Each read is then cut just before the opposite PCR primer, which is primer DNA,
                    not mosquito DNA. The primer is searched in the part kept by the quality trim. The
                    read meets the primer from the primer's 3' end, and where the PCR product ends
                    the read runs off its template, so its last bases are miscalled (often a run of
                    A's). Only the primer's last {PRIMER_ANCHOR} bases are matched
                    (<code>PRIMER_ANCHOR</code>), with at most {PRIMER_MAX_MISMATCHES} mismatch
                    (<code>PRIMER_MAX_MISMATCHES</code>: 10% of {PRIMER_ANCHOR}, cutadapt's default
                    error rate). Both are set in <code>modules/primers/primers.py</code>. A read that
                    runs off its template before those bases keeps its quality-trimmed end
                    ("not found"). The primer set of each sample comes from the read set's sample
                    sheet, <code>primers.tsv</code>.</li>"""
    else:
        primer_html = """
                    <li><strong>No sample sheet</strong> was found for these reads, so no primer was
                    cut: the reads are trimmed by quality only.</li>"""

    if no_reads:
        rows = "".join(
            f"<tr><td>{html_lib.escape(s['sample'])}</td><td>{html_lib.escape(s['primer_set'] or 'none')}</td></tr>"
            for s in no_reads
        )
        no_reads_html = f"""
            <div class="info-box info-warning" style="margin-top: 1rem;">
                <strong>No reads found</strong> for {len(no_reads)} sample(s) listed in the sample sheet:
                <table class="data-table"><thead><tr><th>Sample</th><th>Primer set</th></tr></thead>
                <tbody>{rows}</tbody></table>
            </div>"""
    else:
        no_reads_html = ""

    def line_ref(name):
        if name in settings_lines:
            return f" (line {settings_lines[name]})"
        return ""

    # Trace problems page
    if trace_panels:
        panels_html = ""
        for panel in trace_panels:
            panels_html += f"""
            <div class="chromatogram-wrapper" style="margin-top: 1rem;">
                <div class="chromatogram-header">
                    <h4 class="chromatogram-title">{html_lib.escape(panel["title"])}</h4>
                </div>
                <div class="chromatogram-viewer">
                    <div class="chromatogram-canvas-container">
                        <img src="data:image/png;base64,{panel["image"]}"
                             alt="{html_lib.escape(panel["title"])}"
                             class="chromatogram-image">
                    </div>
                </div>
                <p>{html_lib.escape(panel["note"])}</p>
            </div>
"""
        trace_problems_html = f"""
            <div class="content-section">
                <h2>Trace problems</h2>
                <p>Examples of problems the trace reading describes, taken from reads that failed quality control.</p>
                {panels_html}
            </div>
"""
    else:
        trace_problems_html = """
            <div class="content-section">
                <h2>Trace problems</h2>
                <p>No examples are listed.</p>
            </div>
"""

    # Build HTML
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Quality Control Report - DNA Barcoding</title>

    <!-- Embedded CSS for reliable loading -->
    <style>
{base_css}

{components_css}

{reports_css}

{chromatogram_css}
    </style>

    <!-- Interactive Chromatogram Viewer JavaScript -->
    <script>
        // Render chromatogram on canvas
        function renderChromatogram(sampleId, startBase) {{
            const traceData = window['traceData_' + sampleId];
            if (!traceData) return;

            const canvas = document.getElementById('chromato-canvas-' + sampleId);
            if (!canvas) return;

            const ctx = canvas.getContext('2d');
            const width = canvas.width;
            const height = canvas.height;

            // Clear canvas
            ctx.clearRect(0, 0, width, height);

            // Configuration - Reduced window for better peak visibility
            const basesToShow = 60;  // Changed from 150 to 60 for clearer peaks
            const endBase = Math.min(startBase + basesToShow, traceData.sequence.length);
            const actualStart = Math.max(0, startBase);

            // Get trace window
            const peakPos = traceData.peak_positions;
            if (!peakPos || peakPos.length === 0) return;

            const traceStart = peakPos[actualStart] || 0;
            const traceEnd = peakPos[Math.min(endBase - 1, peakPos.length - 1)] || traceData.trace_length;

            // Draw traces
            const traces = {{
                'G': {{ color: 'rgba(0, 0, 0, 0.7)', data: traceData.traces.G }},
                'A': {{ color: 'rgba(0, 200, 0, 0.7)', data: traceData.traces.A }},
                'T': {{ color: 'rgba(255, 0, 0, 0.7)', data: traceData.traces.T }},
                'C': {{ color: 'rgba(0, 0, 255, 0.7)', data: traceData.traces.C }}
            }};

            // Find max intensity in window for scaling
            let maxIntensity = 0;
            for (const base in traces) {{
                const slice = traces[base].data.slice(traceStart, traceEnd);
                maxIntensity = Math.max(maxIntensity, ...slice);
            }}

            // Scale factor
            const yScale = (height * 0.75) / maxIntensity;
            const xScale = width / (traceEnd - traceStart);

            // Shade the trimmed 5' and 3' ends (grey)
            const nBases = traceData.sequence.length;
            const trimStart = traceData.trim_start || 0;
            const trimEnd = traceData.trim_end || 0;
            ctx.fillStyle = 'rgba(128, 128, 128, 0.3)';
            if (trimStart > actualStart) {{
                const hi = Math.min(trimStart, endBase - 1);
                const x0 = 0;
                const x1 = ((peakPos[hi] || traceStart) - traceStart) * xScale;
                ctx.fillRect(x0, 0, Math.max(0, x1), height);
            }}
            const endFrom = Math.max(actualStart, nBases - trimEnd);
            if (trimEnd > 0 && endFrom <= endBase - 1) {{
                const x0 = ((peakPos[endFrom] || traceStart) - traceStart) * xScale;
                ctx.fillRect(x0, 0, width - x0, height);
            }}

            // Draw each trace with SMOOTH curves
            for (const base in traces) {{
                const trace = traces[base];
                ctx.strokeStyle = trace.color;
                ctx.lineWidth = 1.5;
                ctx.lineJoin = 'round';  // Smooth corners
                ctx.lineCap = 'round';   // Smooth line ends
                ctx.beginPath();

                // Convert trace data to points
                const points = [];
                for (let i = traceStart; i < traceEnd; i++) {{
                    const x = (i - traceStart) * xScale;
                    const y = height - (trace.data[i] * yScale);
                    points.push({{ x, y }});
                }}

                if (points.length > 0) {{
                    ctx.moveTo(points[0].x, points[0].y);

                    // Draw smooth curves using quadratic interpolation
                    for (let i = 1; i < points.length - 1; i++) {{
                        const xc = (points[i].x + points[i + 1].x) / 2;
                        const yc = (points[i].y + points[i + 1].y) / 2;
                        ctx.quadraticCurveTo(points[i].x, points[i].y, xc, yc);
                    }}

                    // Draw last segment
                    if (points.length > 1) {{
                        const last = points[points.length - 1];
                        const prev = points[points.length - 2];
                        ctx.quadraticCurveTo(prev.x, prev.y, last.x, last.y);
                    }}
                }}

                ctx.stroke();
            }}

            // Draw base calls
            ctx.font = 'bold 14px monospace';
            ctx.textAlign = 'center';

            for (let i = actualStart; i < endBase; i++) {{
                if (i >= traceData.sequence.length) break;

                const base = traceData.sequence[i];
                const qual = traceData.quality[i] || 0;

                // Position on canvas
                const peakIdx = peakPos[i];
                if (peakIdx === undefined || peakIdx < traceStart || peakIdx >= traceEnd) continue;

                const x = (peakIdx - traceStart) * xScale;
                const y = 20;

                // Color by quality
                if (qual >= 30) {{
                    ctx.fillStyle = '#006400';  // Dark green
                }} else if (qual >= 20) {{
                    ctx.fillStyle = '#ff8c00';  // Orange
                }} else {{
                    ctx.fillStyle = '#dc3545';  // Red
                }}

                ctx.fillText(base, x, y);
            }}

            // Update position display (minimal format)
            const posDisplay = document.getElementById('chromato-position-' + sampleId);
            if (posDisplay) {{
                const totalBases = traceData.sequence.length;
                posDisplay.innerHTML = `
                    <span style="color: var(--purple);">📍 Base:</span>
                    <span style="color: var(--text-primary); font-weight: 700;">${{actualStart}}-${{endBase}}</span>
                    <span style="color: var(--text-secondary);"> (of ${{totalBases}})</span>
                    <span style="margin: 0 0.5rem; color: var(--text-secondary);">•</span>
                    <span style="color: var(--cyan); font-weight: 600;">Trace:</span>
                    <span style="color: var(--text-primary); font-weight: 700;">${{traceStart}}-${{traceEnd}}</span>
                `;
            }}
        }}

        // Update chromatogram from slider
        function updateChromatogram(sampleId, value) {{
            const startBase = parseInt(value);
            renderChromatogram(sampleId, startBase);
        }}

        // Move chromatogram by offset
        function moveChromatogram(sampleId, offset) {{
            const slider = document.getElementById('chromato-slider-' + sampleId);
            const newValue = parseInt(slider.value) + offset;
            const maxValue = parseInt(slider.max);

            slider.value = Math.max(0, Math.min(newValue, maxValue));
            updateChromatogram(sampleId, slider.value);
        }}

        // Reset to default view
        function resetChromatogram(sampleId) {{
            const slider = document.getElementById('chromato-slider-' + sampleId);
            slider.value = 50;
            updateChromatogram(sampleId, 50);
        }}

        // Add CSS for controls
        const style = document.createElement('style');
        style.textContent = `
            .chromato-controls {{
                margin-top: 1rem;
                display: flex;
                flex-direction: column;
                gap: 1rem;
                padding: 1rem;
                background: var(--bg-secondary);
                border-radius: var(--radius-md);
            }}

            .control-group {{
                display: flex;
                gap: 0.5rem;
                flex-wrap: wrap;
            }}

            .slider-group {{
                display: flex;
                align-items: center;
                gap: 1rem;
                flex-wrap: wrap;
            }}

            .chromato-slider {{
                -webkit-appearance: none;
                appearance: none;
                height: 12px;
                background: linear-gradient(90deg, var(--purple), var(--pink));
                border-radius: 6px;
                outline: none;
                transition: opacity 0.2s;
                box-shadow: 0 2px 4px rgba(0,0,0,0.1);
            }}

            .chromato-slider:hover {{
                opacity: 0.9;
                box-shadow: 0 2px 8px rgba(189, 147, 249, 0.4);
            }}

            /* Chrome/Safari/Edge slider thumb - BIG and OBVIOUS! */
            .chromato-slider::-webkit-slider-thumb {{
                -webkit-appearance: none;
                appearance: none;
                width: 32px;
                height: 32px;
                background: linear-gradient(135deg, var(--purple) 0%, var(--pink) 100%);
                border: 4px solid white;
                border-radius: 50%;
                cursor: grab;
                box-shadow: 0 3px 8px rgba(0,0,0,0.3), 0 0 0 4px rgba(189, 147, 249, 0.2);
                transition: all 0.2s ease;
                animation: pulse 2s ease-in-out infinite;
            }}

            .chromato-slider::-webkit-slider-thumb:hover {{
                transform: scale(1.15);
                box-shadow: 0 4px 12px rgba(189, 147, 249, 0.6), 0 0 0 6px rgba(189, 147, 249, 0.3);
            }}

            .chromato-slider::-webkit-slider-thumb:active {{
                cursor: grabbing;
                background: linear-gradient(135deg, var(--pink) 0%, var(--purple) 100%);
                transform: scale(1.05);
                animation: none;
            }}

            /* Firefox slider thumb - BIG and OBVIOUS! */
            .chromato-slider::-moz-range-thumb {{
                width: 32px;
                height: 32px;
                background: linear-gradient(135deg, var(--purple) 0%, var(--pink) 100%);
                border: 4px solid white;
                border-radius: 50%;
                cursor: grab;
                box-shadow: 0 3px 8px rgba(0,0,0,0.3), 0 0 0 4px rgba(189, 147, 249, 0.2);
                transition: all 0.2s ease;
            }}

            .chromato-slider::-moz-range-thumb:hover {{
                transform: scale(1.15);
                box-shadow: 0 4px 12px rgba(189, 147, 249, 0.6), 0 0 0 6px rgba(189, 147, 249, 0.3);
            }}

            .chromato-slider::-moz-range-thumb:active {{
                cursor: grabbing;
                background: linear-gradient(135deg, var(--pink) 0%, var(--purple) 100%);
                transform: scale(1.05);
            }}

            /* Pulsing animation to draw attention */
            @keyframes pulse {{
                0%, 100% {{
                    box-shadow: 0 3px 8px rgba(0,0,0,0.3), 0 0 0 4px rgba(189, 147, 249, 0.2);
                }}
                50% {{
                    box-shadow: 0 3px 8px rgba(0,0,0,0.3), 0 0 0 8px rgba(189, 147, 249, 0.4);
                }}
            }}

            @media (max-width: 768px) {{
                .chromato-controls {{
                    padding: 0.75rem;
                }}

                .control-group {{
                    flex-direction: column;
                }}

                .slider-group {{
                    flex-direction: column;
                    align-items: flex-start;
                }}

                .chromato-slider {{
                    width: 100% !important;
                    max-width: none !important;
                }}
            }}
        `;
        document.head.appendChild(style);
    </script>
</head>
<body>
    <!-- Report Header -->
    <header class="report-header">
        <h1>🔬 Quality Control Report</h1>
        <div class="progress-badge">Step 1 of 7</div>
        <div class="report-date">Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</div>
    </header>

    <!-- Summary Dashboard -->
    <section class="summary-dashboard">
        <div class="metric-card metric-primary">
            <div class="metric-value">{len(samples) if samples else len(results)}</div>
            <div class="metric-label">{"Samples" if samples else "Reads"}</div>
            <div class="metric-icon">🧬</div>
        </div>

        <div class="metric-card metric-success">
            <div class="metric-value">{passed}</div>
            <div class="metric-label">Passed QC</div>
            <div class="metric-icon">✓</div>
        </div>

        <div class="metric-card metric-{"fail" if failed > 0 else "success"}">
            <div class="metric-value">{failed}</div>
            <div class="metric-label">Failed QC</div>
            <div class="metric-icon">{"✗" if failed > 0 else "✓"}</div>
        </div>

        <div class="metric-card metric-primary">
            <div class="metric-value">{avg_quality:.1f}</div>
            <div class="metric-label">Avg. Quality (Q)</div>
            <div class="metric-icon">📊</div>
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
            <h2>Quality Control Results</h2>
            <p>Sanger sequencing chromatogram analysis with Phred quality scores</p>

            <div class="info-box info-tip">
                <strong>💡 Quality Thresholds:</strong>
                <ul>
                    <li><strong>Q ≥ 30:</strong> High quality (99.9% base call accuracy)</li>
                    <li><strong>Q ≥ 20:</strong> Acceptable quality (99% accuracy)</li>
                    <li><strong>Q &lt; 20:</strong> Low quality (may need review)</li>
                </ul>
            </div>

            <div class="info-box info-tip" style="margin-top: 1rem;">
                <strong>This program's settings:</strong>
                <ul>
                    <li>A read fails if its average quality is below Q{MIN_AVG_QUALITY}{line_ref("MIN_AVG_QUALITY")}.</li>
                    <li>A read fails if fewer than {MIN_FRACTION_HIGH_QUALITY:.0%} of its bases have quality Q{HIGH_QUALITY_CUTOFF} or more{line_ref("MIN_FRACTION_HIGH_QUALITY")}.</li>
                    <li>Ends are trimmed with a {TRIM_WINDOW} base sliding window{line_ref("TRIM_WINDOW")}, until the window's average reaches quality Q{TRIM_MIN_QUALITY}{line_ref("TRIM_MIN_QUALITY")}.</li>{primer_html}
                </ul>
                <p>These are this program's choices, not a universal standard. They are set in
                <code>modules/quality_control/qc_chromatograms.py</code> (line numbers above).
                Grey shading on each chromatogram marks the bases trimmed from the 5' and 3' ends,
                for passing and failing reads alike. Only passing reads are written to
                <code>passed_sequences.fasta</code>, trimmed.</p>
            </div>

            <div class="info-box info-success" style="margin-top: 1rem; background: linear-gradient(135deg, rgba(189, 147, 249, 0.1), rgba(255, 121, 198, 0.1));">
                <strong>🔬 Interactive Chromatogram Viewer Guide:</strong>
                <ul style="margin: 0.5rem 0 0 1.5rem;">
                    <li><strong>👆 Drag the BIG circular slider</strong> to scroll through the entire sequence</li>
                    <li><strong>⏮️ ⏭️ Use arrow buttons</strong> to jump forward/backward by 20 bases</li>
                    <li><strong>🎨 Trace colors:</strong> A=green, T=red, C=blue, G=black</li>
                    <li><strong>📊 Base quality on peaks:</strong> Green text=high (Q≥30), Orange=medium (Q≥20), Red=low (Q&lt;20)</li>
                </ul>
                <div style="margin-top: 1rem; padding: 0.75rem; background: var(--bg-cyan-light); border-radius: var(--radius-md); border-left: 3px solid var(--cyan);">
                    <strong>📍 Understanding Positions:</strong>
                    <ul style="margin: 0.5rem 0 0 1.5rem;">
                        <li><strong>Base Position:</strong> Which DNA bases (A, T, G, C) you're viewing (e.g., bases 50-110)</li>
                        <li><strong>Trace Position:</strong> The raw fluorescence data points from the sequencer</li>
                    </ul>
                </div>
            </div>
{no_reads_html}
{trace_problems_html}
"""

    # Generate results for each sequence
    for result in results:
        filename = result["file"]
        status = result["qc_status"]

        if status == "ERROR":
            html += f"""
            <div class="collapsible-section">
                <button class="collapsible-toggle">
                    <span class="toggle-icon">▶</span>
                    <strong>{filename}</strong>
                    <span class="badge badge-fail">ERROR</span>
                </button>
                <div class="collapsible-content">
                    <div class="info-box info-error">
                        <strong>⚠️ Processing Error:</strong> {result.get("error", "Unknown error")}
                    </div>
                </div>
            </div>
"""
            continue

        # Get metrics
        length = result.get("length", 0)
        avg_qual = result.get("avg_quality", 0)
        high_qual_pct = result.get("percent_high_quality", 0)

        # Determine badge and styling
        if status == "PASS":
            badge_class = "badge-success"
            badge_text = "PASS"
            status_class = "pass"
            status_upper = "PASS"
        else:
            badge_class = "badge-fail"
            badge_text = "FAIL"
            status_class = "fail"
            status_upper = "FAIL"

        html += f"""
            <div class="collapsible-section">
                <button class="collapsible-toggle">
                    <span class="toggle-icon">▶</span>
                    <strong>{filename}</strong>
                    <span class="badge {badge_class}">{badge_text}</span>
                    <em style="margin-left: auto; color: var(--text-secondary);">{length} bp | Q{avg_qual:.1f}</em>
                </button>
                <div class="collapsible-content">
                    <!-- Quality Metrics Summary Table -->
                    <div style="overflow-x: auto; margin-bottom: 1.5rem;">
                        <table class="data-table" style="margin: 0;">
                            <thead>
                                <tr style="background: linear-gradient(135deg, var(--bg-green-light), var(--bg-cyan-light));">
                                    <th>📏 Length</th>
                                    <th>⭐ Avg Quality</th>
                                    <th>✓ High Quality %</th>
                                    <th>📊 Q≥20 Bases</th>
                                    <th>📉 Q<20 Bases</th>
                                    <th>🎯 Status</th>
                                    <th>Primer set</th>
                                    <th>Primer</th>
                                    <th>Mismatches</th>
                                    <th>Cut at base</th>
                                </tr>
                            </thead>
                            <tbody>
                                <tr class="row-{status_class}">
                                    <td><strong>{length} bp</strong></td>
                                    <td><span class="badge badge-{"success" if avg_qual >= 30 else "warning" if avg_qual >= 20 else "fail"}">Q {avg_qual:.1f}</span></td>
                                    <td><strong>{high_qual_pct:.1f}%</strong></td>
                                    <td>{result.get("high_quality_bases", 0)} / {length}</td>
                                    <td>{result.get("low_quality_bases", 0)} / {length}</td>
                                    <td><span class="badge badge-{status_class}">{status_upper}</span></td>
                                    <td>{result.get("primer_set") or "none"}</td>
                                    <td>{result.get("primer_status", "")}</td>
                                    <td>{"" if result.get("primer_mismatches") is None else result["primer_mismatches"]}</td>
                                    <td>{"" if result.get("primer_cut") is None else result["primer_cut"]}</td>
                                </tr>
                            </tbody>
                        </table>
                    </div>

                    <!-- Quality Overview Heatmap -->
                    <div class="quality-overview">
                        <div class="quality-overview-label">Quality Distribution Across Sequence</div>
                        {generate_quality_heatmap(result.get("quality_scores", []))}
                    </div>
"""

        # Caption: how many bases were trimmed at each end (shown for every read)
        if "trim_start" in result:
            caption = (
                f"Grey shading marks the trimmed ends: {result['trim_start']} bases at the 5' end "
                f"and {result['trim_end']} bases at the 3' end."
            )
            if result.get("primer_cut") is not None:
                caption += (
                    f" The read is then cut just before the opposite primer"
                    f" ({result.get('opposite_primer')}): it ends at base {result['primer_cut']}."
                )
            if status != "PASS":
                caption += " This read failed QC, so this trim is shown for information only and the read is not written to passed_sequences.fasta."
            trace_caption = f"""
                    <p class="chromatogram-caption" style="margin-top: 0.5rem;">{caption}</p>
"""
        else:
            trace_caption = ""

        # Add interactive chromatogram if trace data available
        if "trace_data" in result and result["trace_data"]:
            trace_data = result["trace_data"]
            trace_data_json = json.dumps(trace_data)

            html += f"""
                    <!-- Interactive Chromatogram Visualization -->
                    <div class="chromatogram-wrapper">
                        <div class="chromatogram-header">
                            <h4 class="chromatogram-title">🔬 Interactive Chromatogram Viewer</h4>
                            <div class="chromatogram-meta">
                                <span>Drag slider to explore • Full sequence: {len(trace_data["sequence"])} bases</span>
                            </div>
                        </div>

                        <div class="chromatogram-viewer">
                            <!-- Canvas for rendering traces -->
                            <canvas id="chromato-canvas-{filename.replace(".", "_").replace("-", "_")}"
                                    width="1400"
                                    height="350"
                                    style="width: 100%; border: 1px solid var(--border-color); border-radius: var(--radius-md); background: white; cursor: crosshair;">
                            </canvas>

                            <!-- Navigation Controls -->
                            <div class="chromato-controls">
                                <div class="control-group">
                                    <button class="btn btn-nav" onclick="moveChromatogram('{filename.replace(".", "_").replace("-", "_")}', -20)">
                                        ⏮️ Back 20
                                    </button>
                                    <button class="btn btn-nav" onclick="moveChromatogram('{filename.replace(".", "_").replace("-", "_")}', 20)">
                                        Forward 20 ⏭️
                                    </button>
                                    <button class="btn btn-secondary" onclick="resetChromatogram('{filename.replace(".", "_").replace("-", "_")}')">
                                        🔄 Reset
                                    </button>
                                </div>

                                <div class="slider-group">
                                    <label for="chromato-slider-{filename.replace(".", "_").replace("-", "_")}" style="font-weight: 600; margin-right: 1rem; font-size: 0.95rem; display: flex; align-items: center; gap: 0.5rem; flex-wrap: wrap;">
                                        <span id="chromato-position-{filename.replace(".", "_").replace("-", "_")}" style="font-size: 0.95rem;">
                                            <span style="color: var(--purple);">📍 Base:</span>
                                            <span style="color: var(--text-primary); font-weight: 700;">50-110</span>
                                            <span style="color: var(--text-secondary);"> (of {len(trace_data["sequence"])})</span>
                                            <span style="margin: 0 0.5rem; color: var(--text-secondary);">•</span>
                                            <span style="color: var(--cyan); font-weight: 600;">Trace:</span>
                                            <span style="color: var(--text-primary); font-weight: 700;">Loading...</span>
                                        </span>
                                    </label>
                                    <input type="range"
                                           id="chromato-slider-{filename.replace(".", "_").replace("-", "_")}"
                                           class="chromato-slider"
                                           min="0"
                                           max="{max(0, len(trace_data["sequence"]) - 60)}"
                                           value="50"
                                           oninput="updateChromatogram('{filename.replace(".", "_").replace("-", "_")}', this.value)"
                                           style="width: 100%; max-width: 600px;">
                                </div>
                            </div>
                        </div>

                        <!-- Trace Legend - Inline -->
                        <div style="margin-top: 1rem; padding: 0.75rem; background: var(--bg-secondary); border-radius: var(--radius-md); text-align: center; font-size: 0.9rem;">
                            <strong style="color: var(--text-secondary);">Traces:</strong>
                            <span style="margin: 0 1rem; color: var(--green); font-weight: 600;">A</span>
                            <span style="margin: 0 1rem; color: var(--red); font-weight: 600;">T</span>
                            <span style="margin: 0 1rem; color: var(--cyan); font-weight: 600;">C</span>
                            <span style="margin: 0 1rem; color: black; font-weight: 600;">G</span>
                        </div>
                    </div>

                    <!-- JavaScript for this chromatogram -->
                    <script>
                        // Store trace data for this sample
                        window.traceData_{filename.replace(".", "_").replace("-", "_")} = {trace_data_json};

                        // Initialize the chromatogram viewer
                        // Check if DOM is already loaded (for inline scripts executed after DOMContentLoaded)
                        if (document.readyState === 'loading') {{
                            // DOM is still loading, add event listener
                            document.addEventListener('DOMContentLoaded', function() {{
                                renderChromatogram('{filename.replace(".", "_").replace("-", "_")}', 50);
                            }});
                        }} else {{
                            // DOM is already loaded, render immediately
                            renderChromatogram('{filename.replace(".", "_").replace("-", "_")}', 50);
                        }}
                    </script>
"""
        # Fallback to static image if trace data not available
        elif "chromatogram_img" in result and result["chromatogram_img"]:
            html += f"""
                    <!-- Static Chromatogram (trace data unavailable) -->
                    <div class="chromatogram-wrapper">
                        <div class="chromatogram-header">
                            <h4 class="chromatogram-title">Chromatogram View</h4>
                            <div class="chromatogram-meta">Showing a middle region of the read</div>
                        </div>
                        <div class="chromatogram-viewer">
                            <div class="chromatogram-canvas-container">
                                <img src="data:image/png;base64,{result["chromatogram_img"]}"
                                     alt="Chromatogram for {filename}"
                                     class="chromatogram-image">
                            </div>
                        </div>
                    </div>
"""

        html += trace_caption

        # Add full sequence
        sequence = result.get("sequence", "N/A")
        if sequence and sequence != "N/A":
            html += f"""
                    <!-- Full Sequence -->
                    <h4 style="margin-top: 1.5rem;">Full Sequence ({len(sequence)} bp)</h4>
                    <div class="sequence-display">{sequence}</div>
"""

        html += """
                </div>
            </div>
"""

    html += """
        </div>
    </main>

    <!-- Footer with Help -->
    <footer class="report-footer">
        <div class="help-section">
            <h3>Understanding Quality Control</h3>

            <h4>What are Phred Quality Scores?</h4>
            <p>Phred quality scores indicate the confidence in each base call. Q20 means 99% accuracy (1 in 100 chance of error), Q30 means 99.9% accuracy (1 in 1000 chance of error).</p>

            <h4>Why do some sequences fail?</h4>
            <ul>
                <li><strong>Too short:</strong> A short sequence may not provide enough information for species identification</li>
                <li><strong>Low quality:</strong> Poor chromatogram peaks can lead to incorrect base calls</li>
                <li><strong>Contamination:</strong> Mixed signals from multiple DNA sources</li>
                <li><strong>Degraded DNA:</strong> Old or improperly stored samples</li>
            </ul>

            <h4>How to improve sequence quality</h4>
            <ol>
                <li>Ensure DNA is fresh and properly stored (-20°C or -80°C)</li>
                <li>Use high-quality primers designed for your target region</li>
                <li>Optimize PCR conditions (annealing temperature, cycle number)</li>
                <li>Clean PCR products before sequencing (remove primers and dNTPs)</li>
                <li>Request re-sequencing for failed samples</li>
            </ol>

            <h4>What does the chromatogram show?</h4>
            <p>The chromatogram displays raw fluorescence signals from the sequencer. Clean, sharp peaks with good separation indicate high-quality sequence data. Overlapping peaks or noisy baselines suggest quality issues.</p>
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


def sample_summary(sheet, read_names):
    """One entry per sample: every sample in the sheet plus any sample seen only in read files."""
    reads = {}
    for name in read_names:
        parsed = parse_read_name(name)
        sample = parsed[0] if parsed else Path(name).stem
        reads.setdefault(sample, []).append(name)
    names = list(sheet) if sheet else []
    names += [s for s in sorted(reads) if s not in names]
    return [
        {
            "sample": s,
            "primer_set": sheet.get(s) if sheet else None,
            "reads": sorted(reads.get(s, [])),
            "status": "reads found" if reads.get(s) else "no reads found",
        }
        for s in names
    ]


def main():
    """Main QC function"""
    # Parse arguments
    parser = argparse.ArgumentParser(
        description="Quality Control for Sanger Chromatograms",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python3 modules/quality_control/qc_chromatograms.py data/my_sequences/ results/qc
  python3 modules/quality_control/qc_chromatograms.py data/my_sequences/ results/qc --trace-examples data/trace_examples.tsv
        """,
    )
    parser.add_argument("input_dir", type=str, help="Directory containing .ab1 files")
    parser.add_argument(
        "output_dir",
        type=str,
        nargs="?",
        default="results",
        help="Output directory for results (default: results/)",
    )
    parser.add_argument(
        "--trace-examples",
        type=str,
        default=None,
        help="TSV listing trace problem examples "
        "(columns: read, problem, start, end, note; "
        "default: data/trace_examples.tsv in the repository)",
    )
    parser.add_argument(
        "--sample-sheet",
        type=str,
        default=None,
        help="TSV with the primer set of each sample (columns: sample, primer_set); "
        "without it, reads are trimmed by quality only",
    )
    parser.add_argument(
        "--primers",
        type=str,
        default=str(Path(__file__).parent.parent.parent / "data" / "primer_sequences.tsv"),
        help="TSV of primer sequences (default: data/primer_sequences.tsv)",
    )

    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Header
    print_header("DNA BARCODING QUALITY CONTROL")
    print_info("Analyzing Sanger chromatograms (.ab1 files)", indent=False)
    print_info(f"Input: {input_dir}", indent=False)
    print_info(f"Output: {output_dir}", indent=False)

    # Step 1: Find files
    print_step(1, 3, "Finding chromatogram files")
    ab1_files = list(input_dir.glob("*.ab1"))

    if not ab1_files:
        print(f"\nERROR: No .ab1 files found in {input_dir}")
        print("Please check that your chromatogram files are in the correct directory.")
        sys.exit(1)

    # Sort files to group forward/reverse pairs together
    def sort_key(filepath):
        stem = filepath.stem
        parts = stem.rsplit("_", 1)
        if len(parts) == 2:
            sample_name, direction = parts
            return (sample_name, direction)
        return (stem, "")

    ab1_files = sorted(ab1_files, key=sort_key)

    # Primer set of each sample, from the sample sheet (none: quality trimming only)
    primers = load_primers(args.primers)
    try:
        sheet = load_sample_sheet(args.sample_sheet, [f.name for f in ab1_files], primers)
    except SampleSheetError as e:
        print(f"\nERROR: {e}")
        sys.exit(1)
    if sheet is None:
        print_info("No sample sheet found: reads are trimmed by quality only, no primer is cut.", indent=False)
    print_success(f"Found {len(ab1_files)} chromatogram files")
    for f in ab1_files:
        print_info(f"• {f.name}")

    # Step 2: Analyze each file
    print_step(2, 3, "Analyzing chromatograms")
    print_info("Checking sequence quality...")

    results = []
    passed_sequences = []

    for i, ab1_file in enumerate(ab1_files, 1):
        print_info(f"[{i}/{len(ab1_files)}] {ab1_file.name}...", indent=True)
        parsed = parse_read_name(ab1_file.name)
        primer_set = sheet.get(parsed[0]) if (sheet and parsed) else None
        result = analyze_chromatogram(
            ab1_file, output_dir=output_dir, primer_set=primer_set, primers=primers
        )
        results.append(result)

        # Save passed sequences to FASTA (trimmed and cut before the opposite primer)
        if result["qc_status"] == "PASS" and "trimmed_sequence" in result:
            passed_sequences.append(
                {
                    "header": fasta_header(
                        ab1_file.stem, result["q20_written"], result["trim_start"], result
                    ),
                    "seq": result["trimmed_sequence"],
                }
            )
            # Log with trimming info
            trim_info = ""
            if result["bases_trimmed"] > 0:
                trim_info = f", trimmed {result['bases_trimmed']}bp from ends"
            print_info(
                f"    ✓ PASSED (length: {result['trimmed_length']} bp{trim_info}, avg quality: {result['avg_quality']:.1f})",
                indent=True,
            )
        else:
            print_info(
                f"    ✗ FAILED ({result.get('fail_reason', 'Unknown reason')})",
                indent=True,
            )

    # Show trimming summary
    total_trimmed = sum(
        r.get("bases_trimmed", 0) for r in results if r["qc_status"] == "PASS"
    )
    if total_trimmed > 0:
        print_info("")
        print_info("📋 End Trimming Summary:", indent=False)
        print_info(
            "   Low-quality bases were trimmed from sequence ends.", indent=False
        )
        print_info(
            "   This is normal for Sanger sequencing (quality drops at 3' end).",
            indent=False,
        )
        print_info(f"   Total bases trimmed: {total_trimmed} bp", indent=False)
        print_info("")

    # Step 3: Generate outputs
    print_step(3, 3, "Generating reports")

    # HTML report
    html_file = output_dir / "qc_report.html"
    print_info("Creating HTML report with chromatogram visualizations...")
    trace_examples_path = (
        Path(args.trace_examples)
        if args.trace_examples
        else Path(__file__).parent.parent.parent / "data" / "trace_examples.tsv"
    )
    trace_panels = build_trace_panels(trace_examples_path, input_dir)
    samples = sample_summary(sheet, [f.name for f in ab1_files])
    generate_html_report(
        results, html_file, trace_panels=trace_panels, samples=samples, sheet_used=sheet is not None
    )
    print_success(f"HTML report: {html_file}")

    # JSON report
    json_file = output_dir / "qc_results.json"
    with open(json_file, "w") as f:
        json.dump(results, f, indent=2)
    print_success(f"JSON data: {json_file}")
    samples_file = output_dir / "qc_samples.json"
    samples_file.write_text(json.dumps(samples, indent=2))
    print_success(f"Samples: {samples_file}")

    # FASTA file for passed sequences
    if passed_sequences:
        fasta_file = output_dir / "passed_sequences.fasta"
        with open(fasta_file, "w") as f:
            for seq in passed_sequences:
                f.write(f"{seq['header']}\n{seq['seq']}\n")
        print_success(f"Passed sequences: {fasta_file}")

    # Final Summary
    passed = sum(1 for r in results if r["qc_status"] == "PASS")
    failed = sum(1 for r in results if r["qc_status"] == "FAIL")
    errors = sum(1 for r in results if r["qc_status"] == "ERROR")

    print_header("QUALITY CONTROL COMPLETE")
    print_info(f"Total sequences analyzed: {len(results)}", indent=False)
    print_info(f"✓ Passed QC: {passed} sequences", indent=False)
    print_info(f"✗ Failed QC: {failed} sequences", indent=False)
    if errors > 0:
        print_info(f"⚠ Errors: {errors} sequences", indent=False)

    print("\n" + "=" * 70)
    print("  NEXT STEPS:")
    print("=" * 70)
    print_info("1. Open the HTML report to view detailed results:", indent=False)
    print_info(f"   {html_file.resolve()}", indent=False)
    print_info("", indent=False)
    print_info("2. Passed sequences are ready for alignment:", indent=False)
    if passed_sequences:
        print_info(f"   {fasta_file.resolve()}", indent=False)
    else:
        print_info("   (No sequences passed QC)", indent=False)
    print("=" * 70 + "\n")


if __name__ == "__main__":
    main()
