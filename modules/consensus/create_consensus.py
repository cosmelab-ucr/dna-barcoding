#!/usr/bin/env python3
"""
Create one sequence per sample from its forward and reverse reads.

The reverse read is reverse complemented and aligned to the forward read. If the two reads
overlap enough and agree, they are joined into one sequence (a consensus); where they disagree,
the IUPAC code for both bases is written. If they do not agree, or a sample has only one read
that passed QC, the sample keeps one read, labeled "single read".

Input: passed_sequences.fasta from quality control (its headers carry each read's primer fields)
Output: consensus_sequences.fasta and consensus_report.html
"""

import sys
import argparse
import html as html_lib
import re
import warnings
from pathlib import Path
from datetime import datetime

# Suppress ALL BioPython deprecation warnings before any Bio imports
# pairwise2 shows warning on import, not on use
warnings.filterwarnings("ignore", category=DeprecationWarning)

from Bio import SeqIO  # noqa: E402
from Bio.Seq import Seq  # noqa: E402
from Bio.SeqRecord import SeqRecord  # noqa: E402
from Bio import pairwise2  # noqa: E402

# Add parent directory to path to import Rich utilities and the primer helpers
sys.path.insert(0, str(Path(__file__).parent.parent))
from rich_utils import SCRIPT_NAME, print_header, print_step, print_success, print_info, print_error  # noqa: E402
from primers.primers import IUPAC, parse_read_name  # noqa: E402

# ============================================================================
# SETTINGS (program choices, shown in the report)
# ============================================================================
# Two reads are joined only if they overlap by at least MIN_OVERLAP bases. 100 is the shortest
# read QC keeps (qc_chromatograms.py, trim_low_quality_ends).
MIN_OVERLAP = 100
# ...and if at least MIN_IDENTITY percent of the overlap agrees. Two good Sanger reads of one PCR
# product differ only by sequencing errors, far less than 5%; different mosquito species differ
# by more than that in COI.
MIN_IDENTITY = 95

# Alignment scores: match, mismatch, gap open, gap extend (the existing course values).
# End gaps are free, so the read ends that stick out past the other read are not penalized.
ALIGN_SCORES = (2, -1, -2, -1)

# The bases each letter stands for: A, C, G, T plus the IUPAC codes of the primer module
BASES = {b: set(b) for b in "ACGT"}
BASES.update({code: set(bases) for code, bases in IUPAC.items()})
CODE_FOR = {frozenset(bases): code for code, bases in BASES.items()}


# ============================================================================
# READ HEADERS
# ============================================================================
def parse_qc_header(description):
    """Primer fields of a passed read from its QC FASTA header (contracts/data-files.md).

    Older headers carry only the read name: their reads were trimmed without a sample sheet.
    """
    fields = dict(re.findall(r"(\w+)=(\S+)", description))

    def number(key):
        value = fields.get(key)
        return int(value) if value not in (None, "none") else None

    primer_set = fields.get("primer_set")
    return {
        "q20": number("q20"),
        "primer_set": None if primer_set in (None, "none") else primer_set,
        "primer_status": fields.get("primer", "no_sample_sheet").replace("_", " "),
        "trim_start": number("trim_start"),
        "cut_end": number("cut_end"),
    }


# ============================================================================
# JOINING TWO READS
# ============================================================================
def overlap_identity(aln_f, aln_r):
    """(overlap, identity % rounded to one decimal) of two aligned reads, for display."""
    overlap, matches = overlap_matches(aln_f, aln_r)
    return overlap, (round(100 * matches / overlap, 1) if overlap else 0.0)


def joins(overlap, matches):
    """The merge rule, on exact counts: the identity shown is rounded, the rule is not."""
    return overlap >= MIN_OVERLAP and 100 * matches >= MIN_IDENTITY * overlap


def overlap_matches(aln_f, aln_r):
    """(overlap, matching columns) of two aligned reads.

    The overlap runs from the first to the last column where both reads have a base, so read
    ends that stick out are not counted. Inside it every column counts; a gap is a difference,
    and two letters match when the bases they stand for share a base (N matches any base).
    """
    both = [i for i, (a, b) in enumerate(zip(aln_f, aln_r)) if a != "-" and b != "-"]
    if not both:
        return 0, 0
    first, last = both[0], both[-1]
    matches = sum(
        1
        for a, b in zip(aln_f[first:last + 1], aln_r[first:last + 1])
        if a != "-" and b != "-" and BASES.get(a, set()) & BASES.get(b, set())
    )
    return last - first + 1, matches


def iupac_merge(a, b):
    """One letter for two base calls: the IUPAC code of both bases when they differ."""
    if a == b:
        return a
    return CODE_FOR[frozenset(BASES[a] | BASES[b])]


def merge_letter(a, b):
    """(letter, new ambiguity code?) for one column of the overlap."""
    if a == "-":
        return b, False
    if b == "-":
        return a, False
    shared = BASES.get(a, set()) & BASES.get(b, set())
    if shared:
        return CODE_FOR[frozenset(shared)], False   # e.g. N and A give A
    return iupac_merge(a, b), True                   # e.g. A and G give R


def single_read(sample, seq, direction, info, **extra):
    """A sample that keeps one read: the reverse read is reverse complemented."""
    seq = seq.upper()
    if direction == "R":
        seq = str(Seq(seq).reverse_complement())
    source = {"F": "single read (forward)", "R": "single read (reverse)"}.get(direction, "single read")
    primer_end = {"F": "end", "R": "start"}.get(direction) if info.get("cut_end") is not None else None
    result = {
        "sample": sample,
        "sequence": seq,
        "source": source,
        "overlap": None,
        "identity": None,
        "rejected_pair": False,
        "ambiguity_codes": 0,
        "ends_from_primer": primer_end or "none",
        "reads": {direction or "?": info},
        "alignment": None,
    }
    result.update(extra)
    return result


def merge_pair(sample, f_seq, r_seq_raw, f_info, r_info):
    """Join a forward read and a reverse read (as sequenced) into one sequence, or keep one read.

    Where a read's end was cut at a primer, the sequence ends there (spec FR-006): bases of the
    other read beyond it are primer or outside the barcode, so they are dropped.
    """
    f_seq = f_seq.upper()
    r_seq = str(Seq(r_seq_raw.upper()).reverse_complement())
    alignment = pairwise2.align.globalms(
        f_seq, r_seq, *ALIGN_SCORES, penalize_end_gaps=False, one_alignment_only=True
    )[0]
    aln_f, aln_r = alignment.seqA, alignment.seqB
    overlap, identity = overlap_identity(aln_f, aln_r)

    if not joins(*overlap_matches(aln_f, aln_r)):
        # Not joined: keep the read with more good bases (Q20 or more), the forward read on a tie
        f_good = f_info["q20"] if f_info.get("q20") is not None else len(f_seq)
        r_good = r_info["q20"] if r_info.get("q20") is not None else len(r_seq)
        if r_good > f_good:
            keep = single_read(sample, r_seq_raw, "R", r_info)
        else:
            keep = single_read(sample, f_seq, "F", f_info)
        keep.update(
            overlap=overlap,
            identity=identity,
            rejected_pair=True,
            reads={"F": f_info, "R": r_info},
            alignment=(aln_f, aln_r),
        )
        return keep

    start, end = 0, len(aln_f) - 1
    f_cols = [i for i, a in enumerate(aln_f) if a != "-"]
    r_cols = [i for i, b in enumerate(aln_r) if b != "-"]
    if f_info.get("cut_end") is not None:
        end = f_cols[-1]       # the forward read was cut before the reverse primer
    if r_info.get("cut_end") is not None:
        start = r_cols[0]      # the reverse read was cut before the forward primer
    ends = {
        (False, False): "none",
        (True, False): "start",
        (False, True): "end",
        (True, True): "both",
    }[(r_info.get("cut_end") is not None, f_info.get("cut_end") is not None)]

    letters, codes = [], 0
    for a, b in zip(aln_f[start:end + 1], aln_r[start:end + 1]):
        letter, new_code = merge_letter(a, b)
        if letter != "-":
            letters.append(letter)
        codes += new_code

    return {
        "sample": sample,
        "sequence": "".join(letters),
        "source": "merged",
        "overlap": overlap,
        "identity": identity,
        "rejected_pair": False,
        "ambiguity_codes": codes,
        "ends_from_primer": ends,
        "reads": {"F": f_info, "R": r_info},
        "alignment": (aln_f, aln_r),
    }


def fasta_description(result):
    """Description written after the sample name in consensus_sequences.fasta."""
    if result["source"] == "merged":
        return f"merged identity={result['identity']:.1f}%"
    return result["source"]


# ============================================================================
# PAIRING
# ============================================================================
def pair_reads(records):
    """{sample: {"F": record, "R": record}} from read names, plus records with no F or R."""
    pairs, unpaired = {}, []
    for record in records:
        parsed = parse_read_name(record.id)
        if parsed is None:
            unpaired.append(record)
            continue
        sample, direction = parsed
        pairs.setdefault(sample, {})[direction] = record
    return pairs, unpaired


def sample_result(sample, reads):
    """The sequence of one sample from its passed reads."""
    infos = {d: dict(parse_qc_header(r.description), read=r.id) for d, r in reads.items()}
    if "F" in reads and "R" in reads:
        return merge_pair(sample, str(reads["F"].seq), str(reads["R"].seq), infos["F"], infos["R"])
    direction = "F" if "F" in reads else "R"
    return single_read(sample, str(reads[direction].seq), direction, infos[direction])


# ============================================================================
# REPORT
# ============================================================================
def blocks(seq, size=80):
    return "\n".join(seq[i:i + size] for i in range(0, len(seq), size))


def alignment_html(aln_f, aln_r):
    """Forward and reverse-complement reads one above the other, in blocks of 80 columns."""
    out = ""
    for i in range(0, len(aln_f), 80):
        a, b = aln_f[i:i + 80], aln_r[i:i + 80]
        marks = "".join(
            " " if x == "-" or y == "-" else "|" if BASES.get(x, set()) & BASES.get(y, set()) else "x"
            for x, y in zip(a, b)
        )
        out += f"""
                            <div style="margin-bottom: 1.5rem; line-height: 1.2;">
                                <div style="color: var(--cyan); font-weight: 600; margin: 0;">Forward  {i + 1:5d}  {a}</div>
                                <div style="color: var(--text-secondary); margin: 0.1rem 0;">                {marks}</div>
                                <div style="color: var(--purple); font-weight: 600; margin: 0;">Rev-Comp {i + 1:5d}  {b}</div>
                            </div>"""
    return out


def read_rows(result):
    rows = ""
    for direction, info in sorted(result["reads"].items()):
        cut = info.get("cut_end")
        rows += f"""
                            <tr>
                                <td><code>{html_lib.escape(info.get("read", ""))}</code></td>
                                <td>{"forward" if direction == "F" else "reverse"}</td>
                                <td>{info.get("primer_set") or "none"}</td>
                                <td>{info.get("primer_status")}</td>
                                <td>{"" if cut is None else f"after base {cut}"}</td>
                                <td>{"" if info.get("q20") is None else info["q20"]}</td>
                            </tr>"""
    return rows


ENDS_TEXT = {
    "none": "no end set by a primer",
    "start": "start set by the forward primer",
    "end": "end set by the reverse primer",
    "both": "both ends set by the primers",
}


def generate_html_report(output_dir, results):
    """consensus_report.html: one section per sample, plus the settings used."""
    html_file = output_dir / "consensus_report.html"
    project_root = Path(__file__).parent.parent.parent
    css = "\n".join(
        (project_root / f"modules/styles/{name}.css").read_text()
        for name in ("base", "components", "reports")
    )

    merged = sum(r["source"] == "merged" for r in results)
    single = len(results) - merged
    rejected = sum(r["rejected_pair"] for r in results)

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Consensus Sequences Report - DNA Barcoding</title>
    <style>
{css}
    </style>
</head>
<body>
    <header class="report-header">
        <h1>🧬 Consensus Sequences Report</h1>
        <div class="progress-badge">Step 3 of 7</div>
        <div class="report-date">Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</div>
    </header>

    <section class="summary-dashboard">
        <div class="metric-card metric-primary">
            <div class="metric-value">{len(results)}</div>
            <div class="metric-label">Samples with a sequence</div>
            <div class="metric-icon">📊</div>
        </div>
        <div class="metric-card metric-success">
            <div class="metric-value">{merged}</div>
            <div class="metric-label">Merged (F+R)</div>
            <div class="metric-icon">✓</div>
        </div>
        <div class="metric-card metric-{"warning" if single else "success"}">
            <div class="metric-value">{single}</div>
            <div class="metric-label">Single read</div>
            <div class="metric-icon">{"⚠" if single else "✓"}</div>
        </div>
        <div class="metric-card metric-{"warning" if rejected else "success"}">
            <div class="metric-value">{rejected}</div>
            <div class="metric-label">Pairs not joined</div>
            <div class="metric-icon">{"⚠" if rejected else "✓"}</div>
        </div>
    </section>

    <main class="report-content">
        <div class="content-section">
            <div class="info-box info-tip" style="margin-bottom: 2rem;">
                <h3 style="margin-top: 0;">📖 How each sequence is made</h3>
                <ol>
                    <li>The reverse read is reverse complemented and aligned to the forward read.
                    Read ends that stick out past the other read are not penalized.</li>
                    <li>The two reads are joined only if they overlap by at least
                    <strong>{MIN_OVERLAP} bases</strong> (<code>MIN_OVERLAP</code>, the shortest read
                    QC keeps) and at least <strong>{MIN_IDENTITY}%</strong> of the overlap agrees
                    (<code>MIN_IDENTITY</code>: two reads of one PCR product differ only by sequencing
                    errors, different mosquito species differ by more). N agrees with any base.</li>
                    <li>Where the joined reads disagree, the IUPAC code for both bases is written
                    (for example R for A or G), and counted as an ambiguity code.</li>
                    <li>Where a read was cut at the opposite primer in QC, the sequence ends there:
                    bases of the other read past that point are dropped.</li>
                    <li>If the reads are not joined, the sample keeps the read with more Q20 bases
                    (the forward read on a tie). A sample with one passed read keeps that read.
                    Both are labeled <strong>single read</strong>.</li>
                </ol>
                <p>Both settings are program choices, set at the top of
                <code>modules/consensus/create_consensus.py</code>.</p>
            </div>

            <h2>Samples</h2>
            <p class="text-secondary"><strong>👇 Click a sample</strong> to see its reads, the alignment and the sequence used next.</p>
"""

    for n, r in enumerate(sorted(results, key=lambda x: x["sample"])):
        badge = "badge-success" if r["source"] == "merged" else "badge-warning"
        details = ""
        if r["overlap"] is not None:
            details += f"Overlap {r['overlap']} bases, {r['identity']:.1f}% identity. "
        if r["rejected_pair"]:
            details += (
                f"The reads were <strong>not joined</strong> (needs {MIN_OVERLAP} bases and "
                f"{MIN_IDENTITY}%), so the sample keeps one read. "
            )
        if r["source"] == "merged":
            details += f"{r['ambiguity_codes']} ambiguity code(s). "
        details += ENDS_TEXT[r["ends_from_primer"]].capitalize() + "."
        aln = ""
        if r["alignment"]:
            aln = f"""
                    <div class="sequence-box" style="background: var(--bg-purple-light); border-left: 3px solid var(--purple);">
                        <div class="sequence-header">Forward vs reverse complement (| agree, x differ)</div>
                        <div class="sequence-content">{alignment_html(*r["alignment"])}</div>
                    </div>"""
        html += f"""
            <div class="collapsible-section section-consensus{" expanded" if n == 0 else ""}">
                <button class="collapsible-toggle" onclick="this.parentElement.classList.toggle('expanded')" style="cursor: pointer;">
                    <span class="toggle-icon">▶</span>
                    <strong>{html_lib.escape(r["sample"])}</strong>
                    <span class="badge badge-success">{len(r["sequence"])} bp</span>
                    <span class="badge {badge}">{r["source"]}</span>
                </button>
                <div class="collapsible-content">
                    <table class="data-table" style="margin-bottom: 1rem;">
                        <thead><tr><th>Read</th><th>Direction</th><th>Primer set</th><th>Primer</th><th>Cut</th><th>Q20 bases</th></tr></thead>
                        <tbody>{read_rows(r)}
                        </tbody>
                    </table>
                    <p>{details}</p>
{aln}
                    <div class="sequence-box" style="background: var(--bg-green-light); border-left: 3px solid var(--green); margin-top: 1rem;">
                        <div class="sequence-header">✓ Sequence used for the next steps ({r["source"]})</div>
                        <div class="sequence-content" style="color: var(--green); font-weight: 600;">{blocks(r["sequence"])}</div>
                    </div>
                </div>
            </div>
"""

    html += """
        </div>
    </main>
    <footer class="report-footer">
        <div class="help-section">
            <h3>Why join two reads?</h3>
            <p>Sanger sequencing reads one strand at a time, and each read is weakest at its ends.
            Reading both strands lets the two reads check each other, and together they cover more
            of the barcode. A single read is still used, but it has not been checked by a second read.</p>
        </div>
    </footer>
</body>
</html>
"""
    html_file.write_text(html)
    return html_file


# ============================================================================
# MAIN
# ============================================================================
def main():
    parser = argparse.ArgumentParser(
        description="Create one sequence per sample from its forward and reverse reads",
        epilog="Example:\n  python3 modules/consensus/create_consensus.py results/qc/passed_sequences.fasta results/consensus",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("input_fasta", type=Path, help="Input FASTA file with passed sequences from QC")
    parser.add_argument(
        "output_dir",
        type=Path,
        nargs="?",
        default=Path("results/consensus"),
        help="Output directory for consensus sequences (default: results/consensus)",
    )
    parser.add_argument(
        "--pairs-only",
        action="store_true",
        help="Only write samples whose two reads were joined",
    )
    args = parser.parse_args()

    if not args.input_fasta.exists():
        print_error(f"No passed reads found. Run {SCRIPT_NAME} qc first.")
        return 1

    args.output_dir.mkdir(parents=True, exist_ok=True)

    print_header("CONSENSUS SEQUENCE GENERATION")
    print_info(f"Input: {args.input_fasta}", indent=False)
    print_info(f"Output: {args.output_dir}", indent=False)

    print_step(1, 3, "Reading sequences from QC")
    records = list(SeqIO.parse(args.input_fasta, "fasta"))
    print_success(f"Found {len(records)} sequences")

    print_step(2, 3, "Pairing forward and reverse reads")
    pairs, unpaired = pair_reads(records)
    for record in unpaired:
        print_info(f"⚠ {record.id}: no F or R in the read name, kept as a single read")

    print_step(3, 3, "Joining the reads of each sample")
    results = []
    for sample in sorted(pairs):
        r = sample_result(sample, pairs[sample])
        if args.pairs_only and r["source"] != "merged":
            print_info(f"✗ {sample}: {r['source']}, left out (--pairs-only)")
            continue
        results.append(r)
        print_info(f"{'✓' if r['source'] == 'merged' else '⚠'} {sample}: {fasta_description(r)} ({len(r['sequence'])} bp)")
    if not args.pairs_only:
        for record in unpaired:
            results.append(
                single_read(record.id, str(record.seq), None, dict(parse_qc_header(record.description), read=record.id))
            )

    output_fasta = args.output_dir / "consensus_sequences.fasta"
    SeqIO.write(
        [SeqRecord(Seq(r["sequence"]), id=r["sample"], description=fasta_description(r)) for r in results],
        output_fasta,
        "fasta",
    )
    print_success(f"Consensus sequences: {output_fasta}")

    html_file = generate_html_report(args.output_dir, results)
    print_success(f"HTML report: {html_file}")

    merged = sum(r["source"] == "merged" for r in results)
    print_header("CONSENSUS GENERATION COMPLETE")
    print_info(f"Samples with a sequence: {len(results)}", indent=False)
    print_info(f"✓ Merged (F+R): {merged}", indent=False)
    print_info(f"⚠ Single read: {len(results) - merged}", indent=False)

    print("\n" + "=" * 70)
    print("  NEXT STEPS:")
    print("=" * 70)
    print_info("1. View the consensus report:", indent=False)
    print_info(f"   {html_file}", indent=False)
    print_info("", indent=False)
    print_info("2. Use consensus sequences for alignment:", indent=False)
    print_info(f"   {output_fasta}", indent=False)
    print("=" * 70 + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
