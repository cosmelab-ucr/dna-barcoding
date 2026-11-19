#!/bin/bash
# DNA Barcoding Analysis - Simple Workflow (Codespaces Version)
# Run one step:        ./run-analysis.sh qc | frame | consensus | align | blast | zip
# Run all six steps:   ./run-analysis.sh

set -e

# Suppress Python deprecation warnings (BioPython pairwise2)
export PYTHONWARNINGS="ignore::DeprecationWarning"

OUTPUT_DIR="results"
STEP="${1:-all}"

case "$STEP" in
  all | qc | frame | consensus | align | blast | zip) ;;
  *)
    echo "✗ Unknown step: $STEP. Use qc, frame, consensus, align, blast or zip (or nothing for all six)."
    exit 1
    ;;
esac

# true when this run includes the step
run() { [ "$STEP" = all ] || [ "$STEP" = "$1" ]; }

# Stop with one sentence when the input of a step is missing
need() {
  if [ ! -s "$1" ]; then
    echo "✗ $1 not found. Run ./run-analysis.sh $2 first."
    exit 1
  fi
}

# Create output directories automatically
mkdir -p $OUTPUT_DIR/{qc,frame,consensus,alignment,blast}

# Start logging
LOG_FILE="$OUTPUT_DIR/analysis.log"
exec > >(tee -a "$LOG_FILE") 2>&1
echo "=== Analysis Started: $STEP ==="
echo "☁️  Environment: GitHub Codespaces"
echo "📝 Log file: $LOG_FILE"
echo ""

if [ "$STEP" = all ]; then
  # Show beautiful welcome banner using Rich
  python3 modules/show_welcome.py --welcome
fi

if run qc; then
  # Show Step 1 banner
  python3 modules/show_welcome.py --step 1

  # Remove reads passed by an earlier run
  rm -f $OUTPUT_DIR/qc/passed_sequences.fasta

  python3 modules/quality_control/qc_chromatograms.py \
    data/class_reads/ \
    $OUTPUT_DIR/qc/ \
    --trace-examples data/trace_examples.tsv

  echo "✓ Step 1 complete! Open: $OUTPUT_DIR/qc/qc_report.html"
fi

if run frame; then
  need $OUTPUT_DIR/qc/passed_sequences.fasta qc

  # Show Step 2 banner
  python3 modules/show_welcome.py --step 2

  python3 modules/reading_frame/check_frame.py \
    $OUTPUT_DIR/qc/passed_sequences.fasta \
    $OUTPUT_DIR/frame/

  echo "✓ Step 2 complete! Open: $OUTPUT_DIR/frame/frame_report.html"
fi

if run consensus; then
  need $OUTPUT_DIR/qc/passed_sequences.fasta qc

  # Show Step 3 banner
  python3 modules/show_welcome.py --step 3

  python3 -W ignore::DeprecationWarning modules/consensus/create_consensus.py \
    $OUTPUT_DIR/qc/passed_sequences.fasta \
    $OUTPUT_DIR/consensus/ \
    --pairs-only 2>&1 | grep -v "BiopythonDeprecationWarning\|Bio.pairwise2\|warnings.warn"
  [ "${PIPESTATUS[0]}" -eq 0 ] || exit 1

  echo "✓ Step 3 complete! Open: $OUTPUT_DIR/consensus/consensus_report.html"
fi

if run align; then
  need $OUTPUT_DIR/consensus/consensus_sequences.fasta consensus

  # Show Step 4 banner
  python3 modules/show_welcome.py --step 4

  # Alignment: your consensus sequences plus the reference sequences
  python3 modules/alignment/align_sequences.py \
    $OUTPUT_DIR/consensus/consensus_sequences.fasta \
    $OUTPUT_DIR/alignment/ \
    --references data/reference_sequences/socal_mosquitoes.fasta

  echo "✓ Step 4 complete! Open: $OUTPUT_DIR/alignment/alignment_report.html"
fi

if run blast; then
  need $OUTPUT_DIR/consensus/consensus_sequences.fasta consensus

  # Show Step 5 banner
  python3 modules/show_welcome.py --step 5

  python3 modules/identification/identify_species.py \
    $OUTPUT_DIR/consensus/consensus_sequences.fasta \
    $OUTPUT_DIR/blast/

  echo "✓ Step 5 complete! Open: $OUTPUT_DIR/blast/blast_report.html"
fi

# Step 6: everything in results/ plus a README.txt, in one zip to download
if run zip; then
  need $OUTPUT_DIR/qc/qc_report.html qc

  ZIP_FILE="dna-barcoding-results.zip"
  python3 - "$ZIP_FILE" "$OUTPUT_DIR" <<'PY'
import re
import sys
import zipfile
from pathlib import Path

zip_file, results = sys.argv[1], Path(sys.argv[2])
readme = """DNA Barcoding results, ENTM201L

Unzip this folder, then double click a report to open it in your web browser.
Every report opens without internet.

results/qc/qc_report.html                 Step 1: the quality of each read, with its trace
results/frame/frame_report.html           Step 2: the reading frame and stop codons
results/consensus/consensus_report.html   Step 3: forward and reverse reads joined into one sequence
results/alignment/alignment_report.html   Step 4: your sequences next to known species
results/blast/blast_report.html           Step 5: BLAST hits, which species it is
results/analysis.log                      everything the terminal printed

A report is missing if its step was not run.
"""
with zipfile.ZipFile(zip_file, "w", zipfile.ZIP_DEFLATED) as z:
    z.writestr("README.txt", readme)
    for f in sorted(results.rglob("*")):
        if f.name == "analysis.log":
            # the log on disk is cleaned at the end of the run; clean this copy now
            z.writestr(f.as_posix(), re.sub(r"\x1b\[[0-9;]*m", "", f.read_text(errors="replace")))
        elif f.is_file():
            z.write(f, f.as_posix())
PY
  echo ""
  echo "✓ Step 6 complete! $ZIP_FILE is in the file list on the left."
  echo "  Right-click it and choose Download, then unzip it on your computer."
fi

# After step 6, so the banner is the last step output
if [ "$STEP" = all ]; then
  # Show completion banner using Rich
  python3 modules/show_welcome.py --complete

  echo ""
  echo "Your results are in: $OUTPUT_DIR/"
  echo ""
  echo "  qc/          - Quality control report"
  echo "  frame/       - Reading frame check"
  echo "  consensus/   - Consensus sequences"
  echo "  alignment/   - Sequence alignment"
  echo "  blast/       - Species identification"
  echo "  dna-barcoding-results.zip - all of it, to download"
  echo ""
fi

echo "=== Analysis Completed: $STEP ==="

# Clean ANSI color codes from log file for readability in text editors
sed 's/\x1b\[[0-9;]*m//g' "$LOG_FILE" > "${LOG_FILE}.clean" && mv "${LOG_FILE}.clean" "$LOG_FILE"
echo "Log saved to: $LOG_FILE"
