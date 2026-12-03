#!/bin/bash
# DNA Barcoding Analysis - Simple Workflow (Codespaces Version)
# Run one step:          ./run-analysis.sh qc | frame | consensus | align | blast | tree | zip
# Run all seven steps:   ./run-analysis.sh
#
# This analyzes last year's class reads (data/class_reads). ./lab10-analysis.sh runs the same
# steps on the fall 2026 reads by setting the five settings below; students never set them.

set -e

# Suppress Python deprecation warnings (BioPython pairwise2)
export PYTHONWARNINGS="ignore::DeprecationWarning"

# Settings (defaults: last year's class reads, Lab 9)
READS_DIR="${READS_DIR:-data/class_reads}"
SAMPLE_SHEET="${SAMPLE_SHEET:-$READS_DIR/primers.tsv}"
OUTPUT_DIR="${OUTPUT_DIR:-results}"
ZIP_FILE="${ZIP_FILE:-dna-barcoding-results.zip}"
SCRIPT_NAME="${SCRIPT_NAME:-./run-analysis.sh}"
export SCRIPT_NAME   # the Python steps name this script in their messages

STEP="${1:-all}"

case "$STEP" in
  all | qc | frame | consensus | align | blast | tree | zip) ;;
  *)
    echo "✗ Unknown step: $STEP. Use qc, frame, consensus, align, blast, tree or zip (or nothing for all seven)."
    exit 1
    ;;
esac

# Clock lines in Dracula purple (#bd93f9); the log copy loses the color codes at the end.
# Times are shown in California time, where the class is.
PURPLE=$'\033[1;38;2;189;147;249m'
RESET=$'\033[0m'
now() { TZ=America/Los_Angeles date '+%H:%M:%S %Z'; }
took() { local s=$(( $(date +%s) - $1 )); printf '%dm %02ds' $((s / 60)) $((s % 60)); }
RUN_START=$(date +%s)
STEP_START=$RUN_START

# true when this run includes the step; starts that step's clock
run() {
  if [ "$STEP" = all ] || [ "$STEP" = "$1" ]; then
    STEP_START=$(date +%s)
    return 0
  fi
  return 1
}

# Stop with one sentence when the input of a step is missing
need() {
  if [ ! -s "$1" ]; then
    echo "✗ $1 not found. Run $SCRIPT_NAME $2 first."
    exit 1
  fi
}

# Create output directories automatically
mkdir -p $OUTPUT_DIR/{qc,frame,consensus,alignment,blast,tree}

# Start logging
LOG_FILE="$OUTPUT_DIR/analysis.log"
exec > >(tee -a "$LOG_FILE") 2>&1
echo "${PURPLE}=== Analysis Started: $STEP at $(now) ===${RESET}"
echo "☁️  Environment: GitHub Codespaces"
echo "🧬 Reads: $READS_DIR"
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

  # The trace examples are reads of last year's class
  TRACE_ARGS=()
  if [ "$READS_DIR" = data/class_reads ]; then
    TRACE_ARGS=(--trace-examples data/trace_examples.tsv)
  fi

  python3 modules/quality_control/qc_chromatograms.py \
    "$READS_DIR/" \
    $OUTPUT_DIR/qc/ \
    --sample-sheet "$SAMPLE_SHEET" \
    --primers data/primer_sequences.tsv \
    "${TRACE_ARGS[@]}"

  echo "${PURPLE}✓ Step 1 complete in $(took "$STEP_START")!${RESET} Open: $OUTPUT_DIR/qc/qc_report.html"
fi

if run frame; then
  need $OUTPUT_DIR/qc/passed_sequences.fasta qc

  # Show Step 2 banner
  python3 modules/show_welcome.py --step 2

  python3 modules/reading_frame/check_frame.py \
    $OUTPUT_DIR/qc/passed_sequences.fasta \
    $OUTPUT_DIR/frame/

  echo "${PURPLE}✓ Step 2 complete in $(took "$STEP_START")!${RESET} Open: $OUTPUT_DIR/frame/frame_report.html"
fi

if run consensus; then
  need $OUTPUT_DIR/qc/passed_sequences.fasta qc

  # Show Step 3 banner
  python3 modules/show_welcome.py --step 3

  # Every sample with a passed read gets a sequence: a merged pair or its single read
  python3 -W ignore::DeprecationWarning modules/consensus/create_consensus.py \
    $OUTPUT_DIR/qc/passed_sequences.fasta \
    $OUTPUT_DIR/consensus/ \
    2>&1 | grep -v "BiopythonDeprecationWarning\|Bio.pairwise2\|warnings.warn"
  [ "${PIPESTATUS[0]}" -eq 0 ] || exit 1

  echo "${PURPLE}✓ Step 3 complete in $(took "$STEP_START")!${RESET} Open: $OUTPUT_DIR/consensus/consensus_report.html"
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

  echo "${PURPLE}✓ Step 4 complete in $(took "$STEP_START")!${RESET} Open: $OUTPUT_DIR/alignment/alignment_report.html"
fi

if run blast; then
  need $OUTPUT_DIR/consensus/consensus_sequences.fasta consensus

  # Show Step 5 banner
  python3 modules/show_welcome.py --step 5

  python3 modules/identification/identify_species.py \
    $OUTPUT_DIR/consensus/consensus_sequences.fasta \
    $OUTPUT_DIR/blast/

  echo "${PURPLE}✓ Step 5 complete in $(took "$STEP_START")!${RESET} Open: $OUTPUT_DIR/blast/blast_report.html"
fi

if run tree; then
  need $OUTPUT_DIR/alignment/aligned_sequences.fasta align

  # Show Step 6 banner
  python3 modules/show_welcome.py --step 6

  # One tree of the class samples and the reference species, from the step 4 alignment
  python3 modules/phylogeny/build_tree.py \
    $OUTPUT_DIR/alignment/aligned_sequences.fasta \
    $OUTPUT_DIR/tree/

  echo "${PURPLE}✓ Step 6 complete in $(took "$STEP_START")!${RESET} Open: $OUTPUT_DIR/tree/tree_report.html"
fi

# Step 7: everything in the results folder plus a README.txt, in one zip to download
if run zip; then
  need $OUTPUT_DIR/qc/qc_report.html qc

  python3 - "$ZIP_FILE" "$OUTPUT_DIR" "$READS_DIR" <<'PY'
import re
import sys
import zipfile
from pathlib import Path

zip_file, results, reads = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
r = results.as_posix()
readme = f"""DNA Barcoding results, ENTM201L
Reads analyzed: {reads}

Unzip this folder, then double click a report to open it in your web browser.
Every report opens without internet.

{r}/qc/qc_report.html                 Step 1: the quality of each read, with its trace
{r}/frame/frame_report.html           Step 2: the reading frame and stop codons
{r}/consensus/consensus_report.html   Step 3: forward and reverse reads joined into one sequence
{r}/alignment/alignment_report.html   Step 4: your sequences next to known species
{r}/blast/blast_report.html           Step 5: BLAST hits, which species it is
{r}/tree/tree_report.html             Step 6: the tree of your samples and the known species
{r}/analysis.log                      everything the terminal printed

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
  echo "✓ Step 7 complete! $ZIP_FILE is in the file list on the left."
  echo "  Right-click it and choose Download, then unzip it on your computer."
fi

# After step 7, so the banner is the last step output
if [ "$STEP" = all ]; then
  # Show completion banner using Rich
  python3 modules/show_welcome.py --complete "$OUTPUT_DIR" "$SCRIPT_NAME"

  echo ""
  echo "Your results are in: $OUTPUT_DIR/"
  echo ""
  echo "  qc/          - Quality control report"
  echo "  frame/       - Reading frame check"
  echo "  consensus/   - Consensus sequences"
  echo "  alignment/   - Sequence alignment"
  echo "  blast/       - Species identification"
  echo "  tree/        - Tree of your samples and the known species"
  echo "  $ZIP_FILE - all of it, to download"
  echo ""
fi

echo "${PURPLE}=== Analysis Completed: $STEP at $(now), took $(took "$RUN_START") ===${RESET}"

# Clean ANSI color codes from log file for readability in text editors
sed 's/\x1b\[[0-9;]*m//g' "$LOG_FILE" > "${LOG_FILE}.clean" && mv "${LOG_FILE}.clean" "$LOG_FILE"
echo "Log saved to: $LOG_FILE"
