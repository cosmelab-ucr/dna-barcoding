#!/bin/bash
# DNA Barcoding Analysis - one command per step (GitHub Codespaces)
#
#   ./run-analysis.sh qc          Step 1: quality control and trimming
#   ./run-analysis.sh frame       Step 2: reading frame and stop codons
#   ./run-analysis.sh consensus   Step 3: forward + reverse into one sequence
#   ./run-analysis.sh align       Step 4: align with the reference sequences (MAFFT)
#   ./run-analysis.sh blast       Step 5: species identification (BLAST)
#   ./run-analysis.sh             all five steps in this order

set -e

# Suppress Python deprecation warnings (BioPython pairwise2)
export PYTHONWARNINGS="ignore::DeprecationWarning"

READS="data/class_reads"
OUTPUT_DIR="results"
REFERENCES="data/reference_sequences/socal_mosquitoes.fasta"

# Stop with one sentence when the input of a step is missing
need() {
  if [ ! -s "$1" ]; then
    echo "✗ $2 not found. Run ./run-analysis.sh $3 first."
    exit 1
  fi
}

step_qc() {
  python3 modules/show_welcome.py --step 1
  mkdir -p "$OUTPUT_DIR/qc"
  python3 modules/quality_control/qc_chromatograms.py \
    "$READS/" \
    "$OUTPUT_DIR/qc/" \
    --trace-examples data/trace_examples.tsv
  echo "✓ Step 1 complete! Report: $OUTPUT_DIR/qc/qc_report.html"
}

step_frame() {
  need "$OUTPUT_DIR/qc/passed_sequences.fasta" "Passed reads" qc
  python3 modules/show_welcome.py --step 2
  mkdir -p "$OUTPUT_DIR/frame"
  python3 modules/reading_frame/check_frame.py \
    "$OUTPUT_DIR/qc/passed_sequences.fasta" \
    "$OUTPUT_DIR/frame/"
  echo "✓ Step 2 complete! Report: $OUTPUT_DIR/frame/frame_report.html"
}

step_consensus() {
  need "$OUTPUT_DIR/qc/passed_sequences.fasta" "Passed reads" qc
  python3 modules/show_welcome.py --step 3
  mkdir -p "$OUTPUT_DIR/consensus"
  python3 -W ignore::DeprecationWarning modules/consensus/create_consensus.py \
    "$OUTPUT_DIR/qc/passed_sequences.fasta" \
    "$OUTPUT_DIR/consensus/" \
    --pairs-only
  echo "✓ Step 3 complete! Report: $OUTPUT_DIR/consensus/consensus_report.html"
}

step_align() {
  need "$OUTPUT_DIR/consensus/consensus_sequences.fasta" "Consensus sequences" consensus
  python3 modules/show_welcome.py --step 4
  mkdir -p "$OUTPUT_DIR/alignment"
  python3 modules/alignment/align_sequences.py \
    "$OUTPUT_DIR/consensus/consensus_sequences.fasta" \
    "$OUTPUT_DIR/alignment/" \
    --references "$REFERENCES"
  echo "✓ Step 4 complete! Report: $OUTPUT_DIR/alignment/alignment_report.html"
}

step_blast() {
  need "$OUTPUT_DIR/consensus/consensus_sequences.fasta" "Consensus sequences" consensus
  python3 modules/show_welcome.py --step 5
  mkdir -p "$OUTPUT_DIR/blast"
  python3 modules/identification/identify_species.py \
    "$OUTPUT_DIR/consensus/consensus_sequences.fasta" \
    "$OUTPUT_DIR/blast/"
  echo "✓ Step 5 complete! Report: $OUTPUT_DIR/blast/blast_report.html"
}

case "${1:-all}" in
  qc) step_qc ;;
  frame) step_frame ;;
  consensus) step_consensus ;;
  align) step_align ;;
  blast) step_blast ;;
  all)
    # Show beautiful welcome banner using Rich
    python3 modules/show_welcome.py --welcome
    step_qc
    step_frame
    step_consensus
    step_align
    step_blast
    # Show completion banner using Rich
    python3 modules/show_welcome.py --complete
    ;;
  *)
    echo "✗ Unknown step: $1. Use one of: qc, frame, consensus, align, blast (or nothing for all five)."
    exit 1
    ;;
esac
