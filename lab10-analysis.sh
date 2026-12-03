#!/bin/bash
# DNA Barcoding Analysis, Lab 10: the fall 2026 class reads
# Run one step:          ./lab10-analysis.sh qc | frame | consensus | align | blast | tree | zip
# Run all seven steps:   ./lab10-analysis.sh
#
# Same steps as ./run-analysis.sh (which analyzes last year's reads); only the reads, the
# primer set of each sample, the results folder and the zip file differ.

export READS_DIR="data/fall_2026"
export SAMPLE_SHEET="data/fall_2026/primers.tsv"
export OUTPUT_DIR="results_fall_2026"
export ZIP_FILE="dna-barcoding-results-fall2026.zip"
export SCRIPT_NAME="./lab10-analysis.sh"

cd "$(dirname "$0")" || exit 1
exec ./run-analysis.sh "$@"
