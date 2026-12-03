# Contract: entry scripts

## `./run-analysis.sh [STEP]` (last year's class reads; Lab 9 command, kept)

- `STEP` ∈ `all` (default) | `qc` | `frame` | `consensus` | `align` | `blast` | `tree` | `zip`.
- Unknown step: prints `✗ Unknown step: X. Use qc, frame, consensus, align, blast, tree or zip
  (or nothing for all seven).` and exits 1.
- Missing input: prints `✗ <file> not found. Run ./run-analysis.sh <step> first.` and exits 1.
  Inputs: frame, consensus ← qc; align, blast ← consensus; tree ← align; zip ← qc.
- Settings (environment, defaults = Lab 9): `READS_DIR=data/class_reads`,
  `SAMPLE_SHEET=$READS_DIR/primers.tsv`, `OUTPUT_DIR=results`,
  `ZIP_FILE=dna-barcoding-results.zip`, `SCRIPT_NAME=./run-analysis.sh`. Students never set them.
- Output: `$OUTPUT_DIR/{qc,frame,consensus,alignment,blast,tree}/` and `$ZIP_FILE`; log
  `$OUTPUT_DIR/analysis.log`.

## `./lab10-analysis.sh [STEP]` (this year's reads; new)

- Same steps, messages and outputs as above, with `READS_DIR=data/fall_2026`,
  `OUTPUT_DIR=results_fall_2026`, `ZIP_FILE=dna-barcoding-results-fall2026.zip`,
  `SCRIPT_NAME=./lab10-analysis.sh`; it contains no step logic.

## `hpc/pull-image.sh` (instructor only)

- Pulls `docker://ghcr.io/cosmelab/dna-barcoding-analysis:latest` to
  `.apptainer/dna-barcoding-analysis.sif`; cache and temporary files under `.apptainer/tmp/`;
  checks the image runs `python3 -c 'import Bio'`; writes the SIF's SHA-256 and the pull time to
  `.apptainer/dna-barcoding-analysis.sif.sha256`; exit 0 on success.

## `hpc/run-in-container.sh [COMMAND ...]` (instructor only)

- Runs COMMAND (default `./run-analysis.sh all`) in the image with
  `apptainer exec --cleanenv --bind <checkout>:/workspace --pwd /workspace`; prints first the
  image SHA-256 from the `.sha256` file, the image URL and the commit; exit status is COMMAND's.
  Exits 1 with a message if the image or its `.sha256` file is missing or the SHA-256 does not
  match the SIF.
