#!/usr/bin/env bash
# Run a command inside the course image on the UCR HPC, the way the Codespace does, on an
# interactive node (2 CPU, 16 GB; no Slurm), for the instructor to develop and test:
# the repository is mounted at /workspace and the command runs from there.
# Students do not use this: in the Codespace they run ./run-analysis.sh directly.
#
#   hpc/run-in-container.sh                          # ./run-analysis.sh all
#   hpc/run-in-container.sh ./run-analysis.sh qc     # one step
#   hpc/run-in-container.sh python3 -m unittest discover -s tests -v
#
# Pull the image first with hpc/pull-image.sh. That script records the image's SHA-256 in
# .apptainer/dna-barcoding-analysis.sif.sha256; this script checks the image against it and
# prints it, so every run names the exact image it used (constitution III).
# Adapted from aedes-haplotag (commit 9fc4213) workflow/scripts/apptainer.sh, aht_apptainer_env,
# and run_workflow.sbatch line 94 (--cleanenv with explicit binds).
set -euo pipefail

IMAGE_URL="docker://ghcr.io/cosmelab/dna-barcoding-analysis:latest"   # .devcontainer/devcontainer.json
APPTAINER_MODULE="apptainer/1.5.3"

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
SIF="${ROOT}/.apptainer/dna-barcoding-analysis.sif"
RECORD="${SIF}.sha256"

[ -f "$SIF" ] || { echo "No image at ${SIF}. Run hpc/pull-image.sh first." >&2; exit 1; }
[ -f "$RECORD" ] || { echo "No image record at ${RECORD}. Run hpc/pull-image.sh again." >&2; exit 1; }
recorded="$(awk '$1 == "sha256" {print $2}' "$RECORD")"
actual="$(sha256sum "$SIF" | cut -d' ' -f1)"
if [ "$recorded" != "$actual" ]; then
  echo "The image ${SIF} does not match its record ${RECORD}. Run hpc/pull-image.sh again." >&2
  exit 1
fi

if ! command -v apptainer >/dev/null 2>&1; then
  # shellcheck disable=SC1091
  command -v module >/dev/null 2>&1 || source /etc/profile.d/modules.sh
  module load "$APPTAINER_MODULE"
fi

scratch="${ROOT}/.apptainer/tmp/$$"
for var in ${!APPTAINER@} ${!SINGULARITY@}; do
  unset "$var"
done
export APPTAINER_TMPDIR="${scratch}/apptainer-tmp"
export APPTAINER_CACHEDIR="${scratch}/apptainer-cache"
mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"
trap 'rm -rf "$scratch"' EXIT

[ $# -gt 0 ] || set -- ./run-analysis.sh all

echo "Image:  ${IMAGE_URL}"
echo "SHA256: ${actual}  ($(awk '$1 == "pulled" {print "pulled " $2}' "$RECORD"))"
echo "Commit: $(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null || echo unknown)"
echo "Run:    $*"
# not exec: the EXIT trap above must run to delete this run's tmp and cache folders
status=0
# --cleanenv drops the host environment; NCBI_EMAIL (the BLAST contact address) is passed on if set
apptainer exec --cleanenv ${NCBI_EMAIL:+--env "NCBI_EMAIL=${NCBI_EMAIL}"} \
  --bind "${ROOT}:/workspace" --pwd /workspace "$SIF" "$@" || status=$?
exit "$status"
