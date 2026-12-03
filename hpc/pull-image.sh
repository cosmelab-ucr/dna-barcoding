#!/usr/bin/env bash
# Pull the course image onto the UCR HPC, for developing and testing the analysis.
# Students do not use this: their Codespace already runs this image.
#
#   hpc/pull-image.sh            # run from the repository root
#
# Adapted from aedes-haplotag (commit 9fc4213):
#   workflow/scripts/apptainer.sh, aht_apptainer_env: clear inherited APPTAINER_*/SINGULARITY_*
#     settings and give the run its own tmp and cache folders;
#   workflow/scripts/prefetch_images.sbatch, lines 60-63: pull with --disable-cache to a
#     temporary file, check it, then move it into place.
# Changes: one image, the site apptainer module instead of a pinned conda build, no Slurm
# header (run it on an interactive node), and the image is checked by running python3 in it.
# The image's SHA-256 and pull time are written to .apptainer/dna-barcoding-analysis.sif.sha256;
# hpc/run-in-container.sh checks the image against it and prints it on every run.
set -euo pipefail

IMAGE_URL="docker://ghcr.io/cosmelab/dna-barcoding-analysis:latest"   # .devcontainer/devcontainer.json
APPTAINER_MODULE="apptainer/1.5.3"

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
SIF_DIR="${ROOT}/.apptainer"
SIF="${SIF_DIR}/dna-barcoding-analysis.sif"

if ! command -v apptainer >/dev/null 2>&1; then
  # shellcheck disable=SC1091
  command -v module >/dev/null 2>&1 || source /etc/profile.d/modules.sh
  module load "$APPTAINER_MODULE"
fi

scratch="${SIF_DIR}/tmp/$$"
for var in ${!APPTAINER@} ${!SINGULARITY@}; do
  unset "$var"
done
export TMPDIR="$scratch"
export APPTAINER_TMPDIR="${scratch}/apptainer-tmp"
export APPTAINER_CACHEDIR="${scratch}/apptainer-cache"
mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"
trap 'rm -rf "$scratch"' EXIT

tmp="${scratch}/dna-barcoding-analysis.sif"
echo "Pulling ${IMAGE_URL} ($(apptainer version))"
apptainer pull --disable-cache "$tmp" "$IMAGE_URL"
apptainer exec --cleanenv "$tmp" python3 -c 'import Bio; print("image ok: Biopython", Bio.__version__)'
mv "$tmp" "$SIF"
{
  echo "sha256 $(sha256sum "$SIF" | cut -d' ' -f1)"
  echo "pulled $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "image ${IMAGE_URL}"
} > "${SIF}.sha256"

digest="$(apptainer inspect --labels "$SIF" 2>/dev/null | grep -i digest || true)"
echo "Saved ${SIF}"
[ -n "$digest" ] && echo "$digest"
cat "${SIF}.sha256"
ls -lh "$SIF"
