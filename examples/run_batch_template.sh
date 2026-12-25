#!/usr/bin/env bash
# Template for running astra over multiple BAMs with matching peak files.
# Edit the paths, the species mapping and the options for your project.
set -euo pipefail

BAM_DIR=/path/to/bams
PEAK_DIR=/path/to/peaks
OUT_ROOT=/path/to/astra_batch
THREADS=8
mkdir -p "${OUT_ROOT}"

# The sample prefix chooses -g; adjust this case statement for your names.
for bam in "${BAM_DIR}"/*.sorted.bam; do
  sample="$(basename "${bam}" .sorted.bam)"
  case "${sample}" in
    bovine_*)  genome="bovine" ;;
    porcine_*) genome="pig" ;;
    rat_*)     genome="rat" ;;
    human_*)   genome="hg38" ;;
    mouse_*)   genome="mm39" ;;
    *) echo "skip unknown species: ${sample}"; continue ;;
  esac

  peak="${PEAK_DIR}/${sample}_peaks.narrowPeak"
  [[ -f "${peak}" ]] || { echo "skip (no peaks): ${sample}"; continue; }

  # Add -c /path/to/input.bam when a matched control is available.
  # --exclude-chroms MT is recommended for nuclear H3K4me3 CUT&RUN.
  astra run -g "${genome}" \
    -i "${peak}" \
    -r "${bam}" \
    -o "${OUT_ROOT}/${sample}" \
    --exclude-chroms MT \
    --gene-id symbol \
    --threads "${THREADS}" \
    --force
done
