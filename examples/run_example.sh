#!/usr/bin/env bash
# Example astra run. Edit the paths/variables for your project.
set -euo pipefail

GENOME=hg38
INPUT=peaks.bed
TREATMENT=ChIP.bam
CONTROL=Input.bam
OUTDIR=astra_results
THREADS=8

# Optional: point at an existing ROSE annotation directory or downloaded tables.
# export ASTRA_ANNOTATIONS=/path/to/annotations

astra check -g "${GENOME}" -i "${INPUT}" -r "${TREATMENT}" -c "${CONTROL}"

astra run -g "${GENOME}" \
  -i "${INPUT}" \
  -r "${TREATMENT}" \
  -c "${CONTROL}" \
  -o "${OUTDIR}" \
  --stitch 12500 \
  --tss 0 \
  --threads "${THREADS}"
