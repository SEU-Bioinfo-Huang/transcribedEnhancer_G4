#!/usr/bin/env bash
# Usage: pints_call.sh csRNA_STAR.bam input_STAR.bam SAMPLE OUTDIR
# Call each biological replicate separately with its matched input.
set -euo pipefail
[[ $# == 4 ]] || { echo "Usage: $0 EXP_BAM INPUT_BAM SAMPLE OUTDIR" >&2; exit 2; }
mkdir -p "$4"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
pints_caller --bam-file "$1" --ct-bam "$2" --exp-type csRNAseq     --thread "${THREADS:-8}" \
    --file-prefix "$3" --save-to "$4" --dont-check-updates
