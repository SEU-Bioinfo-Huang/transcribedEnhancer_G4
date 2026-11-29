#!/usr/bin/env bash
# Usage: ssg4_call_peaks.sh NAME TREATMENT_BAM CONTROL_BAM OUTDIR
# Overall peaks use the deduplicated alignment BAMs. Strand peaks use matched R1plus/R1minus BAMs.
set -euo pipefail
[[ $# == 4 ]] || { echo "Usage: $0 NAME TREATMENT_BAM CONTROL_BAM OUTDIR" >&2; exit 2; }
mkdir -p "$4"
macs2 callpeak -t "$2" -c "$3" -f BAMPE -g hs --nomodel --keep-dup all     -p 0.00001 -n "$1" \
    --outdir "$4"
