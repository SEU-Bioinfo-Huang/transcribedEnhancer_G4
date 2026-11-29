#!/usr/bin/env bash
# Usage: csrna_5prime_tracks.sh coordinate_sorted.bam OUTPREFIX
# PINTS uses the STAR BAM directly; this filtered BAM is for 5-prime tracks.
set -euo pipefail
[[ $# == 2 ]] || { echo "Usage: $0 BAM OUTPREFIX" >&2; exit 2; }
: "${G4_ROOT:?Set G4_ROOT}"
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
prefix=$2
mkdir -p "$(dirname "$prefix")"
python3 "$here/csrna_filter_bam.py" "$1" "$prefix.tss.bam"     "$prefix.filter_stats.json" \
    --fiveprime-bed "$prefix.5prime_counts.bed"
samtools index -@ "${THREADS:-8}" "$prefix.tss.bam"
python3 "$here/csrna_tracks.py" "$prefix.5prime_counts.bed"     \
    "${CHROM_SIZES:-$G4_ROOT/ref/hg38.chrom.sizes}" "$prefix"
