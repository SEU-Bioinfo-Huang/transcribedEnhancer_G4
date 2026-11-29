#!/usr/bin/env bash
# Usage: ssg4_tracks.sh deduplicated.bam STRAND_PREFIX OUTPREFIX
# Smoothed CPM tracks for aggregate profiles; each BAM has its own denominator.
set -euo pipefail
[[ $# == 3 ]] || { echo "Usage: $0 BAM STRAND_PREFIX OUTPREFIX" >&2; exit 2; }
mkdir -p "$(dirname "$3")"
for track in all plus minus; do
    bam=$1; output="$3.CPM.smooth.bw"
    [[ "$track" == plus ]] && { bam="$2.R1plus.bam"; output="$3.CPM.smooth.plus.bw"; }
    [[ "$track" == minus ]] && { bam="$2.R1minus.bam"; output="$3.CPM.smooth.minus.bw"; }
    bamCoverage --bam "$bam" -o "$output" --binSize 50 --normalizeUsing CPM         \
    --effectiveGenomeSize 2884242992 --numberOfProcessors "${THREADS:-10}" --smoothLength 200
done
