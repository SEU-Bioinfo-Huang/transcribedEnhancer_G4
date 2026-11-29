#!/usr/bin/env bash
# Usage: gro_tracks.sh filtered.bam OUTPREFIX
# For these single-end GRO libraries, reverse filtering gives genomic plus signal.
set -euo pipefail
[[ $# == 2 ]] || { echo "Usage: $0 BAM OUTPREFIX" >&2; exit 2; }
mkdir -p "$(dirname "$2")"
samtools index -@ "${THREADS:-8}" "$1"
for strand in plus minus; do
    filter=reverse
    [[ "$strand" == minus ]] && filter=forward
    bamCoverage --bam "$1" -o "$2.CPM.smooth.$strand.bw"         --binSize 50 --normalizeUsing CPM \
    --effectiveGenomeSize 2652783500         --filterRNAstrand "$filter" --numberOfProcessors \
    "${THREADS:-8}" --smoothLength 200
done
