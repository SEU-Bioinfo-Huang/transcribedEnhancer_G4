#!/usr/bin/env bash
# Usage: ssg4_consensus.sh pooled.narrowPeak output.narrowPeak rep1_summits.bed rep2_summits.bed [rep3_summits.bed]
# Keep pooled boundaries when a peak contains a summit from every replicate.
set -euo pipefail
[[ $# -ge 4 ]] || { echo "Usage: $0 POOLED OUT REP1_SUMMITS REP2_SUMMITS [REP3_SUMMITS]" >&2; exit 2; }
pooled=$1; out=$2; shift 2
mkdir -p "$(dirname "$out")"
work=$(mktemp -d "$(dirname "$out")/.peaks.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
cp "$pooled" "$work/current.bed"
for summits in "$@"; do
    bedtools intersect -a "$work/current.bed" -b "$summits" -u > "$work/next.bed"
    mv "$work/next.bed" "$work/current.bed"
done
cp "$work/current.bed" "$out"
