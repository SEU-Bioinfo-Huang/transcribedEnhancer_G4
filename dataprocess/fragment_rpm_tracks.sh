#!/usr/bin/env bash
# Usage: fragment_rpm_tracks.sh STRAND_PREFIX OUTPREFIX
# Unsmoothed ssG4 fragment coverage with one total-fragment denominator.
set -euo pipefail
[[ $# == 2 ]] || { echo "Usage: $0 STRAND_PREFIX OUTPREFIX" >&2; exit 2; }
: "${G4_ROOT:?Set G4_ROOT}"
sizes=${CHROM_SIZES:-$G4_ROOT/ref/hg38.chrom.sizes}
mkdir -p "$(dirname "$2")"
total=$(wc -l < "$1.unstranded.fragments.bed")
((total > 0)) || { echo 'No fragments' >&2; exit 1; }
for strand in unstranded R1plus R1minus; do
    bedtools genomecov -bg -i "$1.$strand.fragments.bed" -g "$sizes" |         awk -v n="$total" \
    'BEGIN{OFS="\t"} {print $1,$2,$3,$4*1000000/n}' |         LC_ALL=C sort -k1,1 -k2,2n > \
    "$2.$strand.fragment.RPM.bdg"
    bedGraphToBigWig "$2.$strand.fragment.RPM.bdg" "$sizes" "$2.$strand.fragment.RPM.bigwig"
done
