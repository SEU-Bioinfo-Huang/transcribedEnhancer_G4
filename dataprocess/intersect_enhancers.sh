#!/usr/bin/env bash
set -euo pipefail
: "${G4_ROOT:?Set G4_ROOT to the directory containing analysis and dataprocess}"
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
release_dir=$(cd -- "$script_dir/.." && pwd)
output=${G4_OUTPUT:-$release_dir/results}
input=$G4_ROOT/analysis/9v9
pick() { if [[ -e "$output/$1" ]]; then printf '%s\n' "$output/$1"; else printf '%s\n' "$input/$1"; fi; }
base=2analysis/1state_eRNA
mkdir -p "$output/$base/1overlap" "$output/$base/2state_category/3enhancer_state"
for item in HEPG2:1HEPG2 K562:2K562 HEK293T:3HEK293T; do
  cell=${item%%:*}; folder=${item#*:}
  peaks=$(pick "1data/2eRNA/$folder/${cell}_csRNAseq_PINTs_merged_peaks_named.bed")
  bedtools intersect -a "$input/1data/1chromatinstate/${cell}_states.updated.bed" -b "$peaks" -wa \
    -wb \
    > "$output/$base/1overlap/${cell}_states_overlap_csRNAseq_merged_peaks.bed"
  dest=$output/$base/2state_category/3enhancer_state
  for state in Genicenhancer Activeenhancer Weakenhancer; do
    enh=$(pick "$base/2state_category/2state_named/${cell}_states_${state}_named.bed")
    prefix=$dest/${cell}_states_${state}
    bedtools intersect -a "$enh" -b "$peaks" -wa -wb > \
    "${prefix}_overlap_csRNAseq_PINTs_merged_peaks.bed"
    bedtools intersect -a "$enh" -b "$peaks" -v > \
    "${prefix}_Notoverlap_csRNAseq_PINTs_merged_peaks.bed"
  done
  for status in overlap Notoverlap; do
    # Preserve the original pooled-state order and do not merge genomic intervals.
    for state in Activeenhancer Genicenhancer Weakenhancer; do
      cut -f1-4 "$dest/${cell}_states_${state}_${status}_csRNAseq_PINTs_merged_peaks.bed" | awk '!seen[$0]++'
    done > "$dest/${cell}_states_merged_enhancer_${status}_csRNAseq_PINTs_merged_peaks.bed"
  done
done
