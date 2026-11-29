#!/usr/bin/env bash
set -euo pipefail
: "${G4_ROOT:?Set G4_ROOT to the directory containing analysis and dataprocess}"
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
release_dir=$(cd -- "$script_dir/.." && pwd)
output=${G4_OUTPUT:-$release_dir/results}
input=$G4_ROOT/analysis/9v9
pick() { if [[ -e "$output/$1" ]]; then printf '%s\n' "$output/$1"; else printf '%s\n' "$input/$1"; fi; }
base=2analysis/1state_eRNA/3TSS_comparison
mkdir -p "$output/$base/3TSSG4/1TSSoverlapG4" "$output/$base/3TSSG4/3strandG4"
for item in HEPG2:1HEPG2:rep12 K562:2K562:rep123; do
  IFS=: read -r cell folder rep <<< "$item"
  g4=$input/1data/3ssG4/$folder
  prefix=${cell}_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks_TSS
  tss=$(pick "$base/1TSScategory/1merged/$prefix.bed")
  bedtools intersect -a "$tss" -b "$g4/${cell}_ssG4seq_${rep}_unstrand_peaks.narrowPeak" -wa -wb \
    > "$output/$base/3TSSG4/1TSSoverlapG4/${prefix}_overlap_unstrand_G4_peaks.bed"
  for type in bidirectional unidirectional; do
    prefix=${cell}_csRNAseq_PINTs_${type}_peaks_TSS
    for strand in plus minus; do
      tss=$(pick "1data/2eRNA/$folder/${prefix}_${strand}.bed")
      for g4strand in plus minus; do
        bedtools intersect -a "$tss" -b "$g4/${cell}_ssG4seq_${rep}_${g4strand}_peaks.narrowPeak" -wa -wb \
          > "$output/$base/3TSSG4/3strandG4/${prefix}_${strand}_overlap_ssG4seq_${rep}_${g4strand}_peaks.bed"
      done
    done
  done
done
