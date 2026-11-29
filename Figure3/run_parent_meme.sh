#!/usr/bin/env bash
set -euo pipefail
: "${G4_ROOT:?Set G4_ROOT}"
: "${HG38_FASTA:?Set HG38_FASTA to the indexed hg38 genome FASTA}"
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
release_dir=$(cd -- "$script_dir/.." && pwd)
output=${G4_OUTPUT:-$release_dir/results}
regions=$output/2analysis/1state_eRNA/2state_category/7TSSMotif
cell=${1:-}
case "$cell" in HEPG2|K562|HEK293T) ;; *) echo 'Usage: run_parent_meme.sh {HEPG2|K562|HEK293T}' >&2; exit 2;; esac
for group in merged Active Genic Weak; do
  prefix=$regions/${cell}_csRNAseq_PINTs_merged_peaks_overlap_${group}_enhancer_states
  bedtools getfasta -fi "$HG38_FASTA" -bed "$prefix.bed" -fo "$prefix.fa"
  meme "$prefix.fa" -dna -revcomp -evt 0.01 -minw 3 -oc "${prefix}_meme"
done
