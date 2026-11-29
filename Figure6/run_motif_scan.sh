#!/usr/bin/env bash
set -euo pipefail
: "${G4_ROOT:?Set G4_ROOT to the directory containing analysis and dataprocess}"
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
release_dir=$(cd -- "$script_dir/.." && pwd)
output=${G4_OUTPUT:-$release_dir/results}
root=$output/2analysis/1state_eRNA/3TSS_comparison/3TSSG4/7eRNA_TSS_motif
python_bin=${PYTHON_BIN:-python3}
stage=${1:-help}
study=${2:-all}
case "$study" in all) studies=(1TSS 2TSSG4);; 1TSS|2TSSG4) studies=("$study");; *) echo 'Use all, 1TSS or 2TSSG4.' >&2; exit 2;; esac
case "$stage" in
  prepare|scan|homer|summarize|compare|denovo|denovo_summary) ;;
  *) echo 'Usage: run.sh {prepare|scan|homer|summarize|compare|denovo|denovo_summary} [all|1TSS|2TSSG4]'; exit 0;;
esac
mkdir -p "$root"
if [[ "$stage" == prepare || "$stage" == scan ]]; then
  "$python_bin" "$script_dir/prepare_scan.py" --root "$root" --step "$stage"
  exit 0
fi
for item in "${studies[@]}"; do
  case "$stage" in
    homer|summarize|denovo)
      "$python_bin" "$script_dir/known_denovo.py" --root "$root" --study "$item" --step "$stage"
      if [[ "$stage" == summarize ]]; then
        "$python_bin" "$script_dir/compare_unidirectional.py" --root "$root" --study "$item"
      fi ;;
    compare)
      "$python_bin" "$script_dir/compare_motifs.py" --root "$root" --study "$item"
      "$python_bin" "$script_dir/compare_unidirectional.py" --root "$root" --study "$item" ;;
    denovo_summary)
      "$python_bin" "$script_dir/summarize_denovo.py" --root "$root" --study "$item" ;;
  esac
done
