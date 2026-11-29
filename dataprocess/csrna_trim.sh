#!/usr/bin/env bash
# Usage: csrna_trim.sh reads.fastq[.gz] output_directory
set -euo pipefail
[[ $# == 2 ]] || { echo "Usage: $0 FASTQ OUTDIR" >&2; exit 2; }
fastq=$(realpath "$1")
mkdir -p "$2"
out=$(realpath "$2")
work=$(mktemp -d "$out/.trim.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
name=input.fastq
[[ "$fastq" == *.gz ]] && name=input.fastq.gz
ln -s "$fastq" "$work/$name"
homerTools trim "$work/$name" -3 AGATCGGAAGAGCACACGTCT     -mis 2 -minMatchLength 4 -min 20
mv "$work/$name.trimmed" "$out/trimmed.fastq"
mv "$work/$name.lengths" "$out/read_lengths.tsv"
