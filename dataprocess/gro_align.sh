#!/usr/bin/env bash
# Input: adapter-trimmed, rRNA-depleted single-end GRO-seq FASTQ.
# Usage: gro_align.sh SAMPLE OUTDIR reads.fastq
set -euo pipefail
[[ $# == 3 ]] || { echo "Usage: $0 SAMPLE OUTDIR FASTQ" >&2; exit 2; }
: "${G4_ROOT:?Set G4_ROOT}"
sample=$1; out=$2; reads=$3
mkdir -p "$out"
threads=${THREADS:-8}
bowtie2 -p "$threads" -x "${BOWTIE2_INDEX:-$G4_ROOT/ref/bowtie2/hg38}" -U "$reads"     2> \
    "$out/$sample.align.log" | samtools view -bu -q 30 - |     samtools sort -@ "$threads" -o \
    "$out/$sample.sorted.bam" -
picard_cmd=(picard)
if [[ -n "${PICARD_JAR:-}" ]]; then picard_cmd=(java -jar "$PICARD_JAR"); fi
"${picard_cmd[@]}" MarkDuplicates I="$out/$sample.sorted.bam" O="$out/$sample.dedup.bam"     \
    M="$out/$sample.duplicate_metrics.txt" REMOVE_DUPLICATES=true CREATE_INDEX=true
bedtools intersect -a "$out/$sample.dedup.bam"     -b "${BLACKLIST:-$G4_ROOT/ref/ENCFF356LFX.bed}" \
    -v > "$out/$sample.filtered.bam"
samtools index -@ "$threads" "$out/$sample.filtered.bam"
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
bash "$here/gro_tracks.sh" "$out/$sample.filtered.bam" "$out/$sample"
