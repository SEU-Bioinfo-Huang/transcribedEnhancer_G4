#!/usr/bin/env bash
# Usage: ssg4_align.sh SAMPLE OUTDIR R1.trim.pair.fq R2.trim.pair.fq
# Run on each replicate, input and the pooled-replicate FASTQs.
set -euo pipefail
[[ $# == 4 ]] || { echo "Usage: $0 SAMPLE OUTDIR R1 R2" >&2; exit 2; }
: "${G4_ROOT:?Set G4_ROOT}"
sample=$1; out=$2; threads=${THREADS:-20}
mkdir -p "$out"
bwa mem -t "$threads" "${BWA_INDEX:-$G4_ROOT/ref/bwa/hg38}" "$3" "$4"     2> "$out/$sample.bwa.log" \
    | samtools sort -@ "$threads" -o "$out/$sample.sort.bam" -
samtools view -h -q 10 -b "$out/$sample.sort.bam" > "$out/$sample.flt.bam"
picard_cmd=(picard)
if [[ -n "${PICARD_JAR:-}" ]]; then picard_cmd=(java -jar "$PICARD_JAR"); fi
"${picard_cmd[@]}" CleanSam I="$out/$sample.flt.bam" O="$out/$sample.flt.clean.bam"
"${picard_cmd[@]}" MarkDuplicates I="$out/$sample.flt.clean.bam" O="$out/$sample.flt.clean.rmDup.bam"     \
    M="$out/$sample.duplicate_metrics.txt" REMOVE_DUPLICATES=true
samtools index -@ "$threads" "$out/$sample.flt.clean.rmDup.bam"
