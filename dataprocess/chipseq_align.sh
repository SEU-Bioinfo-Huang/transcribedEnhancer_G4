#!/usr/bin/env bash
# Usage: chipseq_align.sh SAMPLE OUTDIR trimmed_R1.fastq[.gz] [trimmed_R2.fastq.gz]
# Histone and RNA polymerase II ChIP-seq: MAPQ >=30, duplicate and blacklist removal.
set -euo pipefail
[[ $# == 3 || $# == 4 ]] || { echo "Usage: $0 SAMPLE OUTDIR R1 [R2]" >&2; exit 2; }
: "${G4_ROOT:?Set G4_ROOT}"
sample=$1; out=$2; shift 2
mkdir -p "$out"
threads=${THREADS:-8}
reads=(-U "$1")
[[ $# == 2 ]] && reads=(-1 "$1" -2 "$2")
bowtie2 -p "$threads" -x "${BOWTIE2_INDEX:-$G4_ROOT/ref/bowtie2/hg38}" "${reads[@]}"     2> \
    "$out/$sample.align.log" | samtools view -bu -q 30 - |     samtools sort -@ "$threads" -o \
    "$out/$sample.sorted.bam" -
picard_cmd=(picard)
if [[ -n "${PICARD_JAR:-}" ]]; then picard_cmd=(java -jar "$PICARD_JAR"); fi
"${picard_cmd[@]}" MarkDuplicates I="$out/$sample.sorted.bam" O="$out/$sample.dedup.bam"     \
    M="$out/$sample.duplicate_metrics.txt" REMOVE_DUPLICATES=true CREATE_INDEX=true
bedtools intersect -a "$out/$sample.dedup.bam"     -b "${BLACKLIST:-$G4_ROOT/ref/ENCFF356LFX.bed}" \
    -v > "$out/$sample.filtered.bam"
samtools index -@ "$threads" "$out/$sample.filtered.bam"
bamCoverage --bam "$out/$sample.filtered.bam" -o "$out/$sample.CPM.smooth.bw"     --binSize 50 \
    --normalizeUsing CPM --effectiveGenomeSize 2451960000     --numberOfProcessors "$threads" \
    --smoothLength 200
