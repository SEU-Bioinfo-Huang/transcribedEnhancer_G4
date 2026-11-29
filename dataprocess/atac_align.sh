#!/usr/bin/env bash
# Usage: atac_align.sh SAMPLE OUTDIR trimmed_R1.fastq trimmed_R2.fastq
set -euo pipefail
[[ $# == 4 ]] || { echo "Usage: $0 SAMPLE OUTDIR R1 R2" >&2; exit 2; }
: "${G4_ROOT:?Set G4_ROOT}"
sample=$1; out=$2; threads=${THREADS:-8}
mkdir -p "$out"
bowtie2 --threads "$threads" -X 2000 --very-sensitive     -x \
    "${BOWTIE2_INDEX:-$G4_ROOT/ref/bowtie2/hg38}" -1 "$3" -2 "$4"     2> "$out/$sample.align.log" | \
    samtools view -h - |     awk '/^@/ {print; next} $3 != "chrM" && $7 != "chrM"' |     samtools \
    view -bu -q 30 - | samtools sort -@ "$threads" -o "$out/$sample.sorted.bam" -
picard_cmd=(picard)
if [[ -n "${PICARD_JAR:-}" ]]; then picard_cmd=(java -jar "$PICARD_JAR"); fi
"${picard_cmd[@]}" MarkDuplicates I="$out/$sample.sorted.bam" O="$out/$sample.dedup.bam"     \
    M="$out/$sample.duplicate_metrics.txt" REMOVE_DUPLICATES=true CREATE_INDEX=true
samtools index -@ "$threads" "$out/$sample.dedup.bam"
bamCoverage --bam "$out/$sample.dedup.bam" -o "$out/$sample.CPM.smooth.bw"     --binSize 50 \
    --normalizeUsing CPM --effectiveGenomeSize 2652783500     --numberOfProcessors "$threads" \
    --smoothLength 200
