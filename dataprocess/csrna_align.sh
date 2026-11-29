#!/usr/bin/env bash
# Usage: csrna_align.sh SAMPLE GSM OUTDIR trimmed_run1.fastq [trimmed_run2.fastq ...]
set -euo pipefail
[[ $# -ge 4 ]] || { echo "Usage: $0 SAMPLE GSM OUTDIR FASTQ..." >&2; exit 2; }
: "${G4_ROOT:?Set G4_ROOT}"
sample=$1; gsm=$2; out=$3; shift 3
mkdir -p "$out"
reads=$(IFS=,; printf '%s' "$*")
threads=${THREADS:-16}
# STAR's coordinate sorter needs more descriptors than the usual 1024 limit.
required=$((threads * 64 + 1024))
soft=$(ulimit -Sn)
if [[ "$soft" != unlimited ]] && ((soft < required)); then ulimit -Sn "$required"; fi
STAR --runThreadN "$threads"     --genomeDir \
    "${CSRNA_STAR_INDEX:-$G4_ROOT/ref/STAR_hg38_gencode_v46_basic}"     --readFilesIn "$reads" \
    --outFileNamePrefix "$out/$sample."     --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM \
    "${STAR_SORT_RAM:-16000000000}"     --outSAMattributes Standard     --outSAMattrRGline "ID:$gsm" \
    "SM:$sample" "LB:$gsm" "PL:ILLUMINA"
samtools index -@ "$threads" "$out/$sample.Aligned.sortedByCoord.out.bam"
