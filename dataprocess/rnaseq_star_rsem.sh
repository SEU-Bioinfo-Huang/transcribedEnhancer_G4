#!/usr/bin/env bash
# Usage: rnaseq_star_rsem.sh SAMPLE OUTDIR R1.fastq [R2.fastq]
# Use the matched hg38 STAR and RSEM transcript indices from the expression analysis.
set -euo pipefail
[[ $# == 3 || $# == 4 ]] || { echo "Usage: $0 SAMPLE OUTDIR R1 [R2]" >&2; exit 2; }
: "${RNA_STAR_INDEX:?Set RNA_STAR_INDEX}"
: "${RSEM_REFERENCE:?Set RSEM_REFERENCE to the RSEM index prefix}"
sample=$1; out=$2; shift 2
mkdir -p "$out"
reads=("$1"); paired=()
if [[ $# == 2 ]]; then reads+=("$2"); paired=(--paired-end); fi
compression=()
[[ "$1" == *.gz ]] && compression=(--readFilesCommand zcat)
STAR --runThreadN "${THREADS:-8}" --twopassMode Basic     --genomeDir "$RNA_STAR_INDEX" \
    --readFilesIn "${reads[@]}" "${compression[@]}"     --outFileNamePrefix "$out/$sample." \
    --outFilterType BySJout     --outFilterMultimapNmax 1 --outFilterMismatchNmax 2     --outSAMtype \
    BAM Unsorted --quantMode TranscriptomeSAM GeneCounts
rsem-calculate-expression "${paired[@]}" --no-bam-output -p "${THREADS:-8}"     --bam \
    "$out/$sample.Aligned.toTranscriptome.out.bam" "$RSEM_REFERENCE" "$out/$sample"
