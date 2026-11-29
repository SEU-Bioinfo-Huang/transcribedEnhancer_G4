#!/usr/bin/env bash
# hg38 FASTA and GENCODE v46 basic GTF; STAR 2.7.11b.
set -euo pipefail
: "${G4_ROOT:?Set G4_ROOT to the local project directory}"
fasta=${GENOME_FASTA:-$G4_ROOT/ref/hg38.fa}
gtf=${GENE_GTF:-$G4_ROOT/ref/gencode.v46.basic.annotation.gtf}
index=${CSRNA_STAR_INDEX:-$G4_ROOT/ref/STAR_hg38_gencode_v46_basic}
mkdir -p "$index"
STAR --runMode genomeGenerate --runThreadN "${THREADS:-16}"     --genomeDir "$index" \
    --genomeFastaFiles "$fasta"     --sjdbGTFfile "$gtf" --sjdbOverhang 100
