#!/usr/bin/env bash
# Usage: ssg4_trim.sh SAMPLE OUTDIR R1.fastq R2.fastq
set -euo pipefail
[[ $# == 4 ]] || { echo "Usage: $0 SAMPLE OUTDIR R1 R2" >&2; exit 2; }
: "${SSG4_ADAPTERS:?Set SSG4_ADAPTERS to TruSeq3-PE-2.fa}"
: "${SSG4_PAIR_SCRIPT:?Set SSG4_PAIR_SCRIPT to ssG4-main/creat_pair_reads.pl}"
sample=$1; out=$2; threads=${THREADS:-20}
mkdir -p "$out"
prefix="$out/$sample"
trimmomatic PE -phred33 -threads "$threads" -quiet "$3" "$4"     "$prefix.R1.pair.fq" \
    "$prefix.R1.unpair.fq"     "$prefix.R2.pair.fq" "$prefix.R2.unpair.fq"     \
    "ILLUMINACLIP:$SSG4_ADAPTERS:2:30:10:8:true"     LEADING:15 TRAILING:10 SLIDINGWINDOW:4:15 \
    MINLEN:30
cutadapt -j "$threads" -g 'G{150}' -e 0.15 -n 3 -m 30     -o "$prefix.R2.rmPoly.fq" \
    "$prefix.R2.pair.fq"
cutadapt -j "$threads" -u 10 -m 30 -o "$prefix.R2.trim.fq" "$prefix.R2.rmPoly.fq"
cutadapt -j "$threads" -a 'C{150}' -e 0.15 -n 3 -m 30     -o "$prefix.R1.rmPoly.fq" \
    "$prefix.R1.pair.fq"
cutadapt -j "$threads" -u -10 -m 30 -o "$prefix.R1.trim.fq" "$prefix.R1.rmPoly.fq"
# Restore read pairs after the independent R1/R2 trimming steps.
perl "$SSG4_PAIR_SCRIPT" "$prefix.R1.trim.fq" "$prefix.R2.trim.fq"     "$prefix.R1.trim.fq" \
    "$prefix.R2.trim.fq"
