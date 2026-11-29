#!/usr/bin/env bash
# Usage: spkas_single_end.sh SAMPLE OUTDIR reads.fastq.gz
# Single-end HepG2 spKAS-seq used in Figure S6 (GSM5766264/SRR17385311).
set -euo pipefail
[[ $# == 3 ]] || { echo "Usage: $0 SAMPLE OUTDIR FASTQ" >&2; exit 2; }
: "${G4_ROOT:?Set G4_ROOT}"
sample=$1; out=$2; threads=${THREADS:-8}
mkdir -p "$out/trimmed"
trim_galore --length 30 --gzip --output_dir "$out/trimmed" --basename "$sample" "$3"
bowtie2 -p "$threads" -x "${BOWTIE2_INDEX:-$G4_ROOT/ref/bowtie2/hg38}"     -U \
    "$out/trimmed/${sample}_trimmed.fq.gz" 2> "$out/$sample.align.log" |     samtools sort -@ \
    "$threads" -o "$out/$sample.sorted.bam" -
picard_cmd=(picard)
if [[ -n "${PICARD_JAR:-}" ]]; then picard_cmd=(java -jar "$PICARD_JAR"); fi
"${picard_cmd[@]}" MarkDuplicates I="$out/$sample.sorted.bam" O="$out/$sample.dedup.bam"     \
    M="$out/$sample.duplicate_metrics.txt" REMOVE_DUPLICATES=true VALIDATION_STRINGENCY=LENIENT
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
sizes=${CHROM_SIZES:-$G4_ROOT/ref/hg38.chrom.sizes}
python3 "$here/spkas_extend_reads.py" "$out/$sample.dedup.bam" "$sizes" |     bedtools intersect -a \
    stdin -b "${BLACKLIST:-$G4_ROOT/ref/ENCFF356LFX.bed}" -v |     LC_ALL=C sort -k1,1 -k2,2n > \
    "$out/$sample.all.fragments.bed"
total=$(wc -l < "$out/$sample.all.fragments.bed")
((total > 0)) || { echo 'No fragments' >&2; exit 1; }
for strand in plus minus; do
    symbol=+; [[ "$strand" == minus ]] && symbol=-
    awk -v s="$symbol" '$6==s' "$out/$sample.all.fragments.bed" > "$out/$sample.$strand.fragments.bed"
    bedtools genomecov -bg -i "$out/$sample.$strand.fragments.bed" -g "$sizes" |         awk -v \
    n="$total" 'BEGIN{OFS="\t"} {printf "%s\t%s\t%s\t%.12g\n",$1,$2,$3,$4*1000000/n}' |         \
    LC_ALL=C sort -k1,1 -k2,2n > "$out/$sample.$strand.cpm.bedgraph"
    bedGraphToBigWig "$out/$sample.$strand.cpm.bedgraph" "$sizes" "$out/$sample.$strand.cpm.bw"
done
