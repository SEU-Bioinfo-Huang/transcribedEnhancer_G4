#!/usr/bin/env bash
# Usage: ssg4_split_strands.sh deduplicated.bam OUTPREFIX
# R1plus: flags 99/147; R1minus: flags 83/163. Require both mates.
set -euo pipefail
[[ $# == 2 ]] || { echo "Usage: $0 BAM OUTPREFIX" >&2; exit 2; }
prefix=$2; threads=${THREADS:-12}
mkdir -p "$(dirname "$prefix")"
work=$(mktemp -d "$(dirname "$prefix")/.strand.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
samtools view -b -q 10 -e 'flag == 99 || flag == 147 || flag == 83 || flag == 163' "$1" |     \
    samtools sort -n -@ "$threads" -o "$work/name.bam" -
samtools view "$work/name.bam" | awk 'BEGIN{FS="\t"}
$1 != previous {
    if(n==2 && ((n99==1 && n147==1) || (n83==1 && n163==1))) print previous;
    previous=$1; n=n99=n147=n83=n163=0;
}
{n++; if($2==99) n99++; if($2==147) n147++; if($2==83) n83++; if($2==163) n163++;}
END{if(n==2 && ((n99==1 && n147==1) || (n83==1 && n163==1))) print previous;}
' > "$work/names.txt"
samtools view -b -N "$work/names.txt" -o "$work/complete.bam" "$work/name.bam"
samtools view -u -e 'flag == 99 || flag == 147' "$work/complete.bam" |     samtools sort -@ \
    "$threads" -o "$prefix.R1plus.bam" -
samtools view -u -e 'flag == 83 || flag == 163' "$work/complete.bam" |     samtools sort -@ \
    "$threads" -o "$prefix.R1minus.bam" -
samtools sort -@ "$threads" -o "$prefix.unstranded.bam" "$work/complete.bam"
for strand in unstranded R1plus R1minus; do samtools index "$prefix.$strand.bam"; done
bedtools bamtobed -bedpe -mate1 -i "$work/complete.bam" |     awk \
    'BEGIN{OFS="\t"} $1==$4 && $2>=0 && $5>=0 {
        start=($2<$5?$2:$5); end=($3>$6?$3:$6);
        if(end>start) print $1,start,end,$7,$8,$9
    }' | LC_ALL=C sort -k1,1 -k2,2n > "$prefix.unstranded.fragments.bed"
awk '$6=="+"' "$prefix.unstranded.fragments.bed" > "$prefix.R1plus.fragments.bed"
awk '$6=="-"' "$prefix.unstranded.fragments.bed" > "$prefix.R1minus.fragments.bed"
