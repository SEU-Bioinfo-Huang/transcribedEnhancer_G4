#!/usr/bin/env bash
# Keep replicate-supported peaks; use the default any (>=1 bp) overlap.
# Unidirectional peaks must overlap on the same strand.
# rep1_supported.bed retains the coordinates used for the manuscript.
set -euo pipefail

if [[ $# -lt 3 || $# -gt 4 ]]; then
    echo 'Usage: bash pints_replicate_intersection.sh REP1_PREFIX REP2_PREFIX OUTDIR [any|reciprocal50]' >&2
    exit 1
fi
command -v bedtools >/dev/null || { echo 'Error: bedtools is not in PATH.' >&2; exit 1; }
rep1_prefix=$1
rep2_prefix=$2
outdir=$3
mode=${4:-any}
overlap_options=()
case "$mode" in
    any) ;;
    reciprocal50) overlap_options=(-f 0.5 -r) ;;
    *) echo 'Error: mode must be any or reciprocal50.' >&2; exit 1 ;;
esac

for kind in divergent bidirectional unidirectional; do
    for prefix in "$rep1_prefix" "$rep2_prefix"; do
        file="${prefix}_${kind}_peaks.bed"
        [[ -r "$file" ]] || { echo "Error: cannot read $file" >&2; exit 1; }
    done
done
mkdir -p "$outdir"
work=$(mktemp -d "$outdir/.pints_overlap.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
printf 'type\trep1_input\trep2_input\trep1_supported\trep2_supported\toverlap_pairs\tmode\n' > "$outdir/summary.tsv"

make_proxy() {
    local source_file=$1 peak_type=$2 target_file=$3
    awk -F '\t' -v OFS='\t' -v kind="$peak_type" '
        NF == 0 || $0 ~ /^(#|track[[:space:]]|browser[[:space:]])/ { next }
        {
            if (NF < (kind == "unidirectional" ? 9 : 6) ||
                $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ || $3 <= $2) {
                print "Invalid PINTS record: " FILENAME ":" FNR > "/dev/stderr"; exit 1
            }
            if (kind == "unidirectional") {
                if ($6 != "+" && $6 != "-") {
                    print "Invalid strand: " FILENAME ":" FNR > "/dev/stderr"; exit 1
                }
                print $1,$2,$3,NR,0,$6
            } else {
                print $1,$2,$3,NR
            }
        }
    ' "$source_file" | LC_ALL=C sort -k1,1 -k2,2n -k3,3n -k4,4n > "$target_file"
}

for kind in divergent bidirectional unidirectional; do
    src1="${rep1_prefix}_${kind}_peaks.bed"
    src2="${rep2_prefix}_${kind}_peaks.bed"
    make_proxy "$src1" "$kind" "$work/rep1.bed"
    make_proxy "$src2" "$kind" "$work/rep2.bed"
    strand_options=()
    width=4
    if [[ "$kind" == unidirectional ]]; then
        strand_options=(-s)
        width=6
    fi

    if [[ -s "$work/rep1.bed" && -s "$work/rep2.bed" ]]; then
        bedtools intersect -a "$work/rep1.bed" -b "$work/rep2.bed" \
            -wo "${strand_options[@]}" "${overlap_options[@]}" > "$work/pairs.tsv"
    else
        : > "$work/pairs.tsv"
    fi

    pair_table="$outdir/${kind}.overlap_pairs.tsv"
    printf 'rep1_line\trep2_line\tchrom\trep1_start\trep1_end\trep2_start\trep2_end\toverlap_bp\tstrand\n' > "$pair_table"
    awk -F '\t' -v OFS='\t' -v w="$width" '
        { print $4,$(w+4),$1,$2,$3,$(w+2),$(w+3),$(2*w+1),(w==6 ? $6 : ".") }
    ' "$work/pairs.tsv" >> "$pair_table"
    awk -F '\t' '{print $4}' "$work/pairs.tsv" | sort -nu > "$work/rep1.ids"
    awk -F '\t' -v w="$width" '{print $(w+4)}' "$work/pairs.tsv" | sort -nu > "$work/rep2.ids"

    awk 'FILENAME==ARGV[1] {keep[$1]=1; next} FNR in keep' \
        "$work/rep1.ids" "$src1" > "$outdir/${kind}.rep1_supported.bed"
    awk 'FILENAME==ARGV[1] {keep[$1]=1; next} FNR in keep' \
        "$work/rep2.ids" "$src2" > "$outdir/${kind}.rep2_supported.bed"

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$kind" \
        "$(awk 'END{print NR+0}' "$work/rep1.bed")" \
        "$(awk 'END{print NR+0}' "$work/rep2.bed")" \
        "$(awk 'END{print NR+0}' "$work/rep1.ids")" \
        "$(awk 'END{print NR+0}' "$work/rep2.ids")" \
        "$(awk 'END{print NR+0}' "$work/pairs.tsv")" "$mode" >> "$outdir/summary.tsv"
done

cat "$outdir/summary.tsv"
echo "Saved results to: $outdir"
