#!/usr/bin/env bash
# Shared settings for the deepTools figure scripts.
: "${G4_ROOT:?Set G4_ROOT to the G4 project data directory}"
OUTDIR=${OUTDIR:-${G4_OUTPUT:-$PWD/results}/figures}
THREADS=${THREADS:-4}
RECOMPUTE=${RECOMPUTE:-0}
mkdir -p "$OUTDIR"


# Use newly classified BED files when rebuilding a matrix.
resolve_bed() {
    local original=$1 relative candidate name folder
    relative=${original#"$G4_ROOT/analysis/9v9/"}
    if [[ "$relative" == "$original" ]]; then
        printf '%s\n' "$original"
        return
    fi
    name=${relative##*/}
    case "$relative" in
        */6eRNA_cate_G4signal/*_bidirectional_peaks_TSS_*.bed) folder=2bidirectional ;;
        */6eRNA_cate_G4signal/*_unidirectional_peaks_TSS_*.bed) folder=3unidirectinal ;;
        *) folder= ;;
    esac
    if [[ -n "$folder" ]]; then
        candidate="${G4_OUTPUT:-$PWD/results}/2analysis/1state_eRNA/3TSS_comparison/1TSScategory/$folder/$name"
        if [[ -f "$candidate" ]]; then
            printf '%s\n' "$candidate"
            return
        fi
    fi
    candidate="${G4_OUTPUT:-$PWD/results}/$relative"
    if [[ -f "$candidate" ]]; then
        printf '%s\n' "$candidate"
    else
        printf '%s\n' "$original"
    fi
}

prepare_matrix() {
    local source=$1 name=$2 mode=$3
    MATRIX="$G4_ROOT/$source"
    if [[ "$RECOMPUTE" == 1 ]]; then
        MATRIX="$OUTDIR/$name.mat.gz"
        local mode_args=() selected_beds=() bed
        for bed in "${beds[@]}"; do
            selected_beds+=("$(resolve_bed "$bed")")
        done
        if [[ "$mode" == scale-regions ]]; then
            mode_args=(--regionBodyLength 10000)
        else
            mode_args=(--referencePoint center)
        fi
        computeMatrix "$mode" "${mode_args[@]}" \
            -R "${selected_beds[@]}" -S "${tracks[@]}" \
            -b 3000 -a 3000 --binSize 10 --numberOfProcessors "$THREADS" \
            --sortRegions keep --averageTypeBins mean -o "$MATRIX"
    fi
    [[ -f "$MATRIX" ]] || { echo "Missing matrix: $MATRIX" >&2; exit 1; }
}

plot_profile() {
    local name=$1
    shift
    plotProfile -m "$MATRIX" -out "$OUTDIR/$name.pdf" \
        --outFileNameData "$OUTDIR/$name.profile.tsv" \
        --averageType mean --plotType lines --plotHeight 6 --plotWidth 7 \
        --samplesLabel "${samples[@]}" --regionsLabel "${groups[@]}" \
        --colors '#D27669' '#426A99' --yAxisLabel 'Mean CPM' \
        --legendLocation upper-right "$@"
}
