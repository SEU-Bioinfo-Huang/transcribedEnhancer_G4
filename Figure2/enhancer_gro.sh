#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/../dataprocess/profile_common.sh"
# Figure 2A and Figure S3: strand-specific GRO-seq across enhancer intervals.
CELL=${CELL:-HEPG2}
base=analysis/9v9/2analysis/1state_eRNA/2state_category
beds=(
    "$G4_ROOT/$base/3enhancer_state/${CELL}_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks.bed"
    "$G4_ROOT/$base/3enhancer_state/${CELL}_states_merged_enhancer_Notoverlap_csRNAseq_PINTs_merged_peaks.bed"
)
groups=('Transcribed enhancers' 'Non-transcribed enhancers')
samples=('GRO-seq plus' 'GRO-seq minus')
case "$CELL" in
    HEPG2)
        panel=Figure2A
        tracks=(
            "$G4_ROOT/dataprocess/6GROseq/3bamprocess/HEPG2.GROseq.GSM2428726.SRR5109940.CPM.smooth.plus.bw"
            "$G4_ROOT/dataprocess/6GROseq/3bamprocess/HEPG2.GROseq.GSM2428726.SRR5109940.CPM.smooth.minus.bw"
        )
        ;;
    K562)
        panel=FigureS3A
        tracks=(
            "$G4_ROOT/dataprocess/6GROseq/3bamprocess/K562.GROseq.GSM1480325.SRR1552484.CPM.smooth.plus.bw"
            "$G4_ROOT/dataprocess/6GROseq/3bamprocess/K562.GROseq.GSM1480325.SRR1552484.CPM.smooth.minus.bw"
        )
        ;;
    HEK293T)
        panel=FigureS3B
        tracks=(
            "$G4_ROOT/dataprocess/6GROseq/3bamprocess/HEK293T.GROseqrep1.GSM2428721.SRR5109935.CPM.smooth.plus.bw"
            "$G4_ROOT/dataprocess/6GROseq/3bamprocess/HEK293T.GROseqrep1.GSM2428721.SRR5109935.CPM.smooth.minus.bw"
        )
        ;;
    *) echo "CELL must be HEPG2, K562 or HEK293T" >&2; exit 1 ;;
esac
prepare_matrix "$base/5multiomic_comparison/${CELL}_merged_enhancer_comparison.GRO.mat.gz" "$panel" scale-regions
plot_profile "$panel" --startLabel 'Enhancer start' --endLabel 'Enhancer end'
