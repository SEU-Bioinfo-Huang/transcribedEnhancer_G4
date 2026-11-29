#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/../dataprocess/profile_common.sh"
# Figure 1C-H and Figures S1/S2: 10-kb enhancer bodies with 3-kb flanks.
CELL=${CELL:-HEPG2}
base=analysis/9v9/2analysis/1state_eRNA/2state_category
beds=(
    "$G4_ROOT/$base/3enhancer_state/${CELL}_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks.bed"
    "$G4_ROOT/$base/3enhancer_state/${CELL}_states_merged_enhancer_Notoverlap_csRNAseq_PINTs_merged_peaks.bed"
)
groups=('Transcribed enhancers' 'Non-transcribed enhancers')
case "$CELL" in
    HEPG2)
        assays=(H3K27ac H3K4me1 ATAC H3K4me3 RNAPolII MNase)
        panels=(Figure1C Figure1D Figure1E Figure1F Figure1G Figure1H)
        assay_tracks=(
            "dataprocess/4Histone/3bamprocess/single/HepG2.H3K27ac.ChIPseq.SRR227575_SRR227576.CPM.smooth.bw"
            "dataprocess/4Histone/3bamprocess/paired/HepG2.H3K4me1.ChIPseq.newly.SRR16081323.CPM.smooth.bw"
            "dataprocess/2ATACseq/3bamprocess/HEPG2_ATAC_ENCLB050LMI_GSM5214559.CPM.smooth.bw"
            "dataprocess/4Histone/3bamprocess/single/HepG2.H3K4me3.ChIPseq.SRR5338969.CPM.smooth.bw"
            "dataprocess/4Histone/3bamprocess/PolII/HEPG2.RNAPolII.GSM822284CPM.smooth.bw"
            "dataprocess/4Histone/3bamprocess/MNase/HEPG2.MNase.GSM3718063.CPM.smooth.bw"
        )
        ;;
    K562)
        assays=(H3K27ac H3K4me1 ATAC H3K4me3 RNAPolII MNase)
        panels=(FigureS1A FigureS1B FigureS1C FigureS1D FigureS1E FigureS1F)
        assay_tracks=(
            "dataprocess/4Histone/3bamprocess/single/K562.H3K27ac.ChIPseq.SRR227385_SRR227386.CPM.smooth.bw"
            "dataprocess/4Histone/3bamprocess/single/K562.H3K4me1.ChIPseq.SRR227464_SRR227465.CPM.smooth.bw"
            "dataprocess/2ATACseq/3bamprocess/K562_ATAC_ENCLB674HYQ_GSM5214756.CPM.smooth.bw"
            "dataprocess/4Histone/3bamprocess/single/K562.H3K4me3.ChIPseq.SRR5339104.CPM.smooth.bw"
            "dataprocess/4Histone/3bamprocess/PolII/K562.RNAPolII.GSM822275CPM.smooth.bw"
            "dataprocess/4Histone/3bamprocess/MNase/K562.MNase.GSM920557CPM.smooth.bw"
        )
        ;;
    HEK293T)
        assays=(H3K27ac H3K4me1 ATAC H3K4me3 RNAPolII)
        panels=(FigureS2A FigureS2B FigureS2C FigureS2D FigureS2E)
        assay_tracks=(
            "dataprocess/4Histone/3bamprocess/single/HEK293T.H3K27ac.ChIPseq.SRR14879752.CPM.smooth.bw"
            "dataprocess/4Histone/3bamprocess/single/HEK293T.H3K4me1.ChIPseq.SRR14879753.CPM.smooth.bw"
            "dataprocess/2ATACseq/3bamprocess/HEK293T_ATAC_GSM5395701_SRR14879750.CPM.smooth.bw"
            "dataprocess/4Histone/3bamprocess/single/HEK293T.H3K4me3.ChIPseq.SRR14879757.CPM.smooth.bw"
            "dataprocess/4Histone/3bamprocess/PolII/HEK293T.POLIIChIP.GSM5395710.SRR14879759CPM.smooth.bw"
        )
        ;;
    *) echo "CELL must be HEPG2, K562 or HEK293T" >&2; exit 1 ;;
esac
for i in "${!assays[@]}"; do
    assay=${assays[$i]}
    tracks=("$G4_ROOT/${assay_tracks[$i]}")
    samples=("$assay")
    prepare_matrix "$base/5multiomic_comparison/${CELL}_merged_enhancer_comparison.$assay.mat.gz" "${panels[$i]}" scale-regions
    plot_profile "${panels[$i]}" --startLabel 'Enhancer start' --endLabel 'Enhancer end'
done
