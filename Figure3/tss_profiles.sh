#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/../dataprocess/profile_common.sh"
# Figure 3C/D: individual HepG2 eTSSs, 3-kb flanks and 10-bp bins.
tracks=(
    "$G4_ROOT/dataprocess/9ssG4/5bw/merged/HepG2_ssG4seq_rep12.CPM.smooth.bw"
    "$G4_ROOT/dataprocess/2ATACseq/3bamprocess/HEPG2_ATAC_ENCLB050LMI_GSM5214559.CPM.smooth.bw"
    "$G4_ROOT/dataprocess/4Histone/3bamprocess/single/HepG2.H3K27ac.ChIPseq.SRR227575_SRR227576.CPM.smooth.bw"
    "$G4_ROOT/dataprocess/4Histone/3bamprocess/paired/HepG2.H3K4me1.ChIPseq.newly.SRR16081323.CPM.smooth.bw"
    "$G4_ROOT/dataprocess/4Histone/3bamprocess/single/HepG2.H3K4me3.ChIPseq.SRR5338969.CPM.smooth.bw"
    "$G4_ROOT/dataprocess/4Histone/3bamprocess/single/HepG2.EP300.ChIPseq.SRR14103938.CPM.smooth.bw"
    "$G4_ROOT/dataprocess/4Histone/3bamprocess/PolII/HEPG2.RNAPolII.GSM822284CPM.smooth.bw"
)
samples=(G4 ATAC H3K27ac H3K4me1 H3K4me3 EP300 RNAPolII)
beds=(
    "$G4_ROOT/analysis/9v9/2analysis/1state_eRNA/3TSS_comparison/1TSScategory/1merged/HEPG2_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks_TSS.bed"
)
prepare_matrix "analysis/9v9/2analysis/1state_eRNA/3TSS_comparison/2unstrandG4comparison/HEPG2_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks_TSS.multiomic.comparison2.mat.gz" Figure3C reference-point
plotHeatmap -m "$MATRIX" -out "$OUTDIR/Figure3C.pdf" \
    --colorList 'white,#1B2E69' 'white,#67C1B0' 'white,#C15099' \
        'white,#5C2466' 'white,#BA55D3' 'white,#70161b' 'white,#634340' \
    --heatmapHeight 10 --heatmapWidth 3 --whatToShow 'heatmap and colorbar' \
    --samplesLabel "${samples[@]}" --zMax 0.8

beds=(
    "$G4_ROOT/analysis/9v9/2analysis/1state_eRNA/3TSS_comparison/3TSSG4/1TSSoverlapG4/2TSS_level/HEPG2_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks_TSS_overlap_unstrand_G4_peaks.bed"
    "$G4_ROOT/analysis/9v9/2analysis/1state_eRNA/3TSS_comparison/3TSSG4/1TSSoverlapG4/2TSS_level/HEPG2_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks_TSS_Notoverlap_unstrand_G4_peaks.bed"
)
gro=(
    "$G4_ROOT/dataprocess/6GROseq/3bamprocess/HEPG2.GROseq.GSM2428726.SRR5109940.CPM.smooth.plus.bw"
    "$G4_ROOT/dataprocess/6GROseq/3bamprocess/HEPG2.GROseq.GSM2428726.SRR5109940.CPM.smooth.minus.bw"
)
tracks+=("${gro[@]}")
samples+=('GRO-seq plus' 'GRO-seq minus')
groups=('G4-overlapping eTSSs' 'eTSSs without G4 overlap')
prepare_matrix "analysis/9v9/2analysis/1state_eRNA/3TSS_comparison/3TSSG4/2multiomic_comparison/HEPG2_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks_TSS_overlap_unstrand_G4_peaks.TSS_multiomic_comparison.mat.gz" Figure3D reference-point
plot_profile Figure3D --refPointLabel eTSS --numPlotsPerRow 3
