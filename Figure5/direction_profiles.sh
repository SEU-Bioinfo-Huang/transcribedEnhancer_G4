#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/../dataprocess/profile_common.sh"
# Figure 5 and Figures S4/S5. Negative-strand BED windows are reversed by
# computeMatrix; bigWig plus/minus channels retain their genomic strand labels.
base=analysis/9v9/2analysis/1state_eRNA/3TSS_comparison/3TSSG4/6eRNA_cate_G4signal
tracks=(
    "$G4_ROOT/dataprocess/9ssG4/5bw/merged/HepG2_ssG4seq_rep12.CPM.smooth.plus.bw"
    "$G4_ROOT/dataprocess/9ssG4/5bw/merged/HepG2_ssG4seq_rep12.CPM.smooth.minus.bw"
    "$G4_ROOT/dataprocess/2ATACseq/3bamprocess/HEPG2_ATAC_ENCLB050LMI_GSM5214559.CPM.smooth.bw"
    "$G4_ROOT/dataprocess/4Histone/3bamprocess/single/HepG2.H3K27ac.ChIPseq.SRR227575_SRR227576.CPM.smooth.bw"
    "$G4_ROOT/dataprocess/4Histone/3bamprocess/paired/HepG2.H3K4me1.ChIPseq.newly.SRR16081323.CPM.smooth.bw"
    "$G4_ROOT/dataprocess/4Histone/3bamprocess/single/HepG2.H3K4me3.ChIPseq.SRR5338969.CPM.smooth.bw"
    "$G4_ROOT/dataprocess/4Histone/3bamprocess/single/HepG2.EP300.ChIPseq.SRR14103938.CPM.smooth.bw"
    "$G4_ROOT/dataprocess/4Histone/3bamprocess/PolII/HEPG2.RNAPolII.GSM822284CPM.smooth.bw"
    "$G4_ROOT/dataprocess/6GROseq/3bamprocess/HEPG2.GROseq.GSM2428726.SRR5109940.CPM.smooth.plus.bw"
    "$G4_ROOT/dataprocess/6GROseq/3bamprocess/HEPG2.GROseq.GSM2428726.SRR5109940.CPM.smooth.minus.bw"
)
samples=('G4 plus' 'G4 minus' ATAC H3K27ac H3K4me1 H3K4me3 EP300 RNAPolII 'GRO-seq plus' 'GRO-seq minus')
groups=('Plus-strand eTSSs' 'Minus-strand eTSSs')
for mode in bidirectional unidirectional; do
    stem="HEPG2_states_merged_enhancer_overlap_csRNAseq_PINTs_${mode}_peaks"
    beds=("$G4_ROOT/$base/${stem}_TSS_plus.bed" "$G4_ROOT/$base/${stem}_TSS_minus.bed")
    prepare_matrix "$base/${stem}_category.multiomic_comparison.mat.gz" "HepG2_${mode}" reference-point
    plot_profile "HepG2_${mode}" --refPointLabel eTSS --numPlotsPerRow 5
done
