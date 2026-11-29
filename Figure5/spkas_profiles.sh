#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/../dataprocess/profile_common.sh"
# Figure S6: spKAS-seq replicate 1 (SRR17385311), one plot per eTSS strand.
base=analysis/9v9/2analysis/1state_eRNA/3TSS_comparison/3TSSG4/6eRNA_cate_G4signal
tracks=(
    "$G4_ROOT/dataprocess/11spKAS/5bw/HepG2_spKASseq_rep1_SRR17385311.plus.cpm.bw"
    "$G4_ROOT/dataprocess/11spKAS/5bw/HepG2_spKASseq_rep1_SRR17385311.minus.cpm.bw"
)
samples=('spKAS-seq plus' 'spKAS-seq minus')
groups=('Plus-strand eTSSs' 'Minus-strand eTSSs')
for mode in bidirectional unidirectional; do
    stem="HEPG2_states_merged_enhancer_overlap_csRNAseq_PINTs_${mode}_peaks"
    beds=("$G4_ROOT/$base/${stem}_TSS_plus.bed" "$G4_ROOT/$base/${stem}_TSS_minus.bed")
    prepare_matrix "$base/${stem}_category.spKASseq_comparison.mat.gz" "HepG2_${mode}_spKAS" reference-point
    plot_profile "HepG2_${mode}_spKAS" --perGroup --refPointLabel eTSS
done
