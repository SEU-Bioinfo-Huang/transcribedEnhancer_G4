"""Parameters for the TSS-oriented heatmap in Figure 4E."""
from pathlib import Path
import os

CODE_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = Path(os.environ['G4_ROOT']).expanduser().resolve()
OUTPUT_DIR = Path(os.environ.get('G4_OUTPUT', 'results')) / 'figures/strand_heatmap'
ANALYSIS_DIR = PROJECT_ROOT / 'analysis/9v9'
GROUPS_RELATIVE = Path('2analysis/1state_eRNA/3TSS_comparison/3TSSG4/3strandG4')
SOURCE_DIR = Path(os.environ.get('G4_TSS_GROUPS', str(ANALYSIS_DIR / GROUPS_RELATIVE)))
NEW_SOURCE_DIR = Path(os.environ.get('G4_OUTPUT', 'results')) / GROUPS_RELATIVE
TRACK_FILE = CODE_DIR / 'tracks.tsv'
CELLS = ('HEPG2', 'K562')
CELL_LABELS = {'HEPG2': 'HepG2', 'K562': 'K562'}
PEAK_FOLDERS = {'bidirectional': '1bidirectional', 'unidirectional': '2unidirectional'}
G4_REPLICATES = {'HEPG2': 'rep12', 'K562': 'rep123'}
GROUP_ORDER = ('same_only', 'opposite_only', 'both', 'none')
GROUP_LABELS = {'same_only': 'Same-strand only', 'opposite_only': 'Opposite-strand only',
                'both': 'Both strands', 'none': 'No G4 overlap'}
FIGURE_SETS = {'stacked': ['bidirectional', 'unidirectional']}

# Negative-strand TSS windows are reversed; paired channels become same/opposite.
FLANK_BP = 1500
BIN_BP = 10
WORKERS = int(os.environ.get('THREADS', '4'))
SORT_WINDOW_BP = 250
SORT_BY = 'csRNA'
COLOR_QUANTILE = 0.95
COLOR_QUANTILES = {
    'csRNA-seq': 0.90, 'ssG4': 0.97, 'GRO-seq': 0.95, 'ATAC': 0.95,
    'H3K27ac': 0.95, 'H3K4me1': 0.97, 'H3K4me3': 0.95,
    'EP300': 0.95, 'RNAPolII': 0.95,
}
ZMAX = {}
ZMAX_BY_CELL = {
    'HEPG2': {'csRNA-seq': 1.0, 'ssG4': 0.5, 'GRO-seq': 1.0, 'ATAC': 2.0,
              'H3K27ac': 3.5, 'H3K4me1': 1.0, 'H3K4me3': 0.5,
              'EP300': 0.5, 'RNAPolII': 1.0},
    'K562': {'csRNA-seq': 1.0, 'ssG4': 0.5, 'GRO-seq': 1.0, 'ATAC': 1.5,
             'H3K27ac': 2.5, 'H3K4me1': 1.0, 'H3K4me3': 0.5,
             'EP300': 1.0, 'RNAPolII': 1.0},
}
# csRNA is displayed as same minus opposite after replicate averaging.
CSRNA_DISPLAY = 'signed'
SIGNED_CSRNA_COLORS = ('#2166AC', '#FFFFFF', '#B2182B')
STRAND_LABELS = {'same': 'plus', 'opposite': 'minus', 'unstranded': ''}
CHANNEL_COLORS = {}
HEATMAP_HEIGHT_MM = 64
STACKED_SECTION_HEIGHT_MM = {'bidirectional': 48, 'unidirectional': 24}
STACKED_GAP_MM = 8
STACKED_LEFT_MARGIN_MM = 35
MIN_GROUP_HEIGHT_MM = 6
FIGURE_WIDTH_MM = 183
DPI = 600

# Coverage gaps inside a valid chromosome are zero; missing chromosomes are NaN.
SPARSE_GAPS = 'zero'
EXPECTED_CHR1_LENGTH = 248956422


def tss_file(cell, peak_type):
    relative = (Path(PEAK_FOLDERS[peak_type]) / '4tables' /
                f'{cell}_states_merged_enhancer_overlap_csRNAseq_PINTs_{peak_type}_peaks_strandG4_TSS_groups.csv')
    new_file = NEW_SOURCE_DIR / relative
    if not os.environ.get('G4_TSS_GROUPS') and new_file.is_file():
        return new_file
    return SOURCE_DIR / relative
