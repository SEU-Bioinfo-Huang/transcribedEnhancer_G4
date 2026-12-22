# G4 organization and enhancer transcription

Code for [*G-Quadruplex Marks Enhancer Transcriptional Activity*](https://doi.org/10.3390/biom16121857), *Biomolecules* 2026, 16(12), 1857 (DOI: `10.3390/biom16121857`).

| Folder | Analysis |
|---|---|
| `dataprocess` | Read trimming, alignment, signal tracks, peak calling and interval preparation |
| `Figure1` | Enhancer transcription and chromatin profiles; Figures S1–S2 |
| `Figure2` | Enhancer-associated target genes, expression and GRO-seq; Figure S3 |
| `Figure3` | Sequence motifs, G4 overlap and chromatin profiles at initiation sites |
| `Figure4` | Transcriptional modes, strand-specific G4 groups and the oriented heatmap |
| `Figure5` | G4, GRO-seq and spKAS-seq profiles by RNA direction; Figures S4–S6 |
| `Figure6` | Transcription factor motif enrichment and heatmaps |

Each folder contains the relevant scripts and commands. The scripts produce figure panels and numerical results; the manuscript panels were assembled separately.

## Paths and inputs

Run the commands from this folder. Copy `dataprocess/paths.example.sh` to `dataprocess/paths.sh`, edit the paths and load it:

```bash
source dataprocess/paths.sh
```

`G4_ROOT` points to the data directory containing `dataprocess/`, `analysis/9v9/` and the earlier Hi-C/target annotations used in this study. `G4_OUTPUT` specifies a separate results directory. Public accessions are listed in `dataprocess/datasets.tsv`; the supplementary tables provide the input and sample details. Sequencing reads, reference genomes, BED files, BAMs, bigWigs and signal matrices are stored separately from this code folder.

Preprocessing scripts take an output directory or filename prefix. For a new dataset, update the BED/bigWig paths in the figure scripts and `Figure4/tracks.tsv` to those outputs, or retain the project filenames shown there.

For interval analyses, start with `dataprocess/prepare_intervals.R` and `dataprocess/intersect_enhancers.sh`, then follow the commands in the figure folders. Analysis scripts use newly generated intermediate files when available and otherwise read the processed data under `G4_ROOT`.

The profile scripts reuse the saved deepTools matrices by default. Set `RECOMPUTE=1` to calculate them from the specified BED and bigWig files. HepG2 GRO-seq profiles use GSM2428726/SRR5109940.

## Software

The scripts use Bash, R and Python, together with the sequencing tools called in each script. Recorded versions are listed in `dataprocess/software_versions.tsv`. R packages include ggplot2, GenomicRanges, ChIPseeker, GenomicFeatures, AnnotationDbi, TxDb.Hsapiens.UCSC.hg38.knownGene and org.Hs.eg.db; motif plots also use ragg and svglite. Python signal plots use NumPy, pandas, matplotlib and pyBigWig; motif analyses also use SciPy, pysam and statsmodels.

Use the matching hg38 reference and annotation for each alignment stage. Bulk RNA-seq uses the existing STAR/RSEM reference pair from the earlier study. Motif analyses require HOMER 5.1 and the JASPAR2022 CORE vertebrate database. The original deepTools matrix-generation version was not recorded; the profile commands were checked with deepTools 3.5.4.

Please cite the accompanying manuscript and the original datasets and software when using these analyses. The earlier enhancer study is Huang et al., *International Journal of Biological Macromolecules* (2026), [doi:10.1016/j.ijbiomac.2025.150074](https://doi.org/10.1016/j.ijbiomac.2025.150074).
