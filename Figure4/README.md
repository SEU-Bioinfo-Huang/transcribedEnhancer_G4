# Figure 4

Enhancer transcriptional modes, strand-specific G4 groups and the TSS-oriented heatmap.

```bash
Rscript Figure4/run_strand_g4.R
python3 Figure4/make_matrix.py --cells HEPG2
python3 Figure4/plot_heatmap.py --cells HEPG2
```

The R scripts generate the hierarchy and donut panels. The Python scripts use the tracks in `tracks.tsv` and the resulting TSS groups. Signal windows extend 1.5 kb on each side of the TSS, with 10-bp bins. Minus-strand windows are reversed and paired channels are exchanged to show signal relative to RNA direction. GRO tracks are converted to a common library denominator before this comparison.

To plot the existing heatmap matrix without extracting signal again:

```bash
python3 Figure4/plot_heatmap.py --cells HEPG2 --matrix-dir \
  "$G4_ROOT/analysis/9v9/2analysis/1state_eRNA/3TSS_comparison/3TSSG4/4eRNA_strandG4/2matrix"
```
