# Figure 3

Sequence motifs, G4 overlap and chromatin profiles at enhancer initiation sites.

```bash
Rscript Figure3/classify_tss.R
bash Figure3/intersect_g4.sh
Rscript Figure3/classify_g4_overlap.R
bash Figure3/tss_profiles.sh
```

TSSs are linked to enhancer-associated parent peaks. G4 classification uses at least 1 bp of overlap with the retained peak sets. The heatmap and profiles use 3-kb windows on each side of the TSS and 10-bp bins; set `RECOMPUTE=1` to rebuild the matrices.

For the parent-region motifs in panel A:

```bash
Rscript Figure3/prepare_parent_motifs.R
bash Figure3/run_parent_meme.sh HEPG2
bash Figure3/run_parent_meme.sh K562
bash Figure3/run_parent_meme.sh HEK293T
```

Set `HG38_FASTA` for sequence extraction. MEME retains the original DNA, reverse-complement, E-value and motif-width settings.
