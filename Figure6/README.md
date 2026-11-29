# Figure 6

Transcription factor motifs across transcriptional modes, RNA strands and G4 classes.

To summarize existing HOMER/FIMO results and draw the heatmaps:

```bash
Rscript Figure6/run_tf_motifs.R
```

To repeat sequence preparation and motif analysis, set `HG38_FASTA`, `HOMER_DB` and `JASPAR_MEME`, then run:

```bash
bash Figure6/run_motif_scan.sh prepare
bash Figure6/run_motif_scan.sh scan
bash Figure6/run_motif_scan.sh homer
bash Figure6/run_motif_scan.sh summarize
bash Figure6/run_motif_scan.sh compare
Rscript Figure6/run_tf_motifs.R
```

TSS windows extend from −150 to +50 bp relative to RNA direction. HOMER uses five dinucleotide-shuffled background sequences per TSS; FIMO uses site P < 10⁻⁴ with JASPAR2022 CORE vertebrate motifs. The scripts retain the original group-size thresholds and multiple-testing correction. `denovo` and `denovo_summary` are optional stages for the accompanying sequence-motif analysis.
