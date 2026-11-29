# Figure 2 and Figure S3

Enhancer-associated target expression and nascent transcription.

```bash
Rscript Figure2/run_target_expression.R
CELL=HEPG2 bash Figure2/enhancer_gro.sh
CELL=K562 bash Figure2/enhancer_gro.sh
CELL=HEK293T bash Figure2/enhancer_gro.sh
```

The R analysis uses promoter-linked Hi-C contacts for HepG2/K562, nearest active TSSs for HEK293T, cell-line TPM files and the TCGA-LIHC TPM dataset. Paths are defined in `target_config.R`. Arguments `targets`, `cell` and `tcga` run individual stages.

Expression comparisons retain the original exclusive gene sets and paired patient summaries. GRO profiles use the same scaled enhancer intervals as Figure 1. Add `RECOMPUTE=1` to rebuild their matrices.
