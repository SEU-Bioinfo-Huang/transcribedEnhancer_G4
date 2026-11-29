# Figure 5 and Figures S4–S6

G4, GRO-seq, chromatin and spKAS-seq profiles at bidirectional and unidirectional HepG2 initiation sites.

```bash
bash Figure5/direction_profiles.sh
bash Figure5/spkas_profiles.sh
```

Profiles include all TSSs in each transcriptional class. Minus-strand windows are reversed; signal names retain their genomic-strand identity. Windows extend 3 kb on each side of the TSS, with 10-bp bins. The spKAS profiles use the single-end library SRR17385311.

Set `RECOMPUTE=1` to rebuild matrices from the selected BED and bigWig files. Newly generated TSS classifications under `G4_OUTPUT` take precedence when rebuilding.
