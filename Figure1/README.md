# Figure 1 and Figures S1–S2

Chromatin-state composition, enhancer transcription and mean chromatin profiles.

```bash
Rscript Figure1/state_composition.R
Rscript Figure1/enhancer_transcription.R
CELL=HEPG2 bash Figure1/enhancer_profiles.sh
CELL=K562 bash Figure1/enhancer_profiles.sh
CELL=HEK293T bash Figure1/enhancer_profiles.sh
```

The R scripts use PINTS parent peaks, state intervals and their intersections. Run the interval preparation in `dataprocess` first when starting from new peak calls. Profiles scale enhancer bodies to 10 kb with 3-kb flanks and 10-bp bins. Add `RECOMPUTE=1` to extract new matrices from the BED and bigWig files.
