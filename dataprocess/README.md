# Data processing

Set the paths in `paths.example.sh` and use a separate directory for outputs. The scripts require the tools listed in `software_versions.tsv` to be available in `PATH`. Picard may be provided as the `picard` command or through `PICARD_JAR`.

## csRNA-seq

Trim each run with `csrna_trim.sh FASTQ OUTDIR`. Pass all trimmed runs from the same library to STAR, then call PINTS with the matched input:

```bash
bash dataprocess/csrna_star_index.sh
bash dataprocess/csrna_align.sh SAMPLE GSM "$G4_OUTPUT/csrna/alignment" trimmed.fastq
bash dataprocess/pints_call.sh EXP_STAR.bam INPUT_STAR.bam SAMPLE "$G4_OUTPUT/csrna/peaks"
bash dataprocess/pints_replicate_intersection.sh REP1_PREFIX REP2_PREFIX "$G4_OUTPUT/1data/2eRNA/1HEPG2"
Rscript dataprocess/pints_extract_tss.R HEPG2 "$G4_OUTPUT/1data/2eRNA/1HEPG2"
```

The example uses HepG2; use `2K562` with cell label `K562`, or `3HEK293T` with label `HEK293T`, for the other cell lines. Repeat the alignment and PINTS calls for each replicate. `REP1_PREFIX` and `REP2_PREFIX` include PINTS's `_1` suffix before `_bidirectional_peaks.bed`. The intersection retains replicate-1 coordinates. Use `csrna_5prime_tracks.sh STAR_BAM OUTPREFIX` for the signed 5′ signal tracks; PINTS uses the original STAR BAM.

## ssG4-seq

```bash
bash dataprocess/ssg4_trim.sh SAMPLE "$G4_OUTPUT/g4/trimmed" R1.fq R2.fq
bash dataprocess/ssg4_align.sh SAMPLE "$G4_OUTPUT/g4/alignment" R1.trim.pair.fq R2.trim.pair.fq
bash dataprocess/ssg4_split_strands.sh DEDUP.bam "$G4_OUTPUT/g4/strand/SAMPLE"
bash dataprocess/ssg4_call_peaks.sh NAME TREATMENT.bam INPUT.bam "$G4_OUTPUT/g4/peaks"
bash dataprocess/ssg4_consensus.sh pooled.narrowPeak final.narrowPeak rep1_summits.bed rep2_summits.bed
```

Process each replicate, matched input and pooled library. Overall peak calls use the deduplicated alignment BAM; strand-specific calls use the corresponding R1plus or R1minus BAM and input. Add the third summit file for K562. Trimming requires the upstream `ssG4-main/creat_pair_reads.pl` script through `SSG4_PAIR_SCRIPT`.

Use `ssg4_tracks.sh DEDUP_BAM STRAND_PREFIX OUTPREFIX` for smoothed CPM profiles and `fragment_rpm_tracks.sh STRAND_PREFIX OUTPREFIX` for unsmoothed fragment-RPM tracks. `STRAND_PREFIX` is the prefix passed to `ssg4_split_strands.sh`.

## Other assays

```bash
bash dataprocess/atac_align.sh SAMPLE OUTDIR trimmed_R1.fq trimmed_R2.fq
bash dataprocess/chipseq_align.sh SAMPLE OUTDIR trimmed_R1.fq [trimmed_R2.fq]
bash dataprocess/gro_align.sh SAMPLE OUTDIR trimmed_rRNA_depleted.fq
bash dataprocess/gro_tracks.sh FILTERED.bam OUTPREFIX
bash dataprocess/rnaseq_star_rsem.sh SAMPLE OUTDIR trimmed_R1.fq [trimmed_R2.fq]
Rscript dataprocess/rnaseq_tpm.R SAMPLE.genes.results HEPG2_TPM_unique.txt
bash dataprocess/spkas_single_end.sh SAMPLE OUTDIR raw.fastq.gz
```

Square brackets indicate an optional second mate; omit the brackets when running a command. The RNA-seq script needs matched `RNA_STAR_INDEX` and `RSEM_REFERENCE` indices. The historical transcript-index build is not available in this repository. `rnaseq_tpm.R` maps Ensembl IDs to symbols and keeps the highest TPM for duplicate symbols; an optional third argument supplies the original `all.ensembl.symbol.rda` mapping. Figure 2 reads these tables through `expression.files` in `Figure2/target_config.R`. The spKAS script covers the single-end HepG2 library used in Figure S6. GRO plus/minus tracks retain genomic-strand labels; HepG2 uses GSM2428726/SRR5109940.
