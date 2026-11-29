summary.dir <- g4.out("2analysis/1state_eRNA/3TSS_comparison/3TSSG4/7eRNA_TSS_motif/3TF_summary")
motif.root <- dirname(dirname(g4.input("2analysis/1state_eRNA/3TSS_comparison/3TSSG4/7eRNA_TSS_motif/0shared/tss_metadata.tsv")))
cfg <- list(
  cell.list = c("HEPG2", "K562"),
  peak.list = c("bidirectional", "unidirectional"),
  min.group.n = 20L,
  min.target.hits = 5L,
  q.cutoff = 0.05,
  rows.per.type = 16L,
  motif.list.file = g4.input("2analysis/1state_eRNA/3TSS_comparison/3TSSG4/7eRNA_TSS_motif/3TF_summary/motif_selection.tsv"),
  score.cap = 2.5,
  q.cap = 10,
  frequency.cap = 40,
  font.family = "sans", font.size = 7,
  width.mm = 183, row.height.mm = 3.5,
  export.png = TRUE, export.svg = TRUE
)
