# PINTS summits are 0-based; each TSS is [summit, summit + 1).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript pints_extract_tss.R CELL OUTDIR")
cell <- args[1]
out.dir <- args[2]
bed.write <- function(x, filename) {
  write.table(x, file.path(out.dir, filename), sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
}

for (kind in c("bidirectional", "unidirectional")) {
  peak <- read.delim(file.path(out.dir,
    paste0(kind, ".rep1_supported.bed")),
    header = FALSE, stringsAsFactors = FALSE)
  file.copy(file.path(out.dir, paste0(kind, ".rep1_supported.bed")),
            file.path(out.dir, paste0(cell, "_csRNAseq_rep12_", kind, "_peaks.bed")),
            overwrite = TRUE)
  peak.name <- paste0(if (kind == "bidirectional") "bidpeak_" else "unidpeak_",
                      seq_len(nrow(peak)))
  prefix <- paste0(cell, "_csRNAseq_PINTs_", kind, "_peaks")
  bed.write(data.frame(peak[, 1:3], peak.name), paste0(prefix, "_named.bed"))

  if (kind == "bidirectional") {
    tss.plus <- data.frame(peak[, 1], peak[, 5], peak[, 5] + 1, peak.name, 0, "+")
    tss.minus <- data.frame(peak[, 1], peak[, 6], peak[, 6] + 1, peak.name, 0, "-")
    names(tss.plus) <- names(tss.minus) <- c("chrom", "start", "end", "name", "score", "strand")
    tss <- rbind(tss.plus, tss.minus)
    tss <- tss[as.vector(rbind(seq_len(nrow(peak)), seq_len(nrow(peak)) + nrow(peak))), ]
  } else {
    tss <- data.frame(peak[, 1], peak[, 8], peak[, 8] + 1, peak.name, 0, peak[, 6])
    names(tss) <- c("chrom", "start", "end", "name", "score", "strand")
  }

  bed.write(tss, paste0(prefix, "_TSS.bed"))
  bed.write(tss[, 1:4], paste0(prefix, "_TSS_simple.bed"))
  for (strand in c("+", "-")) {
    suffix <- if (strand == "+") "plus" else "minus"
    selected <- tss[tss$strand == strand, ]
    bed.write(selected, paste0(prefix, "_TSS_", suffix, ".bed"))
    bed.write(selected[, 1:4], paste0(prefix, "_TSS_", suffix, "_simple.bed"))
  }
}
