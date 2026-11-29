script.file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
code.dir <- dirname(normalizePath(script.file, mustWork = TRUE))
source(file.path(dirname(code.dir), "dataprocess", "paths.R"))
# Convert PINTS calls to BED6 TSS records and name the 13 chromatin states.
cell.folders <- c(HEPG2 = "1HEPG2", K562 = "2K562", HEK293T = "3HEK293T")
write.bed <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
for (cell in names(cell.folders)) {
  input <- g4.input(file.path("1data/2eRNA", cell.folders[[cell]]),
                    paste0(cell, "_csRNAseq_rep12_bidirectional_peaks.bed"))
  output <- g4.out(file.path("1data/2eRNA", cell.folders[[cell]]))
  named <- list()
  for (type in c("bidirectional", "unidirectional")) {
    p <- read.delim(file.path(input, paste0(cell, "_csRNAseq_rep12_", type, "_peaks.bed")),
                    header = FALSE, sep = "\t", quote = "", comment.char = "")
    ids <- paste0(if (type == "bidirectional") "bidpeak_" else "unidpeak_", seq_len(nrow(p)))
    named[[type]] <- data.frame(p[, 1:3], ids)
    prefix <- file.path(output, paste0(cell, "_csRNAseq_PINTs_", type, "_peaks"))
    write.bed(named[[type]], paste0(prefix, "_named.bed"))
    if (type == "bidirectional") {
      plus <- data.frame(p[[1]], p[[5]], p[[5]] + 1, ids, 0, "+")
      minus <- data.frame(p[[1]], p[[6]], p[[6]] + 1, ids, 0, "-")
      names(minus) <- names(plus)
      tss <- rbind(plus, minus)[as.vector(rbind(seq_len(nrow(p)), nrow(p) + seq_len(nrow(p)))), ]
    } else {
      tss <- data.frame(p[[1]], p[[8]], p[[8]] + 1, ids, 0, p[[6]])
    }
    stopifnot(all(tss[[3]] - tss[[2]] == 1), all(tss[[6]] %in% c("+", "-")))
    for (strand in c("all", "plus", "minus")) {
      x <- if (strand == "all") tss else tss[tss[[6]] == c(plus = "+", minus = "-")[[strand]], ]
      suffix <- if (strand == "all") "" else paste0("_", strand)
      write.bed(x, paste0(prefix, "_TSS", suffix, ".bed"))
      write.bed(x[, 1:4], paste0(prefix, "_TSS", suffix, "_simple.bed"))
    }
  }
  write.bed(do.call(rbind, named), file.path(output, paste0(cell, "_csRNAseq_PINTs_merged_peaks_named.bed")))
  states <- read.delim(file.path(analysis.dir, "1data/1chromatinstate", paste0(cell, "_states.updated.bed")),
                       header = FALSE, sep = "\t", quote = "", comment.char = "")
  state.dir <- g4.out("2analysis/1state_eRNA/2state_category/1state")
  named.dir <- g4.out("2analysis/1state_eRNA/2state_category/2state_named")
  for (state in unique(states[[5]])) {
    x <- states[states[[5]] == state, ]
    label <- sub("^[0-9]+_", "", state)
    write.bed(x, file.path(state.dir, paste0(cell, "_states_", state, ".bed")))
    x <- data.frame(x[, 1:3], paste0(cell, "_", label, "_", seq_len(nrow(x))))
    write.bed(x, file.path(named.dir, paste0(cell, "_states_", label, "_named.bed")))
  }
}
