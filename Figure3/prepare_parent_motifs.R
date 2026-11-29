script.file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
code.dir <- dirname(normalizePath(script.file, mustWork = TRUE))
source(file.path(dirname(code.dir), "dataprocess", "paths.R"))
input <- g4.input("2analysis/1state_eRNA/2state_category/3enhancer_state",
                  "HEPG2_states_Activeenhancer_overlap_csRNAseq_PINTs_merged_peaks.bed")
output <- g4.out("2analysis/1state_eRNA/2state_category/7TSSMotif")
labels <- c(Activeenhancer = "Active", Genicenhancer = "Genic", Weakenhancer = "Weak")
for (cell in c("HEPG2", "K562", "HEK293T")) {
  regions <- lapply(names(labels), function(state) {
    x <- read.delim(file.path(input, paste0(cell, "_states_", state,
      "_overlap_csRNAseq_PINTs_merged_peaks.bed")), header = FALSE, sep = "\t")
    unique(x[, 5:8])
  })
  names(regions) <- unname(labels)
  regions <- c(list(merged = unique(do.call(rbind, regions))), regions)
  for (group in names(regions)) {
    x <- regions[[group]]
    x <- x[x[[3]] - x[[2]] >= 3, ]
    write.table(x, file.path(output, paste0(cell,
      "_csRNAseq_PINTs_merged_peaks_overlap_", group, "_enhancer_states.bed")),
      sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  }
}
