# Usage: Rscript rnaseq_tpm.R sample.genes.results CELL_TPM_unique.txt [all.ensembl.symbol.rda]
# Use org.Hs.eg.db 3.17.0 for the annotation version recorded in this study.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(2L, 3L)) {
  stop("Usage: Rscript rnaseq_tpm.R genes.results output.txt [symbol_map.rda]")
}
suppressPackageStartupMessages(library(AnnotationDbi))
suppressPackageStartupMessages(library(org.Hs.eg.db))

expression <- read.delim(args[1], check.names = TRUE, stringsAsFactors = FALSE)
if (!all(c("gene_id", "TPM") %in% names(expression))) {
  stop("Input must contain the RSEM gene_id and TPM columns")
}
ids <- sub("\\..*$", "", expression$gene_id)
if (length(args) == 3L) {
  mapping <- new.env(parent = emptyenv())
  load(args[3], envir = mapping)
  if (!exists("all.ensembl.symbol", envir = mapping, inherits = FALSE)) {
    stop("Mapping file must contain all.ensembl.symbol")
  }
  eligible <- names(mapping$all.ensembl.symbol)[!is.na(mapping$all.ensembl.symbol)]
} else {
  eligible <- AnnotationDbi::keys(org.Hs.eg.db, keytype = "ENSEMBL")
}
keys <- unique(ids[ids %in% eligible])
expression$SYMBOL <- ids
if (length(keys)) {
  symbols <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = keys, column = "SYMBOL",
                                 keytype = "ENSEMBL", multiVals = "first")
  selected <- ids %in% keys
  expression$SYMBOL[selected] <- unname(symbols[ids[selected]])
}
# Keep the highest-TPM record for each symbol; ties retain the first input row.
expression <- expression[!is.na(expression$SYMBOL), , drop = FALSE]
groups <- split(seq_len(nrow(expression)),
                factor(expression$SYMBOL, levels = unique(expression$SYMBOL)))
indices <- vapply(groups, function(rows) rows[which.max(expression$TPM[rows])], integer(1))
expression <- expression[indices, , drop = FALSE]
dir.create(dirname(args[2]), recursive = TRUE, showWarnings = FALSE)
write.table(expression, args[2], sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
