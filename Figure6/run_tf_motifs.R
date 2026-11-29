script.file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
code.dir <- dirname(normalizePath(script.file, mustWork = TRUE))
source(file.path(dirname(code.dir), "dataprocess", "paths.R"))
source(file.path(code.dir, "tf_config.R"))
step <- commandArgs(TRUE)
step <- if (length(step)) step[1] else "all"
if (!step %in% c("all", "summarize", "plot")) stop("Use all, summarize or plot.")
if (step %in% c("all", "summarize")) source(file.path(code.dir, "summarize_motifs.R"))
if (step %in% c("all", "plot")) source(file.path(code.dir, "plot_motif_heatmaps.R"))
