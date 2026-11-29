library(ggplot2)

project.root <- g4.root
category.root <- g4.input("2analysis/1state_eRNA/2state_category", "3enhancer_state/HEPG2_states_Activeenhancer_overlap_csRNAseq_PINTs_merged_peaks.bed")
output.root <- g4.out("2analysis/1state_eRNA/2state_category/6target")
enhancer.dir <- file.path(category.root, "3enhancer_state")
reference.dir <- file.path(category.root, "2state_named")
cell.list <- c("HEPG2", "K562", "HEK293T")
cell.folders <- c(HEPG2 = "1HEPG2", K562 = "2K562", HEK293T = "3HEK293T")
category.list <- c("merged_enhancer", "Genicenhancer", "Activeenhancer", "Weakenhancer")
category.labels <- c(merged_enhancer = "All enhancer states", Genicenhancer = "Genic enhancer",
                     Activeenhancer = "Active enhancer", Weakenhancer = "Weak enhancer")
group.levels <- c("With csRNA peak", "Without csRNA peak")
group.colors <- setNames(c("#CD5C5C", "#347F86"), group.levels)
group.labels <- setNames(c("transcribed enhancer", "non-transcribed enhancer"), group.levels)
group.axis.labels <- setNames(c("transcribed\nenhancer", "non-transcribed\nenhancer"), group.levels)
cell.labels <- c(HEPG2 = "HepG2", K562 = "K562", HEK293T = "HEK293T")
keep.zero.tpm <- TRUE
show.p.values <- TRUE
significance.basis <- "BH"
box.width <- 0.30
cell.group.x <- setNames(c(1, 1.70), group.levels)
cell.x.limits <- c(0.35, 2.35)
tcga.box.width <- 0.24
tcga.condition.x <- c("Adjacent normal" = 1, "Tumor" = 1.85)
tcga.group.offset <- setNames(c(-0.16, 0.16), group.levels)
tcga.x.limits <- c(0.40, 2.45)
cell.plot.width <- 78; cell.plot.height <- 78
tcga.plot.width <- 90; tcga.plot.height <- 84
font.family <- "sans"
if (requireNamespace("systemfonts", quietly = TRUE) &&
    "Arial" %in% systemfonts::system_fonts()$family) font.family <- "Arial"
if (!capabilities("cairo")) font.family <- "sans"

legacy.target.dir <- file.path(project.root, "analysis/2v2/2G4/3Enh/12SEG4/5SEtarget")
loop.files <- setNames(file.path(legacy.target.dir, "2HiC/2loop_pair",
                                paste0(c("HEPG2", "K562"), ".loop.pair.bed")), c("HEPG2", "K562"))
loop.annotation.dir <- file.path(legacy.target.dir, "2HiC/3loop_anno")
promoter.window <- c(-2500, 2500)
hek.method <- "nearest_active_TSS"
hek.loop.file <- ""
hek.loop.build <- ""
hek.loop.source <- ""
nearest.max.distance <- Inf

expression.files <- setNames(file.path(project.root, "dataprocess/5RNAseq/4TPM",
                                      paste0(names(cell.folders), "_TPM_unique.txt")), names(cell.folders))
tcga.root <- file.path(legacy.target.dir, "5G4compare/6TCGA")
tcga.files <- c(HEPG2 = file.path(tcga.root, "1HCC/1TCGALIHC/TCGALIHC.tpm.rda"))
tcga.objects <- c(HEPG2 = "TCGALIHC.tpm")

significance_symbol <- function(p) {
  ifelse(!is.finite(p), "NA", ifelse(p < 0.001, "***",
    ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "-"))))
}
if (!significance.basis %in% c("BH", "raw")) stop("significance.basis 只能为 BH 或 raw")
nonnegative_breaks <- function(limits) {
  x <- pretty(limits, n = 4)
  x[x >= 0]
}
cell_output <- function(icell) file.path(output.root, cell.folders[[icell]])
save_target_plot <- function(p, path, width = 78, height = 80) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(path, width = width / 25.4, height = height / 25.4,
                         family = font.family, bg = "white")
  } else {
    grDevices::pdf(path, width = width / 25.4, height = height / 25.4,
                   family = font.family, useDingbats = FALSE, bg = "white")
  }
  tryCatch(print(p), finally = grDevices::dev.off())
}
target.theme <- theme_classic(base_size = 8, base_family = font.family) +
  theme(axis.text = element_text(colour = "black", size = 7.5),
        axis.title = element_text(size = 8),
        axis.title.x = element_text(margin = margin(t = 6)),
        axis.title.y = element_text(margin = margin(r = 5), lineheight = 1.1), axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3), axis.ticks.x = element_blank(),
        plot.title = element_text(size = 9, hjust = 0.5, margin = margin(b = 5)),
        plot.subtitle = element_text(size = 7, hjust = 0.5),
        legend.title = element_blank(), legend.position = "top",
        legend.text = element_text(size = 7), legend.key.size = grid::unit(3, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(2, "mm"),
        plot.margin = margin(4, 4, 4, 4, unit = "mm"))
