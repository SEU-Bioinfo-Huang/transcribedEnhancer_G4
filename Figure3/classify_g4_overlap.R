script.file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
code.dir <- dirname(normalizePath(script.file, mustWork = TRUE))
source(file.path(dirname(code.dir), "dataprocess", "paths.R"))

TSS.dir <- g4.input("2analysis/1state_eRNA/3TSS_comparison/1TSScategory/1merged", "HEPG2_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks_TSS.bed")
overlap.dir <- g4.input("2analysis/1state_eRNA/3TSS_comparison/3TSSG4/1TSSoverlapG4", "HEPG2_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks_TSS_overlap_unstrand_G4_peaks.bed")
peak.dir <- g4.input("1data/2eRNA", "1HEPG2/HEPG2_csRNAseq_PINTs_merged_peaks_named.bed")
output.dir <- g4.out("2analysis/1state_eRNA/3TSS_comparison/3TSSG4/1TSSoverlapG4")
cell.folders <- c(HEPG2 = "1HEPG2", K562 = "2K562")
cell.labels <- c(HEPG2 = "HepG2", K562 = "K562")

group.list <- c("overlap", "Notoverlap")
group.labels <- c(overlap = "At least one TSS overlaps G4",
                  Notoverlap = "No TSS overlaps G4")
group.colors <- c(overlap = "#CD5C5C", Notoverlap = "#347F86")
label.colors <- c(overlap = "#202020", Notoverlap = "white")
font.family <- "sans"
figure.width.mm <- 89
figure.height.mm <- 100
figure.dpi <- 600
min.label.fraction <- 0.10  # 小扇区不强塞文字；图例始终显示数量和百分比。
draw.plots <- TRUE

if (draw.plots && !requireNamespace("ggplot2", quietly = TRUE)) {
  stop("绘图需要 ggplot2，请先安装后重新运行。")
}
TSS.columns <- c("chr", "start", "end", "peak.name", "score", "strand")
peak.columns <- c("chr", "start", "end", "peak.name")
G4.columns <- c("G4.chr", "G4.start", "G4.end", "G4.name", "G4.score",
                 "G4.strand", "G4.signal", "G4.pvalue", "G4.qvalue", "G4.summit")

read.bed <- function(input.file, column.names, coordinate.columns) {
  if (!file.exists(input.file)) stop("输入文件不存在：", input.file)
  if (file.info(input.file)$size == 0) {
    bed <- as.data.frame(setNames(rep(list(character()), length(column.names)),
                                  column.names), stringsAsFactors = FALSE)
  } else {
    bed <- read.delim(input.file, header = FALSE, sep = "\t", quote = "",
                      comment.char = "", colClasses = "character", fill = FALSE,
                      na.strings = character(), check.names = FALSE)
    if (ncol(bed) != length(column.names)) {
      stop("预期 ", length(column.names), " 列，请核对 -wa -wb 输入：", input.file)
    }
    names(bed) <- column.names
  }
  if (anyNA(bed) || any(as.matrix(bed) == "")) stop("BED 含空字段：", input.file)
  for (icol in coordinate.columns) {
    bed[[icol]] <- suppressWarnings(as.numeric(bed[[icol]]))
    if (any(!is.finite(bed[[icol]]) | bed[[icol]] < 0 |
            bed[[icol]] != floor(bed[[icol]]))) stop("坐标须为非负整数：", input.file)
  }
  n.raw <- nrow(bed)
  bed <- unique(bed)
  list(data = bed, audit = data.frame(input.file = input.file, n.raw.rows = n.raw,
    n.unique.rows = nrow(bed), n.duplicate.rows.removed = n.raw - nrow(bed)))
}

TSS.key <- function(bed) {
  paste(bed$chr, sprintf("%.0f", bed$start), sprintf("%.0f", bed$end),
        bed$peak.name, bed$strand, sep = "\t")
}

write.bed <- function(bed, output.file) {
  bed <- bed[order(bed$chr, bed$start, bed$end, bed$peak.name, method = "radix"), , drop = FALSE]
  bed$start <- sprintf("%.0f", bed$start)
  bed$end <- sprintf("%.0f", bed$end)
  write.table(bed, output.file, sep = "\t", quote = FALSE, row.names = FALSE,
               col.names = FALSE, append = FALSE)
}

peak.results <- list()
TSS.results <- list()
input.audit <- list()
summary.list <- list()

for (icell in names(cell.folders)) {
  file.stem <- paste0(icell, "_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks")
  TSS.input <- read.bed(file.path(TSS.dir, paste0(file.stem, "_TSS.bed")),
                        TSS.columns, c("start", "end"))
  peak.input <- read.bed(file.path(peak.dir, cell.folders[[icell]],
    paste0(icell, "_csRNAseq_PINTs_merged_peaks_named.bed")), peak.columns, c("start", "end"))
  overlap.input <- read.bed(file.path(overlap.dir,
    paste0(file.stem, "_TSS_overlap_unstrand_G4_peaks.bed")),
    c(TSS.columns, G4.columns), c("start", "end", "G4.start", "G4.end"))
  cell.TSS <- TSS.input$data
  all.peaks <- peak.input$data
  TSS.G4.overlap <- overlap.input$data
  input.audit[[icell]] <- cbind(cell = icell,
    input.kind = c("enhancer_TSS", "all_parent_peaks", "TSS_G4_overlap"),
    rbind(TSS.input$audit, peak.input$audit, overlap.input$audit))

  if (nrow(cell.TSS) == 0L) stop(icell, "：完整 enhancer TSS 文件为空，无法定义饼图分母。")
  if (any(cell.TSS$end - cell.TSS$start != 1) || any(!cell.TSS$strand %in% c("+", "-"))) {
    stop(icell, "：TSS 必须是 1 bp 且 strand 为 +/-。")
  }
  if (anyDuplicated(TSS.key(cell.TSS)) || anyDuplicated(cell.TSS[c("peak.name", "strand")])) {
    stop(icell, "：同一 TSS 身份存在冲突记录，或同一 peak/strand 有多个 TSS。")
  }
  if (any(all.peaks$end <= all.peaks$start) || anyDuplicated(all.peaks$peak.name)) {
    stop(icell, "：原 peak 区间非法或同一 peak ID 对应多个区间。")
  }
  missing.peaks <- setdiff(cell.TSS$peak.name, all.peaks$peak.name)
  if (length(missing.peaks) > 0L) {
    stop(icell, "：无法找到 parent peak：", paste(head(missing.peaks, 10), collapse = ", "))
  }
  parent.index <- match(cell.TSS$peak.name, all.peaks$peak.name)
  if (any(cell.TSS$chr != all.peaks$chr[parent.index] |
          cell.TSS$start < all.peaks$start[parent.index] |
          cell.TSS$end > all.peaks$end[parent.index])) stop(icell, "：TSS 不在对应 parent peak 内。")

  cell.peaks <- all.peaks[all.peaks$peak.name %in% cell.TSS$peak.name, , drop = FALSE]
  cell.peaks$peak.type <- ifelse(grepl("^bidpeak_", cell.peaks$peak.name), "bidirectional",
    ifelse(grepl("^unidpeak_", cell.peaks$peak.name), "unidirectional", NA_character_))
  if (anyNA(cell.peaks$peak.type)) stop(icell, "：无法识别 bidpeak_/unidpeak_ 前缀。")
  parent.index <- match(cell.TSS$peak.name, cell.peaks$peak.name)
  cell.peaks$n.TSS <- tabulate(parent.index, nbins = nrow(cell.peaks))
  if (any(cell.peaks$n.TSS != ifelse(cell.peaks$peak.type == "bidirectional", 2L, 1L))) {
    stop(icell, "：双向 peak 应有 +/- 两个 TSS，单向 peak 应有一个 TSS，请核对完整输入。")
  }
  if (any(TSS.G4.overlap$chr != TSS.G4.overlap$G4.chr |
          pmin(TSS.G4.overlap$end, TSS.G4.overlap$G4.end) <=
            pmax(TSS.G4.overlap$start, TSS.G4.overlap$G4.start))) {
    stop(icell, "：TSS-G4 交集包含不同染色体或没有正长度交叠的记录。")
  }
  hit.index <- match(TSS.key(TSS.G4.overlap), TSS.key(cell.TSS))
  if (anyNA(hit.index)) stop(icell, "：交集中的 TSS 不在完整 enhancer TSS 文件中。")

  hit.TSS <- seq_len(nrow(cell.TSS)) %in% hit.index
  hit.peak.names <- unique(cell.TSS$peak.name[hit.TSS])
  cell.peaks$G4.group <- ifelse(cell.peaks$peak.name %in% hit.peak.names, "overlap", "Notoverlap")
  cell.peaks$n.TSS.overlap.G4 <- tabulate(parent.index[hit.TSS], nbins = nrow(cell.peaks))
  cell.peaks$n.TSS.Notoverlap.G4 <- cell.peaks$n.TSS - cell.peaks$n.TSS.overlap.G4
  cell.TSS$peak.type <- cell.peaks$peak.type[parent.index]
  cell.TSS$TSS.G4.group <- ifelse(hit.TSS, "overlap", "Notoverlap")
  cell.TSS$parent.peak.G4.group <- cell.peaks$G4.group[parent.index]
  G4.pairs <- unique(data.frame(TSS.index = hit.index,
    TSS.G4.overlap[c("G4.chr", "G4.start", "G4.end", "G4.name")]))
  cell.TSS$n.overlapping.G4.peaks <- tabulate(G4.pairs$TSS.index, nbins = nrow(cell.TSS))
  stopifnot(sum(cell.peaks$n.TSS) == nrow(cell.TSS),
    sum(cell.peaks$n.TSS.overlap.G4) == sum(hit.TSS),
    all((cell.peaks$n.TSS.overlap.G4 > 0) == (cell.peaks$G4.group == "overlap")))
  peak.results[[icell]] <- cell.peaks
  TSS.results[[icell]] <- cell.TSS

  for (ilevel in c("peak", "TSS")) {
    groups <- if (ilevel == "peak") cell.peaks$G4.group else cell.TSS$TSS.G4.group
    counts <- as.integer(table(factor(groups, levels = group.list)))
    summary.list[[length(summary.list) + 1L]] <- data.frame(cell = icell,
      level = ilevel, G4.group = group.list, count = counts, total = length(groups),
      fraction = counts / length(groups), percent = 100 * counts / length(groups))
  }
}
G4.summary <- do.call(rbind, summary.list)
input.audit <- do.call(rbind, input.audit)

for (ifolder in c("1peak_level", "2TSS_level", "3summary", "4figures")) {
  dir.create(file.path(output.dir, ifolder), recursive = TRUE, showWarnings = FALSE)
}
output.manifest <- list()
for (icell in names(cell.folders)) {
  file.stem <- paste0(icell, "_states_merged_enhancer_overlap_csRNAseq_PINTs_merged_peaks")
  for (igroup in group.list) {
    peak.bed <- peak.results[[icell]][peak.results[[icell]]$G4.group == igroup, peak.columns]
    TSS.bed <- TSS.results[[icell]][TSS.results[[icell]]$TSS.G4.group == igroup, TSS.columns]
    peak.file <- file.path(output.dir, "1peak_level", paste0(file.stem, "_TSS_",
      igroup, "_unstrand_G4_peaks_parent_peaks.bed"))
    TSS.file <- file.path(output.dir, "2TSS_level", paste0(file.stem, "_TSS_",
      igroup, "_unstrand_G4_peaks.bed"))
    write.bed(peak.bed, peak.file)
    write.bed(TSS.bed, TSS.file)
    output.manifest[[length(output.manifest) + 1L]] <- data.frame(cell = icell,
      level = c("peak", "TSS"), G4.group = igroup,
      n.rows = c(nrow(peak.bed), nrow(TSS.bed)), file = c(peak.file, TSS.file))
  }
  write.csv(peak.results[[icell]], file.path(output.dir, "3summary",
    paste0(icell, "_enhancer_csRNAseq_peak_TSS_G4_groups.csv")), row.names = FALSE)
  write.csv(TSS.results[[icell]], file.path(output.dir, "3summary",
    paste0(icell, "_enhancer_csRNAseq_TSS_G4_groups.csv")), row.names = FALSE)
}
write.csv(G4.summary, file.path(output.dir, "3summary", "TSS_G4_overlap_summary.csv"), row.names = FALSE)
write.csv(input.audit, file.path(output.dir, "3summary", "TSS_G4_input_audit.csv"), row.names = FALSE)
write.csv(do.call(rbind, output.manifest), file.path(output.dir, "3summary",
  "TSS_G4_BED_manifest.csv"), row.names = FALSE)

pie.plots <- list()
if (draw.plots) {
  for (icell in names(cell.folders)) {
    pie.data <- G4.summary[G4.summary$cell == icell & G4.summary$level == "peak", ]
    pie.data$G4.group <- factor(pie.data$G4.group, levels = group.list)
    pie.data$ymax <- cumsum(pie.data$fraction)
    pie.data$ymin <- pie.data$ymax - pie.data$fraction
    pie.data$ymid <- (pie.data$ymin + pie.data$ymax) / 2
    pie.data$label <- sprintf("%.1f%%", pie.data$percent)
    legend.labels <- setNames(paste0(group.labels[group.list], "\n",
      format(pie.data$count, big.mark = ",", scientific = FALSE, trim = TRUE),
      ifelse(pie.data$count == 1, " peak (", " peaks ("), pie.data$label, ")"), group.list)
    slice.data <- pie.data[pie.data$count > 0, ]
    label.data <- pie.data[pie.data$fraction >= min.label.fraction, ]

    pie.plot <- ggplot2::ggplot(slice.data) +
      ggplot2::geom_rect(ggplot2::aes(xmin = 0, xmax = 1, ymin = ymin, ymax = ymax,
        fill = G4.group), colour = "white", linewidth = 0.4) +
      ggplot2::geom_text(data = label.data,
        ggplot2::aes(x = 0.62, y = ymid, label = label, colour = G4.group),
        family = font.family, size = 3.5, show.legend = FALSE) +
      ggplot2::scale_fill_manual(values = group.colors, limits = group.list,
        breaks = group.list, labels = legend.labels, drop = FALSE) +
      ggplot2::scale_colour_manual(values = label.colors, guide = "none") +
      ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
      ggplot2::coord_polar(theta = "y", start = 0, direction = 1) +
      ggplot2::labs(title = cell.labels[[icell]],
        subtitle = "Enhancer-associated csRNA-seq peaks", fill = NULL) +
      ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1, byrow = TRUE)) +
      ggplot2::theme_void(base_size = 9, base_family = font.family) +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 11, face = "bold", hjust = 0.5),
        plot.subtitle = ggplot2::element_text(size = 8, hjust = 0.5,
          margin = ggplot2::margin(b = 4)),
        legend.position = "bottom", legend.text = ggplot2::element_text(size = 8, lineheight = 1.1),
        legend.key.size = grid::unit(3.5, "mm"),
        legend.margin = ggplot2::margin(t = 2), plot.margin = ggplot2::margin(5, 5, 5, 5),
        plot.background = ggplot2::element_rect(fill = "white", colour = NA))
    pie.plots[[icell]] <- pie.plot
    figure.stem <- file.path(output.dir, "4figures", paste0(icell,
      "_states_merged_enhancer_csRNAseq_PINTs_merged_peaks_TSS_G4_overlap_pie"))
    pdf.device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
    ggplot2::ggsave(paste0(figure.stem, ".pdf"), plot = pie.plot, device = pdf.device,
      width = figure.width.mm, height = figure.height.mm, units = "mm", bg = "white")
    ggplot2::ggsave(paste0(figure.stem, ".png"), plot = pie.plot,
      width = figure.width.mm, height = figure.height.mm, units = "mm", dpi = figure.dpi, bg = "white")
  }
}
message("完成。分组 BED、统计明细和饼图位于：", output.dir)
