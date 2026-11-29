script.file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
code.dir <- dirname(normalizePath(script.file, mustWork = TRUE))
source(file.path(dirname(code.dir), "dataprocess", "paths.R"))
library(ggplot2)

project.dir <- analysis.dir
category.dir <- g4.input("2analysis/1state_eRNA/2state_category", "3enhancer_state/HEPG2_states_Activeenhancer_overlap_csRNAseq_PINTs_merged_peaks.bed")
reference.dir <- file.path(category.dir, "2state_named")
input.dir <- file.path(category.dir, "3enhancer_state")
output.dir <- g4.out("2analysis/1state_eRNA/2state_category/4comparison")
dir.create(output.dir, recursive = TRUE, showWarnings = FALSE)

cell.list <- c("HEPG2", "K562", "HEK293T")
state.list <- c("Genicenhancer", "Activeenhancer", "Weakenhancer")
state.names <- c("Genic enhancer", "Active enhancer", "Weak enhancer")
state.colors <- c("Genic enhancer" = "#3FAD99", "Active enhancer" = "#268D66",
                  "Weak enhancer" = "#6CAB46")
figure.width <- 160              # mm；九根柱排列在同一坐标轴
figure.height <- 90              # mm
bar.width <- 0.46                # 柱宽，单位为下方自定义 x 坐标
cell.step <- 0.78                # 同一类别内，相邻细胞的柱中心距离
group.gap <- 0.36                # 类别之间额外增加的距离
label.size <- 2.6                # 数字标注，mm，约 7.4 pt
group.label.y <- -0.24           # 类别名称位于细胞名和 N 下方
font.family <- "sans"
if (requireNamespace("systemfonts", quietly = TRUE) &&
    "Arial" %in% systemfonts::system_fonts()$family) font.family <- "Arial"
if (!capabilities("cairo")) font.family <- "sans"

read.enhancer <- function(ifile, expected.cols) {
  if (!file.exists(ifile)) stop("缺少输入文件：", ifile)
  if (file.info(ifile)$size == 0) {
    x <- as.data.frame(matrix(character(), nrow = 0, ncol = expected.cols))
  } else {
    x <- read.delim(ifile, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                    colClasses = "character", quote = "", comment.char = "", fill = FALSE)
  }
  if (ncol(x) != expected.cols || anyNA(x)) stop("BED 列数或缺失值异常：", ifile)
  for (j in if (expected.cols == 8) c(2, 3, 6, 7) else c(2, 3)) {
    x[[j]] <- as.numeric(x[[j]])
  }
  if (any(!nzchar(x[[1]]) | x[[1]] == "." | !nzchar(x[[4]]) | x[[4]] == ".") ||
      any(!is.finite(x[[2]]) | !is.finite(x[[3]]) | x[[2]] < 0 |
          x[[2]] >= x[[3]] | x[[2]] != floor(x[[2]]) | x[[3]] != floor(x[[3]]))) {
    stop("enhancer 坐标或名称异常：", ifile)
  }
  if (expected.cols == 8 &&
      (any(!is.finite(x[[6]]) | !is.finite(x[[7]]) | x[[6]] < 0 |
           x[[6]] >= x[[7]] | x[[6]] != floor(x[[6]]) | x[[7]] != floor(x[[7]])) ||
       any(x[[1]] != x[[5]] | !nzchar(x[[8]]) | x[[8]] == "." |
           pmin(x[[3]], x[[7]]) <= pmax(x[[2]], x[[6]])))) {
    stop("peak 坐标异常或交集不具有正长度重叠：", ifile)
  }
  input.rows <- nrow(x)
  x <- unique(x[, 1:4])
  names(x) <- c("chr", "start", "end", "enhancer.name")
  x$enhancer.id <- paste(x$chr, x$start, x$end, sep = ":")
  if (anyDuplicated(x$enhancer.id) || anyDuplicated(x$enhancer.name)) {
    stop("enhancer 名称与坐标不是一一对应：", ifile)
  }
  attr(x, "input.rows") <- input.rows
  x
}

enhancer.count <- data.frame()
enhancer.detail <- data.frame()
for (i in seq_along(state.list)) {
  for (icell in cell.list) {
    prefix <- paste0(icell, "_states_", state.list[i])
    all.file <- file.path(reference.dir, paste0(prefix, "_named.bed"))
    hit.file <- file.path(input.dir, paste0(prefix, "_overlap_csRNAseq_PINTs_merged_peaks.bed"))
    nohit.file <- file.path(input.dir, paste0(prefix, "_Notoverlap_csRNAseq_PINTs_merged_peaks.bed"))
    iall <- read.enhancer(all.file, 4)
    ihit <- read.enhancer(hit.file, 8)
    inohit <- read.enhancer(nohit.file, 4)
    if (nrow(iall) == 0) stop("完整 enhancer 分母为空：", prefix)
    combined <- rbind(ihit, inohit)
    if (length(intersect(ihit$enhancer.id, inohit$enhancer.id)) > 0 ||
        !setequal(combined$enhancer.id, iall$enhancer.id)) {
      stop("有/无交叠集合不互斥，或与完整 enhancer 分母不一致：", prefix)
    }
    if (any(combined$enhancer.name != iall$enhancer.name[match(combined$enhancer.id, iall$enhancer.id)])) {
      stop("交集中的 enhancer 名称与完整分母不匹配：", prefix)
    }
    enhancer.count <- rbind(enhancer.count, data.frame(
      cell = icell, state = state.list[i], enhancer.class = state.names[i],
      total = nrow(iall), detected = nrow(ihit), not.detected = nrow(inohit),
      overlap.rows = attr(ihit, "input.rows"),
      notoverlap.rows = attr(inohit, "input.rows"),
      reference.file = all.file, overlap.file = hit.file, notoverlap.file = nohit.file))
    iall$peak.overlap <- iall$enhancer.id %in% ihit$enhancer.id
    enhancer.detail <- rbind(enhancer.detail,
                             data.frame(cell = icell, state = state.list[i], iall))
  }
}
enhancer.count$ratio <- enhancer.count$detected / enhancer.count$total
enhancer.count$percent <- 100 * enhancer.count$ratio
stopifnot(all(enhancer.count$detected + enhancer.count$not.detected == enhancer.count$total),
          all(enhancer.count$ratio >= 0 & enhancer.count$ratio <= 1))

plot.count <- enhancer.count
plot.count$enhancer.class <- factor(plot.count$enhancer.class, levels = state.names)
plot.count$x <- (match(plot.count$state, state.list) - 1) *
                 (length(cell.list) * cell.step + group.gap) +
                 (match(plot.count$cell, cell.list) - 1) * cell.step + 1
plot.count$label <- paste0(format(plot.count$detected, big.mark = ",", trim = TRUE),
                           "\n(", sprintf("%.2f", plot.count$percent), "%)")
x.labels <- paste0(plot.count$cell, "\nN = ",
                    format(plot.count$total, big.mark = ",", trim = TRUE))
group.labels <- aggregate(x ~ enhancer.class, data = plot.count, FUN = mean)
plot.data <- rbind(
  data.frame(plot.count[, c("x", "enhancer.class")], category = "Detected", ratio = plot.count$ratio),
  data.frame(plot.count[, c("x", "enhancer.class")], category = "Not detected", ratio = 1 - plot.count$ratio))
plot.data$category <- factor(plot.data$category, levels = c("Detected", "Not detected"))

enhancer.plot <- ggplot(plot.data, aes(x = x, y = ratio, fill = enhancer.class,
                                      alpha = category, group = category)) +
  geom_col(width = bar.width, colour = NA, position = position_stack(reverse = FALSE)) +
  geom_segment(data = plot.count, aes(x = x, xend = x, y = 1.004, yend = 1.019),
                inherit.aes = FALSE, linewidth = 0.25, colour = "#454545") +
  geom_text(data = plot.count, aes(x = x, y = 1.078, label = label),
             inherit.aes = FALSE, family = font.family, size = label.size, lineheight = 1.05) +
  geom_text(data = subset(plot.count, not.detected > 0 & ratio <= 0.93),
             aes(x = x, y = (1 - ratio) / 2,
                 label = format(not.detected, big.mark = ",", trim = TRUE)),
             inherit.aes = FALSE, family = font.family, size = label.size) +
  geom_text(data = group.labels, aes(x = x, label = enhancer.class), y = group.label.y,
             inherit.aes = FALSE, family = font.family, size = 2.9, fontface = "bold") +
  scale_fill_manual(values = state.colors, guide = "none") +
  scale_alpha_manual(values = c("Detected" = 1, "Not detected" = 0.28),
                       breaks = c("Detected", "Not detected"),
                       labels = c("With csRNA-seq peak", "Without csRNA-seq peak"),
                       guide = guide_legend(override.aes = list(fill = "#454545"), nrow = 1)) +
  scale_x_continuous(breaks = plot.count$x, labels = x.labels,
                      expand = expansion(add = 0.32)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), labels = function(x) paste0(x * 100, "%"),
                      expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1.15), clip = "off") +
  labs(title = "csRNA-seq peak overlap across enhancer states", x = NULL,
        y = "Fraction of enhancers", alpha = NULL) +
  theme_classic(base_size = 8, base_family = font.family) +
  theme(plot.title = element_text(size = 9, hjust = 0.5, margin = margin(b = 4)),
         axis.text = element_text(size = 7.5, colour = "black"),
         axis.text.x = element_text(size = 7, lineheight = 1.15, margin = margin(t = 4)),
         axis.title = element_text(size = 8), axis.ticks.x = element_blank(),
         axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
         legend.position = "top", legend.text = element_text(size = 7.5),
         legend.key.size = grid::unit(3.5, "mm"),
         plot.margin = margin(4, 4, 13, 4, unit = "mm"))

write.table(enhancer.count, file.path(output.dir, "enhancer_csRNA_summary.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
write.table(enhancer.detail, file.path(output.dir, "enhancer_level_detection.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
pdf.file <- file.path(output.dir, "01_enhancer_csRNA_stacked_fraction_three_cells.pdf")
if (capabilities("cairo")) {
  cairo_pdf(pdf.file, width = figure.width / 25.4, height = figure.height / 25.4,
              family = font.family, bg = "white")
} else {
  pdf(pdf.file, width = figure.width / 25.4, height = figure.height / 25.4,
       family = font.family, useDingbats = FALSE, bg = "white")
}
print(enhancer.plot)
invisible(dev.off())
writeLines(c("Requested font: Arial", paste("PDF device family:", font.family)),
            file.path(output.dir, "font_info.txt"))
print(enhancer.count[, c("cell", "enhancer.class", "total", "detected", "not.detected", "percent")],
       row.names = FALSE)

