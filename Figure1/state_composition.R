script.file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
code.dir <- dirname(normalizePath(script.file, mustWork = TRUE))
source(file.path(dirname(code.dir), "dataprocess", "paths.R"))
library(ggplot2)

project.dir <- analysis.dir
overlap.dir <- g4.input("2analysis/1state_eRNA/1overlap", "HEPG2_states_overlap_csRNAseq_merged_peaks.bed")
out.dir <- g4.out("2analysis/1state_eRNA/1overlap")
cell.list <- c("HEPG2", "K562", "HEK293T")  # 外 -> 中 -> 内
peak.dirs <- c(HEPG2 = "1HEPG2", K562 = "2K562", HEK293T = "3HEK293T")
peak.files <- file.path(g4.input("1data/2eRNA", "1HEPG2/HEPG2_csRNAseq_PINTs_merged_peaks_named.bed"), peak.dirs[cell.list],
                        paste0(cell.list, "_csRNAseq_PINTs_merged_peaks_named.bed"))
overlap.files <- file.path(overlap.dir,
                          paste0(cell.list, "_states_overlap_csRNAseq_merged_peaks.bed"))

state.list <- c("1_ActiveTSS", "2_FlankingTSSupstream", "3_FlankingTSSdownstream",
                "4_Strongtranscription", "5_Weaktranscription", "6_Genicenhancer",
                "7_Activeenhancer", "8_Weakenhancer", "9_ZNFgenesrepeats",
                "10_Heterochromatin", "11_RepressedPolyComb",
                "12_WeakRepressedPolyComb", "13_Quiescentlow")
annotation.list <- c(state.list, "Unannotated")
state.labels <- c("1 Active TSS", "2 Flanking TSS upstream", "3 Flanking TSS downstream",
                  "4 Strong transcription", "5 Weak transcription", "6 Genic enhancer",
                  "7 Active enhancer", "8 Weak enhancer", "9 ZNF genes/repeats",
                  "10 Heterochromatin", "11 Repressed PolyComb",
                  "12 Weak repressed PolyComb", "13 Quiescent/low",
                  "Unannotated")
state.colors <- setNames(c("#C85655", "#F29A84", "#ED7569", "#855424", "#A88963",
                          "#3FAD99", "#268D66", "#6CAB46", "#65C4D3", "#466190",
                          "#8C509C", "#8B668B", "#6D6A6B", "#BDBDBD"),
                        annotation.list)
ring.width <- 0.8
ring.gap <- 0.7  # 原间距为 0.2；紧凑留白，刚好容纳水平百分比
ring.radius <- setNames(1.5 + (2:0) * (ring.width + ring.gap), cell.list)
label.min.ratio <- 0.01         # 普通类别 >=1% 才标注；enhancer 类别不受此阈值限制
label.horizontal.ratio <- 0.05  # >=5% 放在环内；较小类别用折线引出
label.size <- 2.6               # 环内文字，单位 mm
label.small.size <- label.size  # 引线文字与环内文字一致，全部水平
leader.color <- "#595959"
figure.width <- 180             # mm；右侧保留完整 state 图例
figure.height <- 145            # mm

label.nudge <- data.frame(
  cell = c("HEPG2", "HEPG2", "HEPG2", "K562", "K562", "K562", "K562", "K562", "K562"),
  state = c("5_Weaktranscription", "6_Genicenhancer", "13_Quiescentlow",
            "5_Weaktranscription", "6_Genicenhancer", "8_Weakenhancer",
            "11_RepressedPolyComb", "12_WeakRepressedPolyComb", "13_Quiescentlow"),
  angle.offset = c(-2, 2, 10, -3, 3, -10, -1, 9, 21))
inner.label.position <- data.frame(
  state = c("3_FlankingTSSdownstream", "4_Strongtranscription", "6_Genicenhancer"),
  x = c(0.38, -0.26, -0.40), y = c(-0.35, -0.65, -0.05))
font.family <- "sans"
if (requireNamespace("systemfonts", quietly = TRUE) &&
    "Arial" %in% systemfonts::system_fonts()$family) font.family <- "Arial"
if (!capabilities("cairo")) font.family <- "sans"

read.bed <- function(file, column.names) {
  if (!file.exists(file)) stop("缺少输入文件：", file)
  if (file.info(file)$size == 0) {
    x <- as.data.frame(matrix(character(), nrow = 0, ncol = length(column.names)))
  } else {
    x <- read.delim(file, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                    colClasses = "character", quote = "", comment.char = "", fill = FALSE)
  }
  if (ncol(x) != length(column.names) || anyNA(x)) stop("BED 列数或缺失值异常：", file)
  names(x) <- column.names
  x
}
check.coordinates <- function(chr, start, end) {
  if (any(!nzchar(chr) | chr == ".") || any(!is.finite(start) | !is.finite(end)) ||
      any(start < 0 | start >= end | start != floor(start) | end != floor(end))) {
    stop("BED 坐标异常：需要同一基因组版本的非负整数且 start < end。")
  }
}

peak.annotation <- data.frame()
peak.state.overlap <- data.frame()
state.count <- data.frame()
input.check <- data.frame()

for (i in seq_along(cell.list)) {
  icell <- cell.list[i]
  peak <- read.bed(peak.files[i], c("chr", "start", "end", "peak.name"))
  peak.input.rows <- nrow(peak)
  peak <- unique(peak)
  if (nrow(peak) == 0) stop(icell, " 的完整 peak 文件为空，不能计算组成比例。")
  peak$start <- as.numeric(peak$start)
  peak$end <- as.numeric(peak$end)
  check.coordinates(peak$chr, peak$start, peak$end)
  peak$peak.id <- paste(peak$chr, peak$start, peak$end, sep = ":")
  if (anyDuplicated(peak$peak.id) || anyDuplicated(peak$peak.name) ||
      any(!nzchar(peak$peak.name) | peak$peak.name == ".")) {
    stop(icell, " 的 peak 名称/坐标不唯一，请先核对 merged BED。")
  }
  peak$peak.bp <- peak$end - peak$start

  hit <- read.bed(overlap.files[i],
                  c("state.chr", "state.start", "state.end", "state.code", "state",
                    "peak.chr", "peak.start", "peak.end", "peak.name"))
  hit.input.rows <- nrow(hit)
  hit <- unique(hit)  # 仅去除完全重复的交集行，避免重复累计 bp
  for (j in c("state.start", "state.end", "peak.start", "peak.end")) {
    hit[[j]] <- as.numeric(hit[[j]])
  }
  check.coordinates(hit$state.chr, hit$state.start, hit$state.end)
  check.coordinates(hit$peak.chr, hit$peak.start, hit$peak.end)
  if (any(!hit$state %in% state.list) || any(hit$state.chr != hit$peak.chr)) {
    stop(icell, " 的 state 标签或 A/B 染色体不一致。")
  }
  hit$peak.id <- paste(hit$peak.chr, hit$peak.start, hit$peak.end, sep = ":")
  hit$peak.index <- match(hit$peak.id, peak$peak.id)
  if (anyNA(hit$peak.index) || any(hit$peak.name != peak$peak.name[hit$peak.index])) {
    stop(icell, " 的交集与完整 merged peak 文件不匹配，请重新核对输入版本。")
  }
  hit$overlap.start <- pmax(hit$state.start, hit$peak.start)
  hit$overlap.end <- pmin(hit$state.end, hit$peak.end)
  hit$overlap.bp <- hit$overlap.end - hit$overlap.start  # BED 长度不加 1
  if (any(hit$overlap.bp <= 0)) stop(icell, " 的交集包含非正长度命中。")

  hit <- hit[order(hit$peak.index, hit$overlap.start, hit$overlap.end), ]
  if (nrow(hit) > 1) {
    previous.end <- ave(hit$overlap.end, hit$peak.index, FUN = cummax)
    next.row <- seq.int(2, nrow(hit))
    if (any(hit$peak.index[next.row] == hit$peak.index[next.row - 1] &
            hit$overlap.start[next.row] < previous.end[next.row - 1])) {
      stop(icell, " 的 state 片段重复覆盖同一 peak 碱基，请先检查 state 分段。")
    }
  }

  hit$state.segment.bp <- hit$state.end - hit$state.start
  overlap.sum <- data.frame(peak.id = character(), state = character(),
                            overlap.bp = numeric(), state.segment.bp = numeric())
  if (nrow(hit) > 0) {
    overlap.sum <- aggregate(cbind(overlap.bp, state.segment.bp) ~ peak.id + state,
                              data = hit, FUN = sum)
  }
  overlap.sum$state.coverage.ratio <- overlap.sum$overlap.bp / overlap.sum$state.segment.bp
  overlap.mat <- matrix(0, nrow = nrow(peak), ncol = length(state.list),
                         dimnames = list(peak$peak.id, state.list))
  state.length.mat <- overlap.mat
  if (nrow(overlap.sum) > 0) {
    matrix.index <- cbind(match(overlap.sum$peak.id, peak$peak.id),
                          match(overlap.sum$state, state.list))
    overlap.mat[matrix.index] <- overlap.sum$overlap.bp
    state.length.mat[matrix.index] <- overlap.sum$state.segment.bp
  }
  peak$covered.bp <- rowSums(overlap.mat)
  peak$covered.ratio <- peak$covered.bp / peak$peak.bp
  peak$n.states <- rowSums(overlap.mat > 0)
  best.column <- max.col(overlap.mat, ties.method = "first")
  peak$max.overlap.bp <- overlap.mat[cbind(seq_len(nrow(peak)), best.column)]
  peak$max.overlap.ratio <- peak$max.overlap.bp / peak$peak.bp
  peak$n.max.states <- rowSums(sweep(overlap.mat, 1, peak$max.overlap.bp, FUN = "=="))
  peak$n.max.states[peak$covered.bp == 0] <- 0L
  peak$top.states <- ifelse(peak$covered.bp > 0, state.list[best.column], NA_character_)
  peak$top.ratio.states <- peak$top.states
  peak$n.top.ratio.states <- ifelse(peak$covered.bp > 0, 1L, 0L)
  peak$assignment.rule <- ifelse(peak$covered.bp > 0, "max_overlap_bp", "unannotated")
  for (j in which(peak$n.max.states > 1)) {
    tied.columns <- which(overlap.mat[j, ] == peak$max.overlap.bp[j])
    tied.lengths <- state.length.mat[j, tied.columns]
    final.columns <- tied.columns[tied.lengths == min(tied.lengths)]
    best.column[j] <- final.columns[1]  # state.list 已按编号 1--13 排列
    peak$top.states[j] <- paste(state.list[tied.columns], collapse = ";")
    peak$top.ratio.states[j] <- paste(state.list[final.columns], collapse = ";")
    peak$n.top.ratio.states[j] <- length(final.columns)
    peak$assignment.rule[j] <- ifelse(length(final.columns) == 1,
                                      "state_coverage_ratio", "state_order_tiebreak")
  }
  peak$assigned.state <- state.list[best.column]
  peak$assigned.state[peak$covered.bp == 0] <- "Unannotated"
  peak$assigned.state.segment.bp <- state.length.mat[cbind(seq_len(nrow(peak)), best.column)]
  peak$assigned.state.segment.bp[peak$covered.bp == 0] <- NA_real_
  peak$assigned.state.coverage.ratio <- peak$max.overlap.bp / peak$assigned.state.segment.bp
  stopifnot(all(peak$covered.bp <= peak$peak.bp))
  peak.annotation <- rbind(peak.annotation, data.frame(cell = icell, peak))
  peak.state.overlap <- rbind(peak.state.overlap,
                              data.frame(cell = rep(icell, nrow(overlap.sum)), overlap.sum))

  icount <- data.frame(cell = icell, state = annotation.list,
                       n = as.integer(table(factor(peak$assigned.state, levels = annotation.list))),
                       total = nrow(peak))
  icount$ratio <- icount$n / icount$total
  icount$percent <- 100 * icount$ratio
  stopifnot(sum(icount$n) == nrow(peak), abs(sum(icount$ratio) - 1) < 1e-10)
  state.count <- rbind(state.count, icount)
  input.check <- rbind(input.check, data.frame(
    cell = icell, peak.file = peak.files[i], overlap.file = overlap.files[i],
    peak.input.rows = peak.input.rows, duplicate.peak.rows = peak.input.rows - nrow(peak),
    total.peaks = nrow(peak), overlap.input.rows = hit.input.rows,
    duplicate.overlap.rows = hit.input.rows - nrow(hit),
    multi.state.peaks = sum(peak$n.states > 1), bp.tie.peaks = sum(peak$n.max.states > 1),
    state.ratio.resolved.peaks = sum(peak$assignment.rule == "state_coverage_ratio"),
    residual.tie.peaks = sum(peak$assignment.rule == "state_order_tiebreak"),
    unannotated.peaks = sum(peak$covered.bp == 0),
    partial.coverage.peaks = sum(peak$covered.bp > 0 & peak$covered.bp < peak$peak.bp)))
}

plot.data <- state.count
plot.data$radius <- unname(ring.radius[plot.data$cell])
plot.data$ymax <- NA_real_
plot.data$ymin <- NA_real_
for (icell in cell.list) {
  idx <- which(plot.data$cell == icell)
  plot.data$ymax[idx] <- cumsum(plot.data$n[idx]) / sum(plot.data$n[idx])
  plot.data$ymin[idx] <- c(0, head(plot.data$ymax[idx], -1))
}
plot.data$ymid <- (plot.data$ymin + plot.data$ymax) / 2
plot.data$state <- factor(plot.data$state, levels = annotation.list)
plot.data$theta <- 2 * pi * plot.data$ymid
plot.data$label <- ifelse(plot.data$percent < 1,
                          sprintf("%.2f%%", plot.data$percent),
                          sprintf("%.1f%%", plot.data$percent))
plot.data$text.color <- ifelse(as.character(plot.data$state) %in%
                                c("4_Strongtranscription", "7_Activeenhancer",
                                  "10_Heterochromatin", "11_RepressedPolyComb",
                                  "12_WeakRepressedPolyComb", "13_Quiescentlow"),
                              "white", "black")

sector.data <- data.frame()
for (j in which(plot.data$n > 0)) {
  theta <- seq(2 * pi * plot.data$ymin[j], 2 * pi * plot.data$ymax[j],
               length.out = max(3, ceiling(plot.data$ratio[j] * 720) + 1))
  outer.r <- plot.data$radius[j] + ring.width / 2
  inner.r <- plot.data$radius[j] - ring.width / 2
  sector.data <- rbind(sector.data, data.frame(
    sector = j, state = plot.data$state[j],
    x = c(outer.r * sin(theta), inner.r * sin(rev(theta))),
    y = c(outer.r * cos(theta), inner.r * cos(rev(theta)))))
}
label.large <- plot.data[plot.data$n > 0 & plot.data$ratio >= label.horizontal.ratio, ]
label.large$x <- label.large$radius * sin(label.large$theta)
label.large$y <- label.large$radius * cos(label.large$theta)
label.small <- plot.data[plot.data$n > 0 & plot.data$ratio < label.horizontal.ratio &
                           (plot.data$ratio >= label.min.ratio |
                              plot.data$state %in% state.list[6:8]), ]

nudge.index <- match(paste(label.small$cell, label.small$state),
                     paste(label.nudge$cell, label.nudge$state))
angle.offset <- label.nudge$angle.offset[nudge.index]
angle.offset[is.na(angle.offset)] <- 0
label.theta <- label.small$theta + angle.offset * pi / 180
label.r <- label.small$radius - ring.width / 2 - ring.gap / 2
label.small$x <- label.r * sin(label.theta)
label.small$y <- label.r * cos(label.theta)
inner.index <- match(as.character(label.small$state), inner.label.position$state)
use.inner <- label.small$cell == tail(cell.list, 1) & !is.na(inner.index)
label.small$x[use.inner] <- inner.label.position$x[inner.index[use.inner]]
label.small$y[use.inner] <- inner.label.position$y[inner.index[use.inner]]
label.small$anchor.x <- (label.small$radius - ring.width / 2) * sin(label.small$theta)
label.small$anchor.y <- (label.small$radius - ring.width / 2) * cos(label.small$theta)
label.side <- ifelse(label.small$anchor.x < 0, -1, 1)
label.side[use.inner] <- ifelse(label.small$x[use.inner] < 0, -1, 1)
label.half.width <- ifelse(label.small$percent < 1, 0.36, 0.29)
label.small$line.end.x <- label.small$x + label.side * (label.half.width + 0.05)
label.small$elbow.x <- label.small$line.end.x + label.side * 0.12
elbow.bound <- sqrt(pmax(0, (label.small$radius - ring.width / 2 - 0.02)^2 - label.small$y^2))
label.small$line.end.x <- pmax(-elbow.bound, pmin(label.small$line.end.x, elbow.bound))
label.small$elbow.x <- pmax(-elbow.bound, pmin(label.small$elbow.x, elbow.bound))
cell.total <- setNames(input.check$total.peaks, input.check$cell)
ring.subtitle <- paste0(c("Outer", "Middle", "Inner"), ": ", cell.list, " (N = ",
                        format(cell.total[cell.list], big.mark = ",", trim = TRUE), ")",
                        collapse = "\n")

plot.limit <- max(ring.radius) + ring.width / 2 + 0.25  # 外侧不再为引线留空
state.plot <- ggplot() +
  geom_polygon(data = sector.data, aes(x = x, y = y, group = sector, fill = state),
               color = NA, show.legend = TRUE) +
  geom_text(data = label.large, aes(x = x, y = y, label = label, color = text.color),
            family = font.family, size = label.size, show.legend = FALSE) +
  geom_segment(data = label.small,
               aes(x = anchor.x, y = anchor.y, xend = elbow.x, yend = y),
               color = leader.color, linewidth = 0.25) +
  geom_segment(data = label.small,
               aes(x = elbow.x, y = y, xend = line.end.x, yend = y),
               color = leader.color, linewidth = 0.25) +
  geom_text(data = label.small, aes(x = x, y = y, label = label),
            family = font.family, size = label.small.size, color = "#333333", hjust = 0.5) +
  scale_fill_manual(values = state.colors, limits = annotation.list,
                    breaks = annotation.list, labels = state.labels, drop = FALSE) +
  scale_color_identity() +
  coord_equal(xlim = c(-plot.limit, plot.limit), ylim = c(-plot.limit, plot.limit), expand = FALSE) +
  labs(title = "Chromatin states of csRNA-seq peaks", subtitle = ring.subtitle, fill = NULL) +
  theme_void(base_size = 8, base_family = font.family) +
  theme(plot.background = element_rect(fill = "white", color = NA),
        legend.position = "right", legend.text = element_text(size = 7.5),
        legend.key.size = grid::unit(3.5, "mm"),
        plot.title = element_text(size = 9, face = "bold", hjust = 0),
        plot.subtitle = element_text(size = 7.5, lineheight = 1.15, hjust = 0),
        plot.margin = margin(5, 5, 5, 5, unit = "mm")) +
  guides(fill = guide_legend(ncol = 1))

write.table(peak.annotation, file.path(out.dir, "csRNA_peak_state_annotation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(peak.state.overlap, file.path(out.dir, "csRNA_peak_state_overlap_bp.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(state.count, file.path(out.dir, "csRNA_chromatin_state_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(input.check, file.path(out.dir, "csRNA_state_input_check.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

pdf.file <- file.path(out.dir, "csRNA_chromatin_states_three_rings.pdf")
if (capabilities("cairo")) {
  cairo_pdf(pdf.file, width = figure.width / 25.4, height = figure.height / 25.4,
            family = font.family, bg = "white")
} else {
  pdf(pdf.file, width = figure.width / 25.4, height = figure.height / 25.4,
      family = font.family, useDingbats = FALSE, bg = "white")
}
print(state.plot)
dev.off()
writeLines(c("Requested font: Arial", paste("PDF device family:", font.family)),
           file.path(out.dir, "csRNA_state_font_info.txt"))

