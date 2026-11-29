needed.packages <- "ggplot2"
if (isTRUE(cfg$export.svg)) needed.packages <- c(needed.packages, "svglite")
if (isTRUE(cfg$export.png)) needed.packages <- c(needed.packages, "ragg")
missing.packages <- needed.packages[!vapply(needed.packages, requireNamespace,
                                           logical(1), quietly = TRUE)]
if (length(missing.packages)) {
  stop("缺少 R 包：", paste(missing.packages, collapse = ", "),
       "。请安装后重试；不会改用其他绘图后端。", call. = FALSE)
}
if (!capabilities("cairo")) stop("当前 R 缺少 Cairo PDF 支持。", call. = FALSE)
if (!is.numeric(cfg$font.size) || cfg$font.size < 6.5) {
  stop("cfg$font.size 请设置为至少 6.5 pt，以保留最终印刷字号。", call. = FALSE)
}
for (parameter in c("score.cap", "q.cap", "frequency.cap", "width.mm", "row.height.mm")) {
  value <- cfg[[parameter]]
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value <= 0) {
    stop("无效绘图参数：cfg$", parameter, call. = FALSE)
  }
}

objects.file <- file.path(summary.dir, "1tables", "summary_objects.rds")
if (!file.exists(objects.file)) {
  stop("请先运行 01_summarize_motifs.R；未找到：", objects.file, call. = FALSE)
}
objects <- readRDS(objects.file)
selection.parameters <- c("cell.list", "peak.list", "min.group.n", "min.target.hits", "q.cutoff", "rows.per.type", "motif.list.file")
if (!is.null(objects$config)) for (parameter in selection.parameters) {
  if (!identical(cfg[[parameter]], objects$config[[parameter]])) {
    stop("汇总参数已变化：", parameter, "；请先运行 Rscript run_all.R summarize。", call. = FALSE)
  }
}
needed.objects <- c("group.layout", "homer.long", "fimo.long", "selection")
if (!all(needed.objects %in% names(objects))) {
  stop("summary_objects.rds 缺少所需对象。", call. = FALSE)
}
group.layout <- as.data.frame(objects$group.layout, stringsAsFactors = FALSE)
homer.long <- as.data.frame(objects$homer.long, stringsAsFactors = FALSE)
fimo.long <- as.data.frame(objects$fimo.long, stringsAsFactors = FALSE)
selection <- as.data.frame(objects$selection, stringsAsFactors = FALSE)

assert.columns <- function(data, columns, label) {
  missing.columns <- setdiff(columns, names(data))
  if (length(missing.columns)) {
    stop(label, " 缺少列：", paste(missing.columns, collapse = ", "), call. = FALSE)
  }
}
assert.columns(group.layout,
               c("group_id", "cell", "peak_type", "strand_group", "g4_group", "view",
                 "column.order", "column.label", "n_tss", "peak.label"), "group.layout")
assert.columns(homer.long, c("group_id", "motif_id", "motif_label", "log2_enrichment",
                             "neglog10_q", "q_value", "target_percent", "status"), "homer.long")
assert.columns(fimo.long, c("group_id", "motif_id", "motif_label", "percent_hit",
                            "n_hit", "n_tss", "status"), "fimo.long")
assert.columns(selection, c("database", "motif_id", "row.order", "row.label",
                            "selection_reason"), "selection")
for (data.name in c("homer.long", "fimo.long")) {
  data <- get(data.name)
  if (anyDuplicated(paste(data$group_id, data$motif_id, sep = "\t"))) {
    stop(data.name, " 的 group_id + motif_id 不唯一，禁止隐式合并。", call. = FALSE)
  }
}
if (anyDuplicated(paste(selection$database, selection$motif_id, sep = "\t"))) {
  stop("selection 的 database + motif_id 不唯一。", call. = FALSE)
}

figures.dir <- file.path(summary.dir, "2figures")
source.dir <- file.path(figures.dir, "source_data")
for (directory in c(figures.dir, source.dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}
palette.colors <- c("#FFFFFF", "#DADAEB", "#9E9AC8", "#54278F")
missing.color <- "#D9D9D9"
cell.labels <- c(HEPG2 = "HepG2", K562 = "K562")
figure.records <- list()

make.plot.data <- function(layout, selected, database, metric, cap) {
  input <- if (database == "HOMER") homer.long else fimo.long
  expected <- expand.grid(group_id = as.character(layout$group_id),
                          motif_id = as.character(selected$motif_id),
                          stringsAsFactors = FALSE)
  input.index <- match(paste(expected$group_id, expected$motif_id, sep = "\t"),
                       paste(input$group_id, input$motif_id, sep = "\t"))
  if (anyNA(input.index)) {
    stop("输入未提供完整 group × motif 网格；不能把缺失行补为零。", call. = FALSE)
  }
  data <- input[input.index, , drop = FALSE]
  layout.index <- match(data$group_id, layout$group_id)
  if (database == "JASPAR" && any(data$n_tss != layout$n_tss[layout.index], na.rm = TRUE)) {
    stop("FIMO 与列定义中的 n_tss 不一致。", call. = FALSE)
  }
  for (column in setdiff(names(layout), "group_id")) data[[column]] <- layout[[column]][layout.index]
  select.index <- match(data$motif_id, selected$motif_id)
  for (column in c("row.order", "row.label", "selection_reason")) {
    data[[column]] <- selected[[column]][select.index]
  }
  data$database <- database
  data$metric <- metric
  data$display.cap <- cap
  if (metric == "HOMER_log2enrichment") {
    data$raw.score <- data$log2_enrichment
    data$positive.score <- pmax(data$raw.score, 0)
    data$positive.score[data$status != "tested"] <- NA_real_
  } else if (metric == "HOMER_neglog10q") {
    data$raw.score <- data$neglog10_q
    data$positive.score <- data$raw.score
    data$positive.score[!is.na(data$log2_enrichment) & data$log2_enrichment <= 0] <- 0
    data$positive.score[data$status != "tested" | is.na(data$log2_enrichment)] <- NA_real_
  } else {
    data$raw.score <- data$percent_hit
    data$positive.score <- data$raw.score
    data$positive.score[data$status != "observed" | data$n_tss == 0] <- NA_real_
  }
  data$display.score <- pmin(data$positive.score, cap)
  data$color.saturated <- !is.na(data$positive.score) & data$positive.score >= cap
  data$low.n <- data$n_tss > 0 & data$n_tss < cfg$min.group.n
  data <- data[order(data$row.order, data$column.order), , drop = FALSE]
  rownames(data) <- NULL
  data
}

score.legend <- function(metric) {
  switch(metric,
         HOMER_log2enrichment = "Motif enrichment score (log2)",
         HOMER_neglog10q = "Positive motif enrichment (-log10 BH q)",
         JASPAR_percent = "TSS with motif (%)")
}

figure.legend <- function(cell, view, metric, cap, data) {
  score.description <- switch(metric,
    HOMER_log2enrichment = paste0(
      "Color shows the non-negative display of the existing HOMER log2 enrichment ",
      "score against dinucleotide-shuffled background. Negative enrichment scores ",
      "are displayed at zero; the original signed values remain in Source Data."),
    HOMER_neglog10q = paste0(
      "Color shows -log10(BH q) only when HOMER log2 enrichment is positive. ",
      "Depletion/non-positive enrichment is displayed at zero, and raw q values ",
      "are preserved. BH correction uses the full tested motif family, not only ",
      "the displayed rows. This score reflects statistical evidence and is influenced by sample size."),
    JASPAR_percent = paste0(
      "Color shows the percentage of TSS windows with at least one FIMO hit ",
      "for each JASPAR motif. This is an occurrence frequency, not an enrichment ",
      "score. A dagger identifies groups with fewer than ", cfg$min.group.n,
      " TSS; these frequencies are descriptive only."))
  group.description <- if (view == "strandG4") {
    paste0("Within each peak type and TSS strand, G4+ only, G4- only, G4-both and ",
           "non-G4 are mutually exclusive. For negative-strand TSS, G4- only is ",
           "the same-strand category and G4+ only is the opposite-strand category. ",
           "G4-both is shown separately and is not added to the two G4-only columns.")
  } else {
    paste0("Within each peak type and TSS strand, G4 overlap combines same-only, ",
           "opposite-only and both-strand overlap; non-G4 includes none. ",
           "The displayed scores for pooled groups come from their own result rows; ",
           "P values and q values are never summed across groups.")
  }
  paste0(cell, ". ", group.description, "\n\n", score.description, "\n\n",
         "The enhancer definition follows overlap of the parent PINTS peak with ",
         "merged enhancer states; all corresponding parent-peak TSS are retained. ",
         "n denotes distinct TSS windows, not biological replicates. Bidirectional ",
         "parent peaks contribute their separate positive- and negative-strand TSS. ",
         "Motifs are sequence-based TF-binding candidates and do not establish ",
         "TF occupancy, activity, or group-specific binding. Motif rows are selected ",
         "by the predeclared balanced bidirectional/unidirectional selection; the ",
         "same database-specific row set and order are used across cells and views. ",
         "HOMER and JASPAR models are kept in separate figures and are not matched ",
         "by TF-name similarity.\n\n",
         "The scale is shared across all columns and cells for this metric. Values ",
         "at or above ", format(cap, trim = TRUE), " use the same darkest color. ",
         "No row z-score, per-column scaling or missing-to-zero imputation is used. ",
         "Grey denotes an unavailable/not-tested or empty group. White denotes a ",
         "measured score of zero, including non-positive enrichment in HOMER panels. ",
         "No error bars or replicate-level inference are represented by these heatmaps.\n\n",
         "Displayed cells: ", nrow(data), "; unavailable: ", sum(is.na(data$display.score)),
         "; saturated at the upper color limit: ", sum(data$color.saturated), ".")
}

make.heatmap <- function(data, layout, selected, cell, metric, cap) {
  data$plot.column <- factor(data$group_id, levels = layout$group_id)
  data$plot.row <- factor(data$motif_id, levels = rev(selected$motif_id))
  data$peak.label <- factor(data$peak.label, levels = unique(layout$peak.label))
  column.labels <- gsub("\n", " / ", layout$column.label, fixed = TRUE)
  small.group <- layout$n_tss > 0 & layout$n_tss < cfg$min.group.n
  dagger <- if (metric == "JASPAR_percent") ifelse(small.group, "\u2020", "") else ""
  column.labels <- paste0(column.labels, " (n = ", layout$n_tss, dagger, ")")
  names(column.labels) <- layout$group_id
  row.labels <- setNames(selected$row.label, selected$motif_id)
  legend.breaks <- unique(c(0, cap / 2, cap))
  legend.labels <- format(legend.breaks, trim = TRUE, scientific = FALSE)
  legend.labels[length(legend.labels)] <- paste0("\u2265", format(cap, trim = TRUE))
  metric.caption <- if (metric == "JASPAR_percent") {
    paste0("Grey: empty/unavailable.  \u2020 n < ", cfg$min.group.n, ": descriptive only.")
  } else {
    "Grey: not tested/empty. White: no positive enrichment."
  }
  cell.label <- if (cell %in% names(cell.labels)) unname(cell.labels[cell]) else cell
  ggplot2::ggplot(data, ggplot2::aes(x = plot.column, y = plot.row, fill = display.score)) +
    ggplot2::geom_tile(width = 1, height = 1) +
    ggplot2::facet_grid(. ~ peak.label, scales = "free_x", space = "free_x") +
    ggplot2::scale_x_discrete(position = "top", labels = column.labels,
                              expand = ggplot2::expansion(add = 0), drop = TRUE) +
    ggplot2::scale_y_discrete(position = "right", labels = row.labels,
                              expand = ggplot2::expansion(add = 0), drop = FALSE) +
    ggplot2::scale_fill_gradientn(colors = palette.colors, limits = c(0, cap),
                                 breaks = legend.breaks, labels = legend.labels,
                                 na.value = missing.color, name = score.legend(metric)) +
    ggplot2::labs(title = cell.label, x = NULL, y = NULL, caption = metric.caption) +
    ggplot2::guides(fill = ggplot2::guide_colorbar(title.position = "top",
                                                 title.hjust = 0.5,
                                                 barwidth = grid::unit(40, "mm"),
                                                 barheight = grid::unit(2.8, "mm"),
                                                 ticks.colour = "#555555")) +
    ggplot2::theme_minimal(base_size = 7, base_family = "sans") +
    ggplot2::theme(
      text = ggplot2::element_text(size = cfg$font.size, family = cfg$font.family),
      panel.grid = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.border = ggplot2::element_rect(fill = NA, colour = "#5A5A5A", linewidth = 0.3),
      panel.spacing.x = grid::unit(3.5, "mm"),
      strip.background = ggplot2::element_blank(),
      strip.text.x = ggplot2::element_text(size = cfg$font.size + 0.5,
                                          margin = ggplot2::margin(b = 5)),
      axis.ticks = ggplot2::element_blank(),
      axis.text.x.top = ggplot2::element_text(angle = 90, hjust = 0, vjust = 0.5,
                                             colour = "#222222", size = cfg$font.size,
                                             margin = ggplot2::margin(b = 3)),
      axis.text.y.right = ggplot2::element_text(colour = "#222222", size = cfg$font.size,
                                               margin = ggplot2::margin(l = 4)),
      plot.title = ggplot2::element_text(size = cfg$font.size + 1, face = "bold", hjust = 0),
      plot.caption = ggplot2::element_text(size = cfg$font.size, hjust = 0,
                                           margin = ggplot2::margin(t = 4)),
      legend.position = "bottom", legend.justification = "center",
      legend.title = ggplot2::element_text(size = cfg$font.size),
      legend.text = ggplot2::element_text(size = cfg$font.size),
      legend.margin = ggplot2::margin(t = 3, b = 1),
      plot.margin = ggplot2::margin(5, 6, 5, 5, unit = "mm")
    )
}

export.heatmap <- function(plot, prefix, height.mm) {
  width.in <- cfg$width.mm / 25.4
  height.in <- height.mm / 25.4
  save.device <- function(open.device) {
    open.device()
    device.open <- TRUE
    on.exit(if (device.open) grDevices::dev.off(), add = TRUE)
    grob <- ggplot2::ggplotGrob(plot)
    grid::grid.newpage()
    grid::grid.draw(grob)
    grDevices::dev.off()
    device.open <- FALSE
  }
  save.device(function() grDevices::cairo_pdf(paste0(prefix, ".pdf"),
                                             width = width.in, height = height.in,
                                             family = cfg$font.family))
  if (isTRUE(cfg$export.svg)) {
    save.device(function() svglite::svglite(paste0(prefix, ".svg"),
                                           width = width.in, height = height.in,
                                           bg = "white"))
  }
  if (isTRUE(cfg$export.png)) {
    save.device(function() ragg::agg_png(paste0(prefix, ".png"),
                                        width = width.in, height = height.in,
                                        units = "in", res = 600, background = "white"))
  }
}

metric.specification <- data.frame(
  database = c("HOMER", "HOMER", "JASPAR"),
  metric = c("HOMER_log2enrichment", "HOMER_neglog10q", "JASPAR_percent"),
  cap = c(cfg$score.cap, cfg$q.cap, cfg$frequency.cap), stringsAsFactors = FALSE)

for (cell in cfg$cell.list) {
  for (view in c("strandG4", "G4any")) {
    layout <- group.layout[group.layout$cell == cell & group.layout$view == view, , drop = FALSE]
    layout <- layout[order(match(layout$peak_type, cfg$peak.list), layout$column.order), , drop = FALSE]
    if (anyDuplicated(layout$group_id) || !nrow(layout)) {
      stop(cell, "/", view, " 的列定义为空或 group_id 重复。", call. = FALSE)
    }
    expected.columns <- if (view == "strandG4") 16L else 8L
    if (nrow(layout) != expected.columns || length(unique(layout$peak_type)) != 2L) {
      stop(cell, "/", view, " 必须含两种 peak 的完整列集合。", call. = FALSE)
    }
    for (index in seq_len(nrow(metric.specification))) {
      database <- metric.specification$database[index]
      metric <- metric.specification$metric[index]
      cap <- metric.specification$cap[index]
      selected <- selection[selection$database == database, , drop = FALSE]
      selected <- selected[order(selected$row.order), , drop = FALSE]
      if (!nrow(selected)) stop(database, " 未选出 motif 行，停止绘图。", call. = FALSE)
      data <- make.plot.data(layout, selected, database, metric, cap)
      figure.id <- paste(cell, "merged_enhancer_bidirectional_unidirectional_TSS",
                         view, metric, sep = "_")
      prefix <- file.path(figures.dir, figure.id)
      source.file <- file.path(source.dir, paste0(figure.id, "_source_data.tsv"))
      utils::write.table(data, source.file, sep = "\t", quote = TRUE,
                          row.names = FALSE, na = "NA")
      legend.file <- paste0(prefix, "_legend.txt")
      writeLines(figure.legend(cell, view, metric, cap, data), legend.file, useBytes = TRUE)
      height.mm <- max(85, nrow(selected) * cfg$row.height.mm + 66)
      plot <- make.heatmap(data, layout, selected, cell, metric, cap)
      export.heatmap(plot, prefix, height.mm)
      figure.records[[length(figure.records) + 1L]] <- data.frame(
        figure_id = figure.id, cell = cell, view = view, database = database,
        metric = metric, cap = cap, n_motifs = nrow(selected), n_columns = nrow(layout),
        pdf = paste0(prefix, ".pdf"),
        svg = if (isTRUE(cfg$export.svg)) paste0(prefix, ".svg") else NA_character_,
        png = if (isTRUE(cfg$export.png)) paste0(prefix, ".png") else NA_character_,
        source_data = source.file, legend = legend.file,
        stringsAsFactors = FALSE)
      message("已绘制：", figure.id)
    }
  }
}
utils::write.table(do.call(rbind, figure.records), file.path(figures.dir, "figure_manifest.tsv"),
                    sep = "\t", quote = TRUE, row.names = FALSE, na = "NA")
message("Figures: ", figures.dir)
