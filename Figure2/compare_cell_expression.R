if (!exists("output.root")) stop("请先 source('target_config.R')，或运行 run_all.R。")

for (icell in cell.list) {
  table.dir <- file.path(cell_output(icell), "tables")
  figure.dir <- file.path(cell_output(icell), "figures", "cell_expression")
  membership.file <- file.path(table.dir, "target_gene_membership.csv")
  if (!file.exists(membership.file)) stop("请先完成 01_extract_targets.R：", membership.file)
  targets <- read.csv(membership.file, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("cell", "category", "gene.symbol", "group")
  if (!all(required %in% names(targets))) stop("Target membership 缺少列：", membership.file)
  if (anyNA(targets[, required]) || any(!nzchar(targets$gene.symbol)) ||
      any(targets$cell != icell) || any(!targets$category %in% category.list) ||
      any(!targets$group %in% c(group.levels, "Shared"))) stop("Target membership 内容不一致：", icell)
  if (anyDuplicated(targets[, c("category", "gene.symbol")])) {
    stop("同一类别的 target gene 重复；请先检查 membership：", icell)
  }

  expression.file <- expression.files[[icell]]
  expression <- read.delim(expression.file, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("SYMBOL", "TPM", "gene_id") %in% names(expression))) {
    stop("表达文件需要 SYMBOL、TPM、gene_id 列：", expression.file)
  }
  tpm.numeric <- suppressWarnings(as.numeric(expression$TPM))
  if (any(!is.na(expression$TPM) & is.na(tpm.numeric)) ||
      any(!is.na(tpm.numeric) & (!is.finite(tpm.numeric) | tpm.numeric < 0))) {
    stop("TPM 含无效、无穷或负值：", expression.file)
  }
  expression$TPM <- tpm.numeric
  expression <- expression[!is.na(expression$SYMBOL) & nzchar(expression$SYMBOL),
                           c("SYMBOL", "gene_id", "TPM"), drop = FALSE]
  expression <- unique(expression)
  conflict <- unique(expression$SYMBOL[duplicated(expression$SYMBOL)])
  if (length(conflict)) {
    stop("同一 SYMBOL 对应多个 gene_id / TPM，未自动选择：", icell, "; ",
         paste(head(conflict, 12), collapse = ", "))
  }
  expression.index <- match(targets$gene.symbol, expression$SYMBOL)
  targets$expression.gene.id <- expression$gene_id[expression.index]
  targets$TPM <- expression$TPM[expression.index]
  targets$log2.TPM.plus1 <- log2(targets$TPM + 1)
  targets$expression.file <- rep(expression.file, nrow(targets))
  targets$expression.available <- !is.na(targets$TPM)
  targets$shared.target <- targets$group == "Shared"
  targets$comparison.exclusion <- ifelse(targets$shared.target, "Shared target", "")
  missing.tpm <- !targets$expression.available
  targets$comparison.exclusion[missing.tpm] <- paste0(
    targets$comparison.exclusion[missing.tpm],
    ifelse(targets$shared.target[missing.tpm], "; ", ""), "Missing TPM")
  zero.excluded <- !keep.zero.tpm & !missing.tpm & targets$TPM == 0
  targets$comparison.exclusion[zero.excluded] <- paste0(
    targets$comparison.exclusion[zero.excluded],
    ifelse(targets$shared.target[zero.excluded], "; ", ""), "TPM=0 excluded by option")
  targets$used.in.comparison <- targets$comparison.exclusion == ""
  dir.create(table.dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(targets, file.path(table.dir, "cell_target_expression.csv"), row.names = FALSE, na = "NA")

  statistics <- list()
  box.summary <- list()
  for (icategory in category.list) {
    current <- targets[targets$category == icategory & targets$used.in.comparison, , drop = FALSE]
    values <- lapply(group.levels, function(g) current$log2.TPM.plus1[current$group == g])
    n.gene <- lengths(values)
    medians <- vapply(values, function(z) if (length(z)) median(z) else NA_real_, numeric(1))
    p.value <- NA_real_
    test.status <- "tested"
    if (any(n.gene < 2)) {
      test.status <- "not_tested_fewer_than_two_genes_in_a_group"
    } else if (length(unique(unlist(values))) < 2) {
      test.status <- "not_tested_all_expression_values_identical"
    } else {
      test <- tryCatch(stats::wilcox.test(values[[1]], values[[2]], alternative = "two.sided",
                                  exact = FALSE), error = function(e) NULL)
      if (is.null(test) || !is.finite(test$p.value)) {
        test.status <- "not_tested_wilcoxon_undefined"
      } else p.value <- test$p.value
    }
    statistics[[icategory]] <- data.frame(
      cell = icell, category = icategory, n.with = n.gene[1], n.without = n.gene[2],
      median.log2TPM.with = medians[1], median.log2TPM.without = medians[2],
      median.difference.with.minus.without = medians[1] - medians[2],
      p.value = p.value, test.status = test.status,
      test = "Two-sided Wilcoxon rank-sum; exact=FALSE",
      unit = "Unique genes; exploratory, not biological replicates")
    for (j in seq_along(group.levels)) {
      z <- values[[j]]
      quartiles <- if (length(z)) unname(quantile(z, c(0.25, 0.5, 0.75))) else rep(NA_real_, 3)
      iqr <- quartiles[3] - quartiles[1]
      within.whiskers <- z[z >= quartiles[1] - 1.5 * iqr & z <= quartiles[3] + 1.5 * iqr]
      box.summary[[length(box.summary) + 1]] <- data.frame(
        cell = icell, category = icategory, group = group.levels[j], n.genes = length(z),
        n.zero = sum(z == 0), lower.hinge = quartiles[1], median = quartiles[2],
        upper.hinge = quartiles[3],
        lower.whisker = if (length(within.whiskers)) min(within.whiskers) else NA_real_,
        upper.whisker = if (length(within.whiskers)) max(within.whiskers) else NA_real_,
        n.hidden.outliers = length(z) - length(within.whiskers))
    }
  }
  statistics <- do.call(rbind, statistics)
  rownames(statistics) <- NULL
  statistics$q.BH <- p.adjust(statistics$p.value, method = "BH", n = length(category.list))
  statistics$BH.family <- "Four enhancer-category comparisons within this cell"
  statistics$significance.basis <- significance.basis
  statistics$significance.value <- if (significance.basis == "BH") statistics$q.BH else statistics$p.value
  statistics$significance.symbol <- significance_symbol(statistics$significance.value)
  box.summary <- do.call(rbind, box.summary)
  write.csv(statistics, file.path(table.dir, "cell_expression_statistics.csv"), row.names = FALSE, na = "NA")
  write.csv(box.summary, file.path(table.dir, "cell_expression_box_summary.csv"), row.names = FALSE, na = "NA")

  for (icategory in category.list) {
    current <- targets[targets$category == icategory & targets$used.in.comparison, , drop = FALSE]
    current$group <- factor(current$group, levels = group.levels)
    current$box.x <- unname(cell.group.x[as.character(current$group)])
    current.summary <- box.summary[box.summary$category == icategory, , drop = FALSE]
    current.test <- statistics[statistics$category == icategory, , drop = FALSE]
    whisker.top <- max(c(0, current.summary$upper.whisker), na.rm = TRUE)
    data.height <- max(1, whisker.top)
    bracket.y <- whisker.top + 0.10 * data.height
    plot.top <- whisker.top + 0.23 * data.height
    plot.bottom <- -0.035 * data.height
    p <- ggplot(current, aes(x = box.x, y = log2.TPM.plus1, fill = group, group = group)) +
      stat_boxplot(geom = "errorbar", position = "identity", width = box.width * 0.5,
                   linewidth = 0.35, colour = "#333333", na.rm = TRUE) +
      geom_boxplot(width = box.width, position = "identity", outlier.shape = NA, notch = FALSE,
                   linewidth = 0.35, colour = "#333333", na.rm = TRUE) +
      scale_fill_manual(values = group.colors, limits = group.levels,
                         labels = group.labels[group.levels], drop = FALSE) +
      scale_x_continuous(breaks = unname(cell.group.x),
                          labels = unname(group.axis.labels[group.levels]),
                          limits = cell.x.limits, expand = expansion(mult = 0)) +
      scale_y_continuous(breaks = nonnegative_breaks, expand = expansion(mult = 0)) +
      coord_cartesian(ylim = c(plot.bottom, plot.top)) +
      labs(title = paste(cell.labels[[icell]], "cell line"),
           x = category.labels[[icategory]], y = "Gene expression\nlog₂(TPM + 1)") +
      target.theme + theme(legend.position = "none")
    if (!nrow(current)) {
      p <- p + annotate("text", x = mean(cell.group.x), y = plot.top / 2,
                         label = "No evaluable target genes", size = 2.5, family = font.family)
    } else if (show.p.values) {
      p <- p + annotate("segment", x = min(cell.group.x), xend = max(cell.group.x),
                         y = bracket.y, yend = bracket.y, linewidth = 0.3) +
        annotate("segment", x = unname(cell.group.x), xend = unname(cell.group.x),
                 y = bracket.y, yend = bracket.y - 0.025 * data.height, linewidth = 0.3) +
        annotate("text", x = mean(cell.group.x), y = bracket.y + 0.055 * data.height,
                 label = current.test$significance.symbol, size = 3, family = font.family)
    }
    save_target_plot(p, file.path(figure.dir, paste0(icell, "_", icategory, "_target_expression.pdf")),
                     width = cell.plot.width, height = cell.plot.height)
  }
}
