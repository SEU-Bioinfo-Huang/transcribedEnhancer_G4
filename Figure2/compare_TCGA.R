if (!exists("tcga.files")) stop("Please source 00_config.R first.")

tcga.cells <- intersect(cell.list, "HEPG2")
for (icell in tcga.cells) {
  table.dir <- file.path(cell_output(icell), "tables")
  figure.dir <- file.path(cell_output(icell), "figures", "TCGA")
  dir.create(table.dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure.dir, recursive = TRUE, showWarnings = FALSE)
  membership.file <- file.path(table.dir, "target_gene_membership.csv")
  if (!file.exists(membership.file)) stop("Run target extraction first: ", membership.file)
  membership <- read.csv(membership.file, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("cell", "category", "gene.symbol", "group") %in% names(membership))) {
    stop("Unexpected target membership columns: ", membership.file)
  }
  membership <- membership[membership$cell == icell & membership$group %in% group.levels, ]

  if (!file.exists(tcga.files[[icell]])) stop("TCGA cache missing: ", tcga.files[[icell]])
  tcga.env <- new.env(parent = emptyenv())
  load(tcga.files[[icell]], envir = tcga.env)
  if (!exists(tcga.objects[[icell]], envir = tcga.env, inherits = FALSE)) {
    stop("Expected TCGA object missing: ", tcga.objects[[icell]])
  }
  tpm <- tcga.env[[tcga.objects[[icell]]]]
  if (!(is.matrix(tpm) || is.data.frame(tpm)) || is.null(rownames(tpm)) ||
      is.null(colnames(tpm)) || anyDuplicated(rownames(tpm)) || anyDuplicated(colnames(tpm))) {
    stop("TCGA TPM must be a gene × sample table with unique row and column names.")
  }
  if (is.data.frame(tpm) && !all(vapply(tpm, is.numeric, logical(1)))) {
    stop("TCGA TPM contains a nonnumeric column.")
  }
  tpm <- as.matrix(tpm)
  if (!is.numeric(tpm) || any(is.infinite(tpm)) || any(tpm < 0, na.rm = TRUE)) {
    stop("TCGA TPM contains nonnumeric, infinite, or negative values.")
  }
  tpm[is.na(tpm)] <- NA_real_
  cohort <- "TCGA-LIHC"
  condition.levels <- c("Adjacent normal", "Tumor")
  selected.codes <- c("01", "11")
  sample.audit <- data.frame(sample = colnames(tpm), patient = substr(colnames(tpm), 1, 12),
                             sample.code = substr(colnames(tpm), 14, 15),
                             cell = icell, cohort = cohort, stringsAsFactors = FALSE)
  sample.audit$valid.barcode <- grepl("^TCGA-[[:alnum:]]{2}-[[:alnum:]]{4}-[0-9]{2}", sample.audit$sample)
  sample.audit$included <- sample.audit$valid.barcode & sample.audit$sample.code %in% selected.codes
  sample.audit$condition <- ifelse(sample.audit$sample.code == "11", "Adjacent normal", "Tumor")
  sample.audit$condition[!sample.audit$included] <- NA_character_
  sample.audit$reason <- ifelse(!sample.audit$valid.barcode, "Invalid TCGA barcode",
                                ifelse(sample.audit$included, "Included", "Sample type not selected"))
  write.csv(sample.audit, file.path(table.dir, "TCGA_sample_audit.csv"), row.names = FALSE, na = "")
  if (!any(sample.audit$included)) stop("No eligible TCGA samples in ", cohort)
  selected <- sample.audit[sample.audit$included, , drop = FALSE]
  selected$key <- paste(selected$patient, selected$condition, sep = "|")
  patient.keys <- sort(unique(selected$key))
  patient.tpm <- do.call(cbind, lapply(patient.keys, function(k) {
    z <- tpm[, selected$sample[selected$key == k], drop = FALSE]
    a <- rowMeans(z, na.rm = TRUE)
    a[!is.finite(a)] <- NA_real_
    a
  }))
  dimnames(patient.tpm) <- list(rownames(tpm), patient.keys)
  patient.meta <- selected[match(patient.keys, selected$key), c("key", "patient", "condition")]
  patient.meta$n.aliquots <- as.integer(table(factor(selected$key, levels = patient.keys)))
  patient.meta$source.samples <- vapply(patient.keys, function(k) paste(sort(selected$sample[selected$key == k]), collapse = ";"), character(1))
  patient.log <- log2(patient.tpm + 1)
  rm(tpm, tcga.env)

  sample.rows <- list()
  gene.rows <- list()
  coverage.rows <- list()
  for (category in category.list) {
    for (igroup in group.levels) {
      genes <- sort(unique(membership$gene.symbol[membership$category == category & membership$group == igroup]))
      genes <- genes[!is.na(genes) & nzchar(genes)]
      matched <- intersect(genes, rownames(patient.log))
      z <- patient.log[matched, , drop = FALSE]
      values <- if (length(matched)) apply(z, 2, median, na.rm = TRUE) else rep(NA_real_, ncol(patient.log))
      values[!is.finite(values)] <- NA_real_
      n.available <- if (length(matched)) colSums(!is.na(z)) else rep(0L, ncol(patient.log))
      sample.rows[[length(sample.rows) + 1L]] <- data.frame(
        cell = icell, cohort = cohort, category = category, group = igroup,
        patient.meta, n.target.genes = length(genes), n.matched.genes = length(matched),
        n.available.genes = n.available, median.log2TPM = values, row.names = NULL)
      coverage.rows[[length(coverage.rows) + 1L]] <- data.frame(
        cell = icell, cohort = cohort, category = category, group = igroup,
        n.target.genes = length(genes), n.matched.genes = length(matched),
        n.missing.genes = length(setdiff(genes, matched)),
        n.all.NA.genes = if (length(matched)) sum(rowSums(!is.na(z)) == 0) else 0L,
        n.valid.patient.summaries = sum(is.finite(values)),
        missing.genes = paste(setdiff(genes, matched), collapse = ";"))
      for (condition in condition.levels) {
        if (!length(genes)) next
        selected.cols <- which(patient.meta$condition == condition)
        matched.index <- match(genes, rownames(patient.log))
        gene.log <- patient.log[matched.index, selected.cols, drop = FALSE]
        gene.tpm <- patient.tpm[matched.index, selected.cols, drop = FALSE]
        gene.median <- apply(gene.log, 1, median, na.rm = TRUE)
        tpm.median <- apply(gene.tpm, 1, median, na.rm = TRUE)
        gene.rows[[length(gene.rows) + 1L]] <- data.frame(
          cell = icell, cohort = cohort, category = category, group = igroup,
          gene.symbol = genes, matched.TCGA = !is.na(matched.index), condition = condition,
          n.patients = rowSums(!is.na(gene.log)), median.TPM = tpm.median,
          median.log2TPM = gene.median, row.names = NULL)
      }
    }
  }
  sample.summary <- do.call(rbind, sample.rows)
  coverage <- do.call(rbind, coverage.rows)
  gene.summary <- if (length(gene.rows)) do.call(rbind, gene.rows) else data.frame(
    cell = character(), cohort = character(), category = character(), group = character(),
    gene.symbol = character(), matched.TCGA = logical(), condition = character(),
    n.patients = integer(), median.TPM = numeric(), median.log2TPM = numeric())
  write.csv(sample.summary, file.path(table.dir, "TCGA_patient_targetset_expression.csv"), row.names = FALSE, na = "")
  write.csv(coverage, file.path(table.dir, "TCGA_target_gene_coverage.csv"), row.names = FALSE, na = "")
  write.csv(gene.summary, file.path(table.dir, "TCGA_target_gene_expression_by_condition.csv"), row.names = FALSE, na = "")

  group.tests <- list()
  condition.tests <- list()
  for (category in category.list) {
    for (condition in condition.levels) {
      x <- sample.summary[sample.summary$category == category & sample.summary$condition == condition, ]
      a <- x[x$group == group.levels[1], c("patient", "median.log2TPM")]
      b <- x[x$group == group.levels[2], c("patient", "median.log2TPM")]
      pairs <- merge(a, b, by = "patient", suffixes = c(".with", ".without"))
      pairs <- pairs[is.finite(pairs$median.log2TPM.with) & is.finite(pairs$median.log2TPM.without), ]
      difference <- pairs$median.log2TPM.with - pairs$median.log2TPM.without
      p <- if (nrow(pairs) < 2) NA_real_ else if (all(difference == 0)) 1 else
        stats::wilcox.test(pairs$median.log2TPM.with, pairs$median.log2TPM.without, paired = TRUE, alternative = "two.sided", exact = FALSE)$p.value
      group.tests[[length(group.tests) + 1L]] <- data.frame(cell = icell, cohort = cohort,
        category = category, condition = condition, n.pairs = nrow(pairs),
        median.with.minus.without = median(difference), p.value = p,
        comparison = "With csRNA peak - Without csRNA peak", test = "Paired Wilcoxon, two-sided")
    }
    for (igroup in group.levels) {
        x <- sample.summary[sample.summary$category == category & sample.summary$group == igroup, ]
        a <- x[x$condition == "Tumor", c("patient", "median.log2TPM")]
        b <- x[x$condition == "Adjacent normal", c("patient", "median.log2TPM")]
        pairs <- merge(a, b, by = "patient", suffixes = c(".tumor", ".normal"))
        pairs <- pairs[is.finite(pairs$median.log2TPM.tumor) & is.finite(pairs$median.log2TPM.normal), ]
        difference <- pairs$median.log2TPM.tumor - pairs$median.log2TPM.normal
        p <- if (nrow(pairs) < 2) NA_real_ else if (all(difference == 0)) 1 else
          stats::wilcox.test(pairs$median.log2TPM.tumor, pairs$median.log2TPM.normal, paired = TRUE, alternative = "two.sided", exact = FALSE)$p.value
        condition.tests[[length(condition.tests) + 1L]] <- data.frame(cell = icell, cohort = cohort,
          category = category, group = igroup, n.pairs = nrow(pairs),
          median.tumor.minus.normal = median(difference), p.value = p,
          comparison = "Tumor - Adjacent normal", test = "Paired Wilcoxon, two-sided")
    }
  }
  group.tests <- do.call(rbind, group.tests)
  group.tests$q.value <- p.adjust(group.tests$p.value, method = "BH", n = length(category.list) * length(condition.levels))
  group.tests$adjustment.family <- "All categories and conditions within this cell/cohort"
  group.tests$significance.basis <- significance.basis
  group.tests$significance.value <- if (significance.basis == "BH") group.tests$q.value else group.tests$p.value
  group.tests$significance.symbol <- significance_symbol(group.tests$significance.value)
  write.csv(group.tests, file.path(table.dir, "TCGA_paired_target_group_statistics.csv"), row.names = FALSE, na = "")
  if (length(condition.tests)) {
    condition.tests <- do.call(rbind, condition.tests)
    condition.tests$q.value <- p.adjust(condition.tests$p.value, method = "BH", n = length(category.list) * length(group.levels))
    condition.tests$adjustment.family <- "All categories and target groups in matched LIHC patients"
    condition.tests$significance.basis <- significance.basis
    condition.tests$significance.value <- if (significance.basis == "BH") condition.tests$q.value else condition.tests$p.value
    condition.tests$significance.symbol <- significance_symbol(condition.tests$significance.value)
    write.csv(condition.tests, file.path(table.dir, "TCGA_LIHC_matched_tumor_normal_statistics.csv"), row.names = FALSE, na = "")
  }

  for (category in category.list) {
    z <- sample.summary[sample.summary$category == category & is.finite(sample.summary$median.log2TPM), ]
    z$condition <- factor(z$condition, levels = condition.levels)
    z$group <- factor(z$group, levels = group.levels)
    z$box.x <- unname(tcga.condition.x[as.character(z$condition)] +
                      tcga.group.offset[as.character(z$group)])
    p <- ggplot(z, aes(x = box.x, y = median.log2TPM, fill = group,
                       group = interaction(condition, group))) +
      stat_boxplot(geom = "errorbar", position = "identity", width = tcga.box.width * 0.5,
                   linewidth = 0.35, colour = "#333333", na.rm = TRUE) +
      geom_boxplot(width = tcga.box.width, position = "identity", outlier.shape = NA, notch = FALSE,
                   colour = "#333333", linewidth = 0.35, na.rm = TRUE) +
      scale_fill_manual(values = group.colors, breaks = group.levels, limits = group.levels,
                         labels = group.labels[group.levels], drop = FALSE) +
      scale_x_continuous(breaks = unname(tcga.condition.x[condition.levels]),
                          labels = condition.levels, limits = tcga.x.limits,
                          expand = expansion(mult = 0)) +
      scale_y_continuous(breaks = nonnegative_breaks, expand = expansion(mult = 0)) +
      guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
      labs(title = "Tissue sample", x = category.labels[[category]],
           y = "Gene expression\nlog₂(TPM + 1)") + target.theme
    if (nrow(z)) {
      whiskers <- unlist(lapply(split(z$median.log2TPM, interaction(z$condition, z$group, drop = TRUE)),
                               function(v) {
                                 hinges <- quantile(v, c(0.25, 0.75), names = FALSE)
                                 keep <- v >= hinges[1] - 1.5 * diff(hinges) & v <= hinges[2] + 1.5 * diff(hinges)
                                 range(c(hinges, v[keep]))
                               }))
      span <- max(diff(range(whiskers)), 0.5)
      lower <- min(whiskers) - 0.06 * span
      upper <- max(whiskers) + 0.25 * span
      tests <- group.tests[group.tests$category == category, ]
      tests$x <- unname(tcga.condition.x[tests$condition])
      tests$x.left <- tests$x + min(tcga.group.offset)
      tests$x.right <- tests$x + max(tcga.group.offset)
      tests$y <- rep(max(whiskers) + 0.10 * span, nrow(tests))
      if (show.p.values && nrow(tests)) {
        p <- p + geom_segment(data = tests, aes(x = x.left, xend = x.right, y = y, yend = y),
                               inherit.aes = FALSE, linewidth = 0.3) +
          geom_segment(data = tests, aes(x = x.left, xend = x.left, y = y, yend = y - 0.025 * span),
                       inherit.aes = FALSE, linewidth = 0.3) +
          geom_segment(data = tests, aes(x = x.right, xend = x.right, y = y, yend = y - 0.025 * span),
                       inherit.aes = FALSE, linewidth = 0.3) +
          geom_text(data = tests, aes(x = x, y = y + 0.06 * span, label = significance.symbol),
                    inherit.aes = FALSE, size = 3, family = font.family)
      }
      p <- p + coord_cartesian(ylim = c(lower, upper))
    } else {
      p <- p + annotate("text", x = mean(tcga.condition.x), y = 0.5,
                         label = "No matched target-gene expression", size = 2.5, family = font.family) +
        coord_cartesian(ylim = c(0, 1))
    }
    save_target_plot(p, file.path(figure.dir, paste0(icell, "_", category, "_TCGA_target_expression.pdf")),
                     width = tcga.plot.width, height = tcga.plot.height)
  }
}
