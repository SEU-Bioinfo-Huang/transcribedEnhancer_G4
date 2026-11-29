read.tab <- function(path, preserve.character = c("p_value", "q_value", "q_value_global")) {
  if (!file.exists(path)) stop("缺少输入：", path)
  header <- names(read.delim(path, nrows = 0, check.names = FALSE))
  classes <- rep(NA_character_, length(header)); names(classes) <- header
  classes[intersect(preserve.character, header)] <- "character"
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE,
             na.strings = c("NA", ""), colClasses = classes)
}
write.tab <- function(x, name) write.table(x, file.path(table.dir, name), sep = "\t", quote = TRUE, row.names = FALSE, na = "NA", qmethod = "double")
need.cols <- function(x, n, label) {
  if (!all(n %in% names(x))) stop(label, " 缺少列：", paste(setdiff(n, names(x)), collapse = ", "))
}
unique.key <- function(x, cols, label) {
  if (anyDuplicated(x[cols])) stop(label, " 出现重复键：", paste(cols, collapse = ", "))
}
if (cfg$min.group.n < 20 || cfg$rows.per.type < 1 || cfg$min.target.hits < 1 ||
    cfg$q.cutoff <= 0 || cfg$q.cutoff >= 1) stop("请检查 config.R 中样本量、行数和 q 阈值")
input.paths <- c(
  groups = file.path(motif.root, "2TSSG4/5tables/group_manifest.tsv"),
  homer = file.path(motif.root, "2TSSG4/5tables/homer_known_enrichment.tsv"),
  homer.status = file.path(motif.root, "2TSSG4/5tables/homer_run_status.tsv"),
  fimo = file.path(motif.root, "2TSSG4/5tables/motif_frequencies.tsv"),
  homer.anchor = file.path(motif.root, "1TSS/5tables/homer_known_enrichment.tsv"),
  differential.anchor = file.path(motif.root, "1TSS/5tables/motif_differential.tsv"),
  differential.g4 = file.path(motif.root, "2TSSG4/5tables/motif_differential.tsv"),
  metadata = file.path(motif.root, "0shared/tss_metadata.tsv")
)
groups <- read.tab(input.paths["groups"])
homer.q.columns <- c("q_value", "original_full_database_q_value", "homer_raw_q_value_reported")
homer <- read.tab(input.paths["homer"], preserve.character = homer.q.columns)
homer.status <- read.tab(input.paths["homer.status"])
fimo <- read.tab(input.paths["fimo"])
homer.anchor <- read.tab(input.paths["homer.anchor"], preserve.character = homer.q.columns)
diff.anchor <- read.tab(input.paths["differential.anchor"])
diff.g4 <- read.tab(input.paths["differential.g4"])
tss <- read.tab(input.paths["metadata"])
need.cols(tss, c("seq_id", "cell", "peak_type", "strand", "relative_status", "valid"), "TSS metadata")
unique.key(tss, "seq_id", "TSS metadata")
if (any(!tss$relative_status[tss$valid == 1] %in% c("same_only", "opposite_only", "both", "none"))) stop("有效 TSS 存在未知 G4 状态")
need.cols(groups, c("group_id", "cell", "peak_type", "strand_group", "g4_group", "n_tss"), "groups")
need.cols(homer, c("group_id", "motif_id", "motif_label", "log2_enrichment", "neglog10_q", "q_value", "target_percent", "target_motif_count"), "HOMER")
need.cols(fimo, c("group_id", "motif_id", "motif_label", "n_hit", "n_tss", "percent_hit"), "FIMO")
unique.key(groups, "group_id", "groups")
unique.key(homer, c("group_id", "motif_id"), "HOMER")
unique.key(fimo, c("group_id", "motif_id"), "FIMO")

layout.list <- list()
for (icell in cfg$cell.list) for (iview in c("strandG4", "G4any")) {
  col.number <- 0L
  for (ipeak in cfg$peak.list) for (istrand in c("plus", "minus")) {
    state.list <- if (iview == "strandG4") c("same_only", "opposite_only", "both", "none") else c("G4any", "none")
    for (istate in state.list) {
      col.number <- col.number + 1L
      id <- paste(icell, ipeak, istrand, istate, sep = "_")
      k <- match(id, groups$group_id)
      if (is.na(k)) stop("分组不存在：", id)
      g4.label <- switch(istate, same_only = if (istrand == "plus") "G4+ only" else "G4- only",
                         opposite_only = if (istrand == "plus") "G4- only" else "G4+ only",
                         both = "G4-both", none = "non-G4", G4any = "G4 overlap")
      layout.list[[length(layout.list) + 1L]] <- data.frame(
        group_id = id, cell = icell, peak_type = ipeak, strand_group = istrand,
        g4_group = istate, view = iview, column.order = col.number,
        column.label = paste0(if (istrand == "plus") "TSS+" else "TSS-", "\n", g4.label),
        n_tss = groups$n_tss[k],
        peak.label = if (ipeak == "bidirectional") "Bidirectional eRNA region" else "Unidirectional eRNA region"
      )
    }
  }
}
group.layout <- do.call(rbind, layout.list)
group.info <- unique(group.layout[c("group_id", "cell", "peak_type", "strand_group", "g4_group", "n_tss")])
unique.key(group.info, "group_id", "requested groups")

for (i in seq_len(nrow(group.info))) {
  g <- group.info[i, ]
  take <- tss$valid == 1 & tss$cell == g$cell & tss$peak_type == g$peak_type & tss$strand == g$strand_group
  states <- if (g$g4_group == "G4any") c("same_only", "opposite_only", "both") else g$g4_group
  observed.n <- sum(take & tss$relative_status %in% states)
  if (observed.n != g$n_tss) stop("TSS 分母与 manifest 不同：", g$group_id)
}
for (icell in cfg$cell.list) for (ipeak in cfg$peak.list) for (istrand in c("plus", "minus")) {
  z <- subset(group.info, cell == icell & peak_type == ipeak & strand_group == istrand)
  if (sum(z$n_tss[z$g4_group %in% c("same_only", "opposite_only", "both")]) != z$n_tss[z$g4_group == "G4any"]) stop("G4any 并集核对失败")
  total.n <- sum(tss$valid == 1 & tss$cell == icell & tss$peak_type == ipeak & tss$strand == istrand)
  if (sum(z$n_tss[z$g4_group != "G4any"]) != total.n) stop("四种互斥状态未覆盖全部 TSS")
}

homer.models <- unique(homer[c("motif_id", "motif_label")])
fimo.models <- unique(fimo[c("motif_id", "motif_label")])
unique.key(homer.models, "motif_id", "HOMER model labels")
unique.key(fimo.models, "motif_id", "FIMO model labels")
homer.grid <- merge(group.info, homer.models, by = NULL)
homer.measure <- homer[, setdiff(names(homer), c("cell", "peak_type", "strand_group", "g4_group", "n_tss", "motif_label")), drop = FALSE]
homer.long <- merge(homer.grid, homer.measure, by = c("group_id", "motif_id"), all.x = TRUE, sort = FALSE)
run.status <- homer.status$status[match(homer.long$group_id, homer.status$group_id)]
if (any(homer.long$n_tss >= cfg$min.group.n & (is.na(run.status) | !run.status %in% c("complete", "cached")))) stop("某个足量组的 HOMER 未完成；请先核对旧分析，不能画成无富集")
if (any(homer.long$n_tss >= cfg$min.group.n & is.na(homer.long$target_motif_count))) stop("足量组缺少完整 HOMER 模型结果")
homer.long$status <- ifelse(homer.long$n_tss == 0, "empty_group", ifelse(homer.long$n_tss < cfg$min.group.n, "insufficient_n", "tested"))
homer.long$positive_enrichment <- !is.na(homer.long$log2_enrichment) & homer.long$log2_enrichment > 0
homer.long$enriched_q <- homer.long$status == "tested" & homer.long$positive_enrichment & !is.na(homer.long$neglog10_q) & homer.long$neglog10_q >= -log10(cfg$q.cutoff)
fimo.grid <- merge(group.info, fimo.models, by = NULL)
fi <- fimo[fimo$group_id %in% group.info$group_id, ]
if (any(fi$n_tss != group.info$n_tss[match(fi$group_id, group.info$group_id)])) stop("原 FIMO 表与 manifest 分母不一致")
fimo.long <- merge(fimo.grid, fimo[c("group_id", "motif_id", "n_hit", "percent_hit")], by = c("group_id", "motif_id"), all.x = TRUE, sort = FALSE)
if (any(fimo.long$n_tss > 0 & (is.na(fimo.long$n_hit) | is.na(fimo.long$percent_hit)))) stop("非空组缺少完整 FIMO 命中结果")
if (any(fimo.long$n_hit < 0 | fimo.long$n_hit > fimo.long$n_tss, na.rm = TRUE)) stop("FIMO 命中数超出分母")
valid.freq <- fimo.long$n_tss > 0
if (any(abs(fimo.long$percent_hit[valid.freq] - 100 * fimo.long$n_hit[valid.freq] / fimo.long$n_tss[valid.freq]) > 1e-7)) stop("FIMO 比例与命中数不符")
fimo.long$percent_hit[!valid.freq] <- NA_real_
fimo.long$status <- ifelse(valid.freq, "observed", "empty_group")

balanced.rows <- function(candidate, database) {
  picked <- list()
  for (ipeak in cfg$peak.list) {
    a <- candidate[candidate$peak_type == ipeak, , drop = FALSE]
    a <- a[order(a$group_id, a$priority, -a$rank.score, a$motif_id), , drop = FALSE]
    queues <- split(a, a$group_id)
    chosen.id <- chosen.label <- character()
    repeat {
      changed <- FALSE
      for (g in sort(names(queues))) {
        z <- queues[[g]]
        z <- z[!z$motif_id %in% chosen.id & !z$motif_label %in% chosen.label, , drop = FALSE]
        if (nrow(z) && length(chosen.id) < cfg$rows.per.type) {
          chosen.id <- c(chosen.id, z$motif_id[1]); chosen.label <- c(chosen.label, z$motif_label[1])
          picked[[length(picked) + 1L]] <- data.frame(database = database, motif_id = z$motif_id[1],
            row.label = z$motif_label[1], selection_reason = paste(ipeak, g, z$reason[1], sep = "; "))
          changed <- TRUE
        }
      }
      if (!changed || length(chosen.id) >= cfg$rows.per.type) break
    }
  }
  if (!length(picked)) stop("没有合格的 ", database, " 自动候选；可提供 motif_selection.tsv 或调整展示门槛")
  ans <- do.call(rbind, picked)
  reasons <- tapply(ans$selection_reason, ans$motif_id, function(x) paste(unique(x), collapse = " | "))
  ans <- ans[!duplicated(ans$motif_id), , drop = FALSE]
  ans$selection_reason <- unname(reasons[ans$motif_id])
  duplicate.label <- duplicated(ans$row.label) | duplicated(ans$row.label, fromLast = TRUE)
  ans$row.label[duplicate.label] <- paste0(ans$row.label[duplicate.label], " [", which(duplicate.label), "]")
  ans$row.order <- seq_len(nrow(ans))
  ans
}
homer.candidates <- rbind(
  homer.anchor[homer.anchor$strand_group %in% c("plus", "minus"), names(homer), drop = FALSE],
  homer[homer$strand_group %in% c("plus", "minus") & homer$g4_group != "G4any", , drop = FALSE])
homer.candidates <- homer.candidates[homer.candidates$cell %in% cfg$cell.list & homer.candidates$n_tss >= cfg$min.group.n &
  !is.na(homer.candidates$log2_enrichment) & homer.candidates$log2_enrichment > 0 &
  homer.candidates$target_motif_count >= cfg$min.target.hits, , drop = FALSE]
homer.candidates$priority <- ifelse(homer.candidates$neglog10_q >= -log10(cfg$q.cutoff), 0L, 1L)
homer.candidates$rank.score <- homer.candidates$log2_enrichment
homer.candidates$reason <- ifelse(homer.candidates$priority == 0, "positive enrichment; BH q below cutoff", "positive effect candidate; BH q not below cutoff")

jaspar.candidates <- list()
for (ipeak in cfg$peak.list) {
  positive.direction <- if (ipeak == "bidirectional") 1 else -1
  d <- diff.anchor[diff.anchor$cell %in% cfg$cell.list & diff.anchor$strand_group %in% c("plus", "minus") &
    diff.anchor$status == "ok" & !is.na(diff.anchor$log2_odds_ratio) & positive.direction * diff.anchor$log2_odds_ratio > 0, , drop = FALSE]
  d$peak_type <- rep(ipeak, nrow(d))
  d$group_id <- paste(d$cell, d$strand_group, ipeak, sep = "_")
  q.for.selection <- suppressWarnings(as.numeric(d$q_value))
  d$priority <- ifelse(!is.na(q.for.selection) & q.for.selection < cfg$q.cutoff, 0L, 1L)
  d$rank.score <- positive.direction * d$log2_odds_ratio
  d$reason <- ifelse(d$priority == 0, "direct 1TSS preference; within-contrast BH q below cutoff", "direct 1TSS effect candidate; within-contrast BH q not below cutoff")
  jaspar.candidates[[ipeak]] <- d
}
selection <- if (!file.exists(cfg$motif.list.file)) {
  rbind(balanced.rows(homer.candidates, "HOMER"), balanced.rows(do.call(rbind, jaspar.candidates), "JASPAR"))
} else {
  data.frame(database = character(), motif_id = character(), row.label = character(),
             selection_reason = character(), row.order = integer())
}

if (file.exists(cfg$motif.list.file)) {
  manual <- read.tab(cfg$motif.list.file)
  need.cols(manual, c("database", "motif_id", "row.order"), "motif_selection.tsv")
  unique.key(manual, c("database", "motif_id"), "manual selection")
  if (!all(c("HOMER", "JASPAR") %in% manual$database) || any(!manual$database %in% c("HOMER", "JASPAR"))) stop("自选行请分别提供 HOMER 和 JASPAR，不可混用 ID")
  manual$row.label <- NA_character_
  for (db in c("HOMER", "JASPAR")) {
    model <- if (db == "HOMER") homer.models else fimo.models
    ii <- which(manual$database == db); k <- match(manual$motif_id[ii], model$motif_id)
    if (anyNA(k)) stop("自选 motif 不在对应数据库：", db)
    manual$row.label[ii] <- make.unique(model$motif_label[k], sep = " model ")
    if (anyNA(manual$row.order[ii]) || anyDuplicated(manual$row.order[ii])) stop("每个数据库的 row.order 必须唯一且非空")
  }
  manual$selection_reason <- "user selected fixed motif model"
  selection <- manual[, names(selection)]
}

pattern.list <- list()
for (icell in cfg$cell.list) for (iview in c("strandG4", "G4any")) {
  ids <- group.layout$group_id[group.layout$cell == icell & group.layout$view == iview]
  for (imotif in homer.models$motif_id) {
    z <- homer.long[homer.long$group_id %in% ids & homer.long$motif_id == imotif, , drop = FALSE]
    bid.yes <- any(z$enriched_q[z$peak_type == "bidirectional"])
    uni.yes <- any(z$enriched_q[z$peak_type == "unidirectional"])
    pattern <- if (bid.yes && uni.yes) "Shared enrichment evidence" else if (bid.yes) "Enrichment observed in bidirectional only" else if (uni.yes) "Enrichment observed in unidirectional only" else "No positive enrichment detected in tested groups"
    pattern.list[[length(pattern.list) + 1L]] <- data.frame(cell = icell, view = iview, motif_id = imotif,
      motif_label = z$motif_label[1], evidence_pattern = pattern,
      n_groups = nrow(z), n_tested = sum(z$status == "tested"), n_untested = sum(z$status != "tested"),
      n_enriched = sum(z$enriched_q), fully_tested = all(z$status == "tested"),
      observed_in_one_group = sum(z$enriched_q) == 1L,
      enriched_group_ids = paste(z$group_id[z$enriched_q], collapse = ";"),
      untested_group_ids = paste(z$group_id[z$status != "tested"], collapse = ";"),
      interpretation = "Descriptive enrichment pattern; does not establish differential or TF-specific binding")
  }
}
patterns <- do.call(rbind, pattern.list)

table.dir <- file.path(summary.dir, "1tables")
dir.create(table.dir, recursive = TRUE, showWarnings = FALSE)
write.tab(group.layout, "merged_enhancer_TSS_strandG4_column_layout.tsv")
write.tab(homer.long, "merged_enhancer_TSS_strandG4_HOMER_all_motifs.tsv")
write.tab(fimo.long, "merged_enhancer_TSS_strandG4_JASPAR_all_motifs.tsv")
write.tab(selection, "merged_enhancer_TSS_motif_display_selection.tsv")
write.tab(patterns, "merged_enhancer_TSS_HOMER_shared_restricted_evidence.tsv")
write.tab(diff.anchor, "merged_enhancer_TSS_JASPAR_bidirectional_vs_unidirectional_existing_models.tsv")
write.tab(diff.g4, "merged_enhancer_TSS_JASPAR_G4_existing_models.tsv")
write.tab(data.frame(input = names(input.paths), path = unname(input.paths), md5 = unname(tools::md5sum(input.paths))), "input_manifest.tsv")
saveRDS(list(group.layout = group.layout, homer.long = homer.long, fimo.long = fimo.long, selection = selection,
             config = cfg, created = as.character(Sys.time())), file.path(table.dir, "summary_objects.rds"))
capture.output(sessionInfo(), file = file.path(table.dir, "R_sessionInfo.txt"))
message("汇总完成；未重新计算 motif 扫描、富集检验或多重校正。输出：", table.dir)
