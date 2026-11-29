source(file.path(code.dir, "strand_config.R"))
h.dir <- file.path(output.dir, "3enhancer_level")
h.columns <- c("enhancer.chr", "enhancer.start", "enhancer.end", "enhancer.name")
h.peak.classes <- c("bidirectional_only", "unidirectional_only", "both_peak_types")
h.statuses <- c(status.list, "no_TSS")
h.audit <- h.cells <- h.flows <- h.counts <- list()

h.key <- function(x) do.call(paste, c(x[h.columns], sep = ":"))
h.read.bed <- function(path, columns) {
  if (!file.exists(path)) stop("输入缺失：", path)
  if (file.info(path)$size == 0) {
    x <- as.data.frame(setNames(rep(list(character()), length(columns)), columns))
  } else {
    x <- read.delim(path, header = FALSE, sep = "\t", quote = "", comment.char = "",
                    colClasses = "character", na.strings = character(), check.names = FALSE)
    if (ncol(x) != length(columns)) stop("BED 列数不匹配：", path)
    names(x) <- columns
  }
  if (anyNA(x) || any(as.matrix(x) == "")) stop("BED 存在空字段：", path)
  for (prefix in c("enhancer", if (length(columns) == 8) "peak")) {
    for (field in paste0(prefix, c(".start", ".end"))) {
      x[[field]] <- suppressWarnings(as.numeric(x[[field]]))
      if (any(!is.finite(x[[field]]) | x[[field]] < 0 | x[[field]] != floor(x[[field]]))) {
        stop("BED 坐标无效：", path)
      }
    }
    if (any(x[[paste0(prefix, ".end")]] <= x[[paste0(prefix, ".start")]])) stop("BED 区间长度无效：", path)
  }
  h.audit[[length(h.audit) + 1L]] <<- data.frame(file = path, n.raw = nrow(x), n.unique = nrow(unique(x)))
  unique(x)
}
h.read.csv <- function(path, required) {
  if (!file.exists(path)) stop("请先运行 01_extract_strand_G4.R；缺少：", path)
  x <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(required %in% names(x))) stop("表格缺少必要列：", path)
  x
}
h.count <- function(values, levels) as.integer(table(factor(values, levels = levels)))
h.summary <- function(cell, category, stage, strand, values, levels) {
  n <- h.count(values, levels)
  stopifnot(sum(n) == length(values))
  data.frame(cell = cell, category = category, stage = stage, TSS.strand = strand,
    status = levels, n.enhancers = n, total.enhancers = length(values),
    fraction = if (length(values)) n / length(values) else NA_real_)
}

for (icell in cell.list) {
  enhancer.parts <- link.parts <- list()
  for (icat in enhancer.list) {
    prefix <- paste0(icell, "_states_", icat)
    all <- h.read.bed(file.path(state.named.dir, paste0(prefix, "_named.bed")), h.columns)
    on <- h.read.bed(file.path(enhancer.dir, paste0(prefix, "_overlap_csRNAseq_PINTs_merged_peaks.bed")),
                     c(h.columns, "peak.chr", "peak.start", "peak.end", "peak.name"))
    off <- h.read.bed(file.path(enhancer.dir, paste0(prefix, "_Notoverlap_csRNAseq_PINTs_merged_peaks.bed")), h.columns)
    if (anyDuplicated(all$enhancer.name) || length(intersect(h.key(on), h.key(off))) ||
        !setequal(h.key(all), union(h.key(on), h.key(off)))) {
      stop(icell, " / ", icat, "：overlap / Notoverlap 未构成完整 enhancer 的互斥划分。")
    }
    if (any(on$enhancer.chr != on$peak.chr |
            pmin(on$enhancer.end, on$peak.end) <= pmax(on$enhancer.start, on$peak.start))) {
      stop(icell, " / ", icat, "：enhancer 与 peak 未实际相交。")
    }
    all$enhancer.id <- h.key(all)
    all$enhancer.state <- rep(icat, nrow(all))
    all$transcription <- ifelse(all$enhancer.id %in% h.key(on), "transcribed", "non_transcribed")
    on$enhancer.id <- h.key(on)
    on$enhancer.state <- rep(icat, nrow(on))
    enhancer.parts[[icat]] <- all
    link.parts[[icat]] <- on
  }
  enh <- do.call(rbind, enhancer.parts)
  links <- do.call(rbind, link.parts)
  rownames(enh) <- rownames(links) <- NULL
  if (anyDuplicated(enh$enhancer.id) || anyDuplicated(enh$enhancer.name)) {
    stop(icell, "：三类 enhancer 存在重复身份，请检查上游 state 定义。")
  }

  pp <- tt <- list()
  for (itype in peak.list) {
    stem <- paste0(icell, "_states_merged_enhancer_overlap_csRNAseq_PINTs_", itype, "_peaks")
    dir <- file.path(output.dir, peak.folders[[itype]], "4tables")
    p <- h.read.csv(file.path(dir, paste0(stem, "_strandG4_peak_groups.csv")),
                    c("cell", "category", "peak.type", "G4.replicates", "chr", "start", "end", "peak.name"))
    t <- h.read.csv(file.path(dir, paste0(stem, "_strandG4_TSS_groups.csv")),
                    c("cell", "category", "peak.type", "G4.replicates", "chr", "start", "end", "peak.name", "strand", "G4.status", "n.G4.plus", "n.G4.minus"))
    for (x in list(p, t)) if (any(x$cell != icell | x$category != "merged_enhancer" |
      x$peak.type != itype | x$G4.replicates != G4.replicates[[icell]])) stop("01 输出表的细胞、类别或来源不一致。")
    p <- p[c("chr", "start", "end", "peak.name", "peak.type")]
    names(p)[1:3] <- c("peak.chr", "peak.start", "peak.end")
    t <- t[c("chr", "start", "end", "peak.name", "strand", "G4.status", "n.G4.plus", "n.G4.minus")]
    names(t)[1:3] <- c("TSS.chr", "TSS.start", "TSS.end")
    if (anyDuplicated(p$peak.name) || anyDuplicated(t[c("peak.name", "strand")]) ||
        !setequal(p$peak.name, t$peak.name) || any(!t$strand %in% c("+", "-")) ||
        any(!t$G4.status %in% status.list)) stop("01 输出表的 peak/TSS 身份或状态异常。")
    nt <- tabulate(match(t$peak.name, p$peak.name), nbins = nrow(p))
    if (any(nt != if (itype == "bidirectional") 2L else 1L)) stop("01 输出表的每 peak TSS 数量异常。")
    if (any(!is.finite(t$n.G4.plus) | !is.finite(t$n.G4.minus) | t$n.G4.plus < 0 | t$n.G4.minus < 0)) stop("G4 命中数量无效。")
    expected <- ifelse(t$n.G4.plus > 0 & t$n.G4.minus > 0, "G4both",
      ifelse(t$n.G4.plus > 0, "G4plus_only", ifelse(t$n.G4.minus > 0, "G4minus_only", "G4none")))
    if (any(t$G4.status != expected)) stop("01 输出表 G4 状态与命中数矛盾。")
    pp[[itype]] <- p
    tt[[itype]] <- t
  }
  parents <- do.call(rbind, pp)
  TSS <- do.call(rbind, tt)
  if (anyDuplicated(parents$peak.name) || !setequal(links$peak.name, parents$peak.name)) {
    stop(icell, "：enhancer 与 01 merged peak 集合不一致；请重跑 01。")
  }
  j <- match(links$peak.name, parents$peak.name)
  if (any(links$peak.chr != parents$peak.chr[j] | links$peak.start != parents$peak.start[j] |
          links$peak.end != parents$peak.end[j])) stop("parent peak 坐标与 01 分类表不一致。")
  links$peak.type <- parents$peak.type[j]
  links <- unique(links)
  if (anyDuplicated(links[c("enhancer.id", "peak.name")])) stop("enhancer / peak 关系存在坐标冲突。")
  n.enh <- nrow(enh)
  for (itype in peak.list) enh[[paste0("n.", itype, ".peaks")]] <- tabulate(
    match(links$enhancer.id[links$peak.type == itype], enh$enhancer.id), nbins = n.enh)
  enh$n.peaks <- enh$n.bidirectional.peaks + enh$n.unidirectional.peaks
  enh$peak.class <- ifelse(enh$n.bidirectional.peaks > 0 & enh$n.unidirectional.peaks > 0, "both_peak_types",
    ifelse(enh$n.bidirectional.peaks > 0, "bidirectional_only",
      ifelse(enh$n.unidirectional.peaks > 0, "unidirectional_only", "not_applicable")))
  stopifnot(identical(enh$transcription == "transcribed", enh$n.peaks > 0))
  relations <- merge(links, TSS, by = "peak.name", sort = FALSE)
  if (anyDuplicated(relations[c("enhancer.id", "peak.name", "strand")])) stop("重复 enhancer/TSS 连接。")
  for (istrand in names(strand.sign)) {
    sub <- relations[relations$strand == strand.sign[[istrand]], , drop = FALSE]
    index <- match(sub$enhancer.id, enh$enhancer.id)
    n.tss <- tabulate(index, nbins = n.enh)
    n.plus <- tabulate(index[sub$n.G4.plus > 0], nbins = n.enh)
    n.minus <- tabulate(index[sub$n.G4.minus > 0], nbins = n.enh)
    state <- ifelse(n.plus > 0 & n.minus > 0, "G4both", ifelse(n.plus > 0, "G4plus_only",
      ifelse(n.minus > 0, "G4minus_only", "G4none")))
    state[n.tss == 0] <- "no_TSS"
    state[enh$transcription == "non_transcribed"] <- "not_applicable"
    enh[[paste0(istrand, ".n.TSS")]] <- n.tss
    enh[[paste0(istrand, ".n.TSS.G4plus")]] <- n.plus
    enh[[paste0(istrand, ".n.TSS.G4minus")]] <- n.minus
    enh[[paste0(istrand, ".n.TSS.G4both")]] <- tabulate(index[sub$G4.status == "G4both"], nbins = n.enh)
    enh[[paste0(istrand, ".G4.status")]] <- state
    stopifnot(sum(n.tss) == nrow(sub))
  }
  h.cells[[icell]] <- list(enhancers = enh, links = links, relations = relations)
}

for (folder in c("1tables", "2figures", "3supporting_figures", "4enhancer_bed")) {
  dir.create(file.path(h.dir, folder), recursive = TRUE, showWarnings = FALSE)
}
for (icell in cell.list) {
  src <- h.cells[[icell]]
  for (icat in category.list) {
    enh <- src$enhancers
    if (icat != "merged_enhancer") enh <- enh[enh$enhancer.state == icat, , drop = FALSE]
    links <- src$links[src$links$enhancer.id %in% enh$enhancer.id, , drop = FALSE]
    relations <- src$relations[src$relations$enhancer.id %in% enh$enhancer.id, , drop = FALSE]
    stem <- paste0(icell, "_states_", icat)
    for (item in c("enh", "links", "relations")) {
      x <- get(item)
      x <- cbind(cell = rep(icell, nrow(x)), category = rep(icat, nrow(x)), x)
      suffix <- c(enh = "_strandG4_enhancer_groups.csv", links = "_PINTs_peak_links.csv", relations = "_PINTs_TSS_strandG4_links.csv")
      write.csv(x, file.path(h.dir, "1tables", paste0(stem, suffix[[item]])), row.names = FALSE, na = "")
    }
    on <- enh[enh$transcription == "transcribed", , drop = FALSE]
    for (group in c("transcribed", "non_transcribed", h.peak.classes)) {
      selected <- if (group %in% c("transcribed", "non_transcribed")) enh$transcription == group else enh$peak.class == group
      bed <- enh[selected, h.columns, drop = FALSE]
      bed <- bed[order(bed$enhancer.chr, bed$enhancer.start, bed$enhancer.end), , drop = FALSE]
      for (field in c("enhancer.start", "enhancer.end")) bed[[field]] <- sprintf("%.0f", bed[[field]])
      write.table(bed, file.path(h.dir, "4enhancer_bed", paste0(stem, "_", group, ".bed")), sep = "\t",
                  quote = FALSE, row.names = FALSE, col.names = FALSE, append = FALSE)
    }
    h.counts[[length(h.counts) + 1L]] <- h.summary(icell, icat, "transcription", "all", enh$transcription,
      c("transcribed", "non_transcribed"))
    h.counts[[length(h.counts) + 1L]] <- h.summary(icell, icat, "peak_class", "all", on$peak.class, h.peak.classes)
    for (istrand in names(strand.sign)) {
      h.counts[[length(h.counts) + 1L]] <- h.summary(icell, icat, "strand_G4", istrand,
        on[[paste0(istrand, ".G4.status")]], h.statuses)
      flow <- data.frame(enhancer.state = enh$enhancer.state, transcription = enh$transcription,
        peak.class = enh$peak.class, G4.status = enh[[paste0(istrand, ".G4.status")]], stringsAsFactors = FALSE)
      if (nrow(flow)) {
        flow$n.enhancers <- 1L
        flow <- aggregate(n.enhancers ~ enhancer.state + transcription + peak.class + G4.status, flow, sum)
      } else flow$n.enhancers <- integer()
      stopifnot(sum(flow$n.enhancers) == nrow(enh),
        sum(flow$n.enhancers[flow$transcription == "transcribed"]) == nrow(on))
      h.flows[[length(h.flows) + 1L]] <- cbind(cell = rep(icell, nrow(flow)),
        category = rep(icat, nrow(flow)), TSS.strand = rep(istrand, nrow(flow)), flow)
    }
    message(icell, " / ", icat, ": ", nrow(on), " transcribed / ", nrow(enh), " total enhancers.")
  }
}
write.csv(do.call(rbind, h.counts), file.path(h.dir, "1tables", "enhancer_hierarchy_counts.csv"), row.names = FALSE, na = "")
write.csv(do.call(rbind, h.flows), file.path(h.dir, "1tables", "enhancer_hierarchy_flows.csv"), row.names = FALSE, na = "")
write.csv(do.call(rbind, h.audit), file.path(h.dir, "1tables", "enhancer_hierarchy_input_audit.csv"), row.names = FALSE)
