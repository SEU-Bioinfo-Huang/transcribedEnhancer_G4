source(file.path(code.dir, "strand_config.R"))
peak.columns <- c("chr", "start", "end", "peak.name")
TSS.columns <- c(peak.columns, "score", "strand")
G4.columns <- c("G4.chr", "G4.start", "G4.end", "G4.name", "G4.score", "G4.strand",
                "G4.signal", "G4.pvalue", "G4.qvalue", "G4.summit")
enhancer.columns <- c("enhancer.chr", "enhancer.start", "enhancer.end", "enhancer.name",
                      "chr", "start", "end", "peak.name")
input.audit <- list()
bed.manifest <- list()

read.bed <- function(input.file, columns, coordinates) {
  if (!file.exists(input.file)) stop("输入文件不存在：", input.file)
  if (file.info(input.file)$size == 0) {
    bed <- as.data.frame(setNames(rep(list(character()), length(columns)), columns))
  } else {
    bed <- read.delim(input.file, header = FALSE, sep = "\t", quote = "", comment.char = "",
      colClasses = "character", fill = FALSE, na.strings = character(), check.names = FALSE)
    if (ncol(bed) != length(columns)) stop("BED 列数不符合预期：", input.file)
    names(bed) <- columns
  }
  if (anyNA(bed) || any(as.matrix(bed) == "")) stop("BED 含空字段：", input.file)
  for (icol in coordinates) {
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
G4.status <- function(plus.hit, minus.hit) {
  ifelse(plus.hit & minus.hit, "G4both", ifelse(plus.hit, "G4plus_only",
    ifelse(minus.hit, "G4minus_only", "G4none")))
}
write.bed <- function(bed, output.file) {
  bed <- bed[order(bed$chr, bed$start, bed$end, bed$peak.name, method = "radix"), , drop = FALSE]
  for (icol in intersect(c("start", "end", "G4.start", "G4.end"), names(bed))) {
    bed[[icol]] <- sprintf("%.0f", bed[[icol]])
  }
  write.table(bed, output.file, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = FALSE, append = FALSE)
  bed.manifest[[length(bed.manifest) + 1L]] <<- data.frame(
    file = output.file, n.rows = nrow(bed), n.columns = ncol(bed))
}
count.states <- function(values, levels) as.integer(table(factor(values, levels = levels)))

source.data <- list()
enhancer.data <- list()
for (icell in cell.list) {
  enhancer.rows <- list()
  for (icat in enhancer.list) {
    input <- read.bed(file.path(enhancer.dir, paste0(icell, "_states_", icat,
      "_overlap_csRNAseq_PINTs_merged_peaks.bed")), enhancer.columns,
      c("enhancer.start", "enhancer.end", "start", "end"))
    bed <- input$data
    if (any(bed$chr != bed$enhancer.chr |
            pmin(bed$end, bed$enhancer.end) <= pmax(bed$start, bed$enhancer.start))) {
      stop(icell, " / ", icat, "：enhancer-peak 交集坐标不成立。")
    }
    bed$category <- rep(icat, nrow(bed))
    enhancer.rows[[icat]] <- bed
    input.audit[[length(input.audit) + 1L]] <- cbind(cell = icell,
      role = "enhancer_overlap", input$audit)
  }
  enhancer.data[[icell]] <- do.call(rbind, enhancer.rows)
  all.parents <- list()
  for (itype in peak.list) {
    prefix <- paste0(icell, "_csRNAseq_PINTs_", itype, "_peaks")
    input <- read.bed(file.path(peak.dir, cell.folders[[icell]], paste0(prefix, "_named.bed")),
      peak.columns, c("start", "end"))
    peaks <- input$data
    input.audit[[length(input.audit) + 1L]] <- cbind(cell = icell, role = "parent_peak", input$audit)
    if (any(peaks$end <= peaks$start) || anyDuplicated(peaks$peak.name)) {
      stop(icell, " / ", itype, "：parent peak 区间或 ID 不唯一。")
    }
    all.parents[[itype]] <- peaks
    TSS.files <- list()
    for (istrand in c("all", "plus", "minus")) {
      suffix <- if (istrand == "all") "" else paste0("_", istrand)
      input <- read.bed(file.path(peak.dir, cell.folders[[icell]], paste0(prefix, "_TSS", suffix, ".bed")),
        TSS.columns, c("start", "end"))
      TSS.files[[istrand]] <- input$data
      input.audit[[length(input.audit) + 1L]] <- cbind(cell = icell, role = "TSS", input$audit)
      if (any(input$data$end - input$data$start != 1) || any(!input$data$strand %in% strand.sign)) {
        stop(icell, " / ", itype, "：TSS 必须为 1 bp 且 strand 为 +/-。")
      }
      if (istrand != "all" && any(input$data$strand != strand.sign[[istrand]])) {
        stop(icell, " / ", itype, "：TSS 分链文件链向错误。")
      }
    }
    TSS <- TSS.files$all
    if (!setequal(TSS.key(TSS), TSS.key(rbind(TSS.files$plus, TSS.files$minus))) ||
        anyDuplicated(TSS.key(TSS)) || anyDuplicated(TSS[c("peak.name", "strand")])) {
      stop(icell, " / ", itype, "：完整/分链 TSS 不一致，或同一 peak/strand 有冲突记录。")
    }
    if (!setequal(peaks$peak.name, TSS$peak.name)) stop(icell, " / ", itype, "：parent peak 与 TSS 的 ID 集合不一致。")
    parent.index <- match(TSS$peak.name, peaks$peak.name)
    if (any(TSS$chr != peaks$chr[parent.index] | TSS$start < peaks$start[parent.index] |
            TSS$end > peaks$end[parent.index])) stop(icell, "：TSS 不在原始 parent peak 内。")
    peaks$n.TSS <- tabulate(parent.index, nbins = nrow(peaks))
    if (any(peaks$n.TSS != if (itype == "bidirectional") 2L else 1L)) {
      stop(icell, " / ", itype, "：每个 peak 的 TSS 数量不符合预期。")
    }

    overlap.rows <- list()
    for (itss in names(strand.sign)) {
      for (ig4 in names(strand.sign)) {
        input <- read.bed(file.path(overlap.dir, paste0(prefix, "_TSS_", itss,
          "_overlap_ssG4seq_", G4.replicates[[icell]], "_", ig4, "_peaks.bed")),
          c(TSS.columns, G4.columns), c("start", "end", "G4.start", "G4.end"))
        bed <- input$data
        input.audit[[length(input.audit) + 1L]] <- cbind(cell = icell, role = "TSS_G4_overlap", input$audit)
        if (any(bed$strand != strand.sign[[itss]]) || any(!TSS.key(bed) %in% TSS.key(TSS))) {
          stop(icell, " / ", itype, "：交集的 TSS 身份或链向与完整 TSS 不匹配。")
        }
        if (any(bed$chr != bed$G4.chr |
                pmin(bed$end, bed$G4.end) <= pmax(bed$start, bed$G4.start))) {
          stop(icell, " / ", itype, "：TSS-G4 记录没有实际交叠。")
        }
        if (any(!bed$G4.strand %in% c(".", strand.sign[[ig4]])) ||
            (check.G4.name && any(!grepl(paste0("ssG4seq_", G4.replicates[[icell]], "_R1", ig4, "_"),
                                      bed$G4.name, fixed = TRUE)))) {
          stop(icell, "：G4 文件名、G4 峰名或 strand 字段相互矛盾，请检查 plus/minus 输入。")
        }
        bed$TSS.strand.label <- rep(itss, nrow(bed))
        bed$G4.strand.label <- rep(ig4, nrow(bed))
        overlap.rows[[paste(itss, ig4, sep = "_")]] <- bed
      }
    }
    overlap <- do.call(rbind, overlap.rows)
    for (ig4 in names(strand.sign)) {
      hit <- overlap[overlap$G4.strand.label == ig4, , drop = FALSE]
      pairs <- unique(data.frame(TSS.index = match(TSS.key(hit), TSS.key(TSS)),
        hit[c("G4.chr", "G4.start", "G4.end", "G4.name")]))
      TSS[[paste0("n.G4.", ig4)]] <- tabulate(pairs$TSS.index, nbins = nrow(TSS))
    }
    TSS$G4.status <- G4.status(TSS$n.G4.plus > 0, TSS$n.G4.minus > 0)
    TSS$same.strand.hit <- ifelse(TSS$strand == "+", TSS$n.G4.plus > 0, TSS$n.G4.minus > 0)
    TSS$opposite.strand.hit <- ifelse(TSS$strand == "+", TSS$n.G4.minus > 0, TSS$n.G4.plus > 0)
    TSS$relative.status <- ifelse(TSS$same.strand.hit & TSS$opposite.strand.hit, "both",
      ifelse(TSS$same.strand.hit, "same_only", ifelse(TSS$opposite.strand.hit, "opposite_only", "none")))
    plus.TSS <- TSS[TSS$strand == "+", , drop = FALSE]
    minus.TSS <- TSS[TSS$strand == "-", , drop = FALSE]
    peaks$plus.TSS.G4.status <- plus.TSS$G4.status[match(peaks$peak.name, plus.TSS$peak.name)]
    peaks$minus.TSS.G4.status <- minus.TSS$G4.status[match(peaks$peak.name, minus.TSS$peak.name)]
    peaks$TSS.strand <- if (itype == "bidirectional") rep("both", nrow(peaks)) else
      ifelse(is.na(peaks$plus.TSS.G4.status), "minus", "plus")
    peaks$n.TSS.G4plus <- tabulate(parent.index[TSS$n.G4.plus > 0], nbins = nrow(peaks))
    peaks$n.TSS.G4minus <- tabulate(parent.index[TSS$n.G4.minus > 0], nbins = nrow(peaks))
    peaks$n.TSS.anyG4 <- tabulate(parent.index[TSS$G4.status != "G4none"], nbins = nrow(peaks))
    peaks$any.TSS.G4.status <- G4.status(peaks$n.TSS.G4plus > 0, peaks$n.TSS.G4minus > 0)
    source.data[[paste(icell, itype, sep = "_")]] <- list(peaks = peaks, TSS = TSS, overlap = overlap)
  }
  all.parents <- do.call(rbind, all.parents)
  if (anyDuplicated(all.parents$peak.name)) stop(icell, "：双向、单向 peak ID 有冲突。")
  evidence <- enhancer.data[[icell]]
  i <- match(evidence$peak.name, all.parents$peak.name)
  if (anyNA(i)) stop(icell, "：enhancer 交集存在原始 PINTS 中没有的 peak ID。")
  if (any(evidence$chr != all.parents$chr[i] | evidence$start != all.parents$start[i] |
          evidence$end != all.parents$end[i])) stop(icell, "：enhancer 交集中的 parent peak 坐标不匹配。")
}

denominators <- list()
peak.summary <- list()
TSS.absolute <- list()
TSS.relative <- list()
peak.flows <- list()
dir.create(file.path(output.dir, "summary"), recursive = TRUE, showWarnings = FALSE)
for (icell in cell.list) {
  write.csv(enhancer.data[[icell]], file.path(output.dir, "summary",
    paste0(icell, "_enhancer_peak_membership.csv")), row.names = FALSE)
  for (itype in peak.list) {
    src <- source.data[[paste(icell, itype, sep = "_")]]
    type.dir <- file.path(output.dir, peak.folders[[itype]])
    for (folder in c("1peak_level", "2TSS_level", "3overlap", "4tables", "5figures")) {
      dir.create(file.path(type.dir, folder), recursive = TRUE, showWarnings = FALSE)
    }
    for (icat in category.list) {
      evidence <- enhancer.data[[icell]]
      ids <- if (icat == "merged_enhancer") unique(evidence$peak.name) else
        unique(evidence$peak.name[evidence$category == icat])
      peaks <- src$peaks[src$peaks$peak.name %in% ids, , drop = FALSE]
      TSS <- src$TSS[src$TSS$peak.name %in% ids, , drop = FALSE]
      overlap <- src$overlap[src$overlap$peak.name %in% ids, , drop = FALSE]
      meta <- data.frame(cell = icell, category = icat, peak.type = itype,
                         G4.replicates = G4.replicates[[icell]])
      stem <- paste0(icell, "_states_", icat, "_overlap_csRNAseq_PINTs_", itype, "_peaks")
      write.bed(peaks[peak.columns], file.path(type.dir, "1peak_level", paste0(stem, "_named.bed")))
      write.bed(TSS[TSS.columns], file.path(type.dir, "2TSS_level", paste0(stem, "_TSS.bed")))
      write.csv(cbind(meta[rep(1L, nrow(peaks)), ], peaks), file.path(type.dir, "4tables",
        paste0(stem, "_strandG4_peak_groups.csv")), row.names = FALSE, na = "")
      write.csv(cbind(meta[rep(1L, nrow(TSS)), ], TSS), file.path(type.dir, "4tables",
        paste0(stem, "_strandG4_TSS_groups.csv")), row.names = FALSE, na = "")
      denominators[[length(denominators) + 1L]] <- cbind(meta, n.peaks = nrow(peaks), n.TSS = nrow(TSS),
        n.plus.TSS = sum(TSS$strand == "+"), n.minus.TSS = sum(TSS$strand == "-"),
        n.overlap.rows = nrow(overlap), n.peaks.anyG4 = sum(peaks$n.TSS.anyG4 > 0))
      peak.summary[[length(peak.summary) + 1L]] <- cbind(meta, data.frame(G4.status = status.list,
        n.peaks = count.states(peaks$any.TSS.G4.status, status.list), total.peaks = nrow(peaks)))

      for (itss in names(strand.sign)) {
        strand.TSS <- TSS[TSS$strand == strand.sign[[itss]], , drop = FALSE]
        write.bed(strand.TSS[TSS.columns], file.path(type.dir, "2TSS_level", paste0(stem, "_TSS_", itss, ".bed")))
        for (ig4 in names(strand.sign)) {
          hit <- overlap[overlap$TSS.strand.label == itss & overlap$G4.strand.label == ig4, , drop = FALSE]
          write.bed(hit[c(TSS.columns, G4.columns)], file.path(type.dir, "3overlap", paste0(stem,
            "_TSS_", itss, "_overlap_ssG4seq_", G4.replicates[[icell]], "_", ig4, "_peaks.bed")))
        }
        for (kind in c("absolute", "relative")) {
          levels <- if (kind == "absolute") status.list else relative.list
          values <- if (kind == "absolute") strand.TSS$G4.status else strand.TSS$relative.status
          n <- count.states(values, levels)
          one <- cbind(meta, data.frame(TSS.strand = itss, status = levels, n.TSS = n,
            total.TSS = nrow(strand.TSS), fraction = if (nrow(strand.TSS)) n / nrow(strand.TSS) else NA_real_))
          one$percent <- 100 * one$fraction
          if (kind == "absolute") {
            names(one)[names(one) == "status"] <- "G4.status"
            TSS.absolute[[length(TSS.absolute) + 1L]] <- one
          } else {
            names(one)[names(one) == "status"] <- "relative.status"
            TSS.relative[[length(TSS.relative) + 1L]] <- one
          }
        }
        if (write.group.beds) for (istatus in status.list) {
          write.bed(strand.TSS[strand.TSS$G4.status == istatus, TSS.columns],
            file.path(type.dir, "2TSS_level", paste0(stem, "_TSS_", itss, "_", istatus, ".bed")))
        }
      }
      if (write.group.beds) for (istatus in status.list) {
        write.bed(peaks[peaks$any.TSS.G4.status == istatus, peak.columns],
          file.path(type.dir, "1peak_level", paste0(stem, "_anyTSS_", istatus, "_parent_peaks.bed")))
      }
      axis1 <- if (itype == "bidirectional") peaks$plus.TSS.G4.status else peaks$TSS.strand
      axis2 <- if (itype == "bidirectional") peaks$minus.TSS.G4.status else peaks$any.TSS.G4.status
      flows <- expand.grid(axis1 = if (itype == "bidirectional") status.list else names(strand.sign),
        axis2 = status.list, stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
      flows$n.peaks <- tabulate(match(paste(axis1, axis2), paste(flows$axis1, flows$axis2)), nbins = nrow(flows))
      flows$total.peaks <- nrow(peaks)
      flows$fraction <- if (nrow(peaks)) flows$n.peaks / nrow(peaks) else NA_real_
      stopifnot(sum(flows$n.peaks) == nrow(peaks),
        nrow(TSS) == nrow(peaks) * if (itype == "bidirectional") 2L else 1L)
      peak.flows[[length(peak.flows) + 1L]] <- cbind(meta, flows)
      message(icell, " / ", itype, " / ", icat, "：", nrow(peaks), " peaks；", nrow(TSS), " TSS。")
    }
  }
}

summary.tables <- list(strand_G4_denominators = denominators,
  strand_G4_peak_anyTSS_summary = peak.summary, strand_G4_TSS_absolute_summary = TSS.absolute,
  strand_G4_TSS_relative_summary = TSS.relative, strand_G4_peak_flows = peak.flows,
  strand_G4_input_audit = input.audit)
for (iname in names(summary.tables)) {
  write.csv(do.call(rbind, summary.tables[[iname]]),
    file.path(output.dir, "summary", paste0(iname, ".csv")), row.names = FALSE, na = "")
}
write.csv(do.call(rbind, bed.manifest), file.path(output.dir, "summary", "strand_G4_BED_manifest.csv"), row.names = FALSE)
