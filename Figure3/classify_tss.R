script.file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
code.dir <- dirname(normalizePath(script.file, mustWork = TRUE))
source(file.path(dirname(code.dir), "dataprocess", "paths.R"))

TSS.dir <- g4.input("1data/2eRNA", "1HEPG2/HEPG2_csRNAseq_PINTs_merged_peaks_named.bed")
enhancer.dir <- g4.input("2analysis/1state_eRNA/2state_category/3enhancer_state", "HEPG2_states_Activeenhancer_overlap_csRNAseq_PINTs_merged_peaks.bed")
output.dir <- g4.out("2analysis/1state_eRNA/3TSS_comparison/1TSScategory")

cell.folders <- c(HEPG2 = "1HEPG2", K562 = "2K562", HEK293T = "3HEK293T")
enhancer.list <- c("Genicenhancer", "Activeenhancer", "Weakenhancer")
category.list <- c("merged_enhancer", enhancer.list)
peak.list <- c("bidirectional", "unidirectional")
output.folders <- c(merged = "1merged", bidirectional = "2bidirectional",
                    unidirectional = "3unidirectinal")
strand.suffix <- c(all = "", plus = "_plus", minus = "_minus")
write.simple.bed <- FALSE  # TRUE 时另存 BED4 *_simple.bed（不含 score/strand）。

TSS.columns <- c("chr", "start", "end", "peak.name", "score", "strand")
overlap.columns <- c("enhancer.chr", "enhancer.start", "enhancer.end", "enhancer.name",
                     "peak.chr", "peak.start", "peak.end", "peak.name")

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
      stop("BED 列数不符合预期（", length(column.names), " 列）：", input.file)
    }
    names(bed) <- column.names
  }
  if (anyNA(bed) || any(as.matrix(bed) == "")) stop("BED 有空字段：", input.file)
  for (icol in coordinate.columns) {
    bed[[icol]] <- suppressWarnings(as.numeric(bed[[icol]]))
    if (any(!is.finite(bed[[icol]]) | bed[[icol]] < 0 |
            bed[[icol]] != floor(bed[[icol]]))) {
      stop("BED 坐标须为非负整数：", input.file)
    }
  }
  n.raw <- nrow(bed)
  bed <- unique(bed)  # 完整行去重，不能仅按 peak.name 去重。
  list(data = bed, audit = data.frame(input.file = input.file, n.raw.rows = n.raw,
       n.unique.rows = nrow(bed), n.duplicate.rows.removed = n.raw - nrow(bed)))
}

bed.key <- function(bed) {
  bed$start <- sprintf("%.0f", bed$start)
  bed$end <- sprintf("%.0f", bed$end)
  do.call(paste, c(bed[TSS.columns], sep = "\t"))
}

sort.TSS <- function(bed) {
  bed[order(bed$chr, bed$start, bed$end, bed$strand, bed$peak.name,
            method = "radix"), , drop = FALSE]
}

write.TSS <- function(bed, output.file) {
  bed$start <- sprintf("%.0f", bed$start)
  bed$end <- sprintf("%.0f", bed$end)
  write.table(bed, output.file, sep = "\t", quote = FALSE, row.names = FALSE,
               col.names = FALSE, append = FALSE)
}

TSS.data <- list()
overlap.data <- list()
input.audit <- list()

for (icell in names(cell.folders)) {
  cell.TSS <- list()
  for (ipeak in peak.list) {
    strand.TSS <- list()
    for (istrand in names(strand.suffix)) {
      input.file <- file.path(TSS.dir, cell.folders[[icell]],
        paste0(icell, "_csRNAseq_PINTs_", ipeak, "_peaks_TSS",
               strand.suffix[[istrand]], ".bed"))
      input <- read.bed(input.file, TSS.columns, c("start", "end"))
      bed <- input$data
      if (any(bed$end - bed$start != 1) || any(!bed$strand %in% c("+", "-"))) {
        stop("TSS 必须为 1 bp 且 strand 为 +/-：", input.file)
      }
      if (istrand != "all" &&
          any(bed$strand != c(plus = "+", minus = "-")[[istrand]])) {
        stop("分链文件中含另一条链的 TSS：", input.file)
      }
      strand.TSS[[istrand]] <- bed
      input.audit[[length(input.audit) + 1L]] <- cbind(
        data.frame(cell = icell, input.kind = "TSS", category = ipeak,
                    strand = istrand), input$audit)
    }
    split.TSS <- rbind(strand.TSS$plus, strand.TSS$minus)
    if (!setequal(bed.key(strand.TSS$all), bed.key(split.TSS))) {
      stop(icell, " / ", ipeak, "：TSS.bed 与 plus/minus 文件的并集不一致。")
    }
    bed <- strand.TSS$all
    if (anyDuplicated(bed[c("peak.name", "strand")])) {
      stop(icell, " / ", ipeak, "：同一 peak/strand 对应多个 TSS 记录。")
    }
    expected.number <- if (ipeak == "bidirectional") 2L else 1L
    if (any(table(bed$peak.name) != expected.number)) {
      stop(icell, " / ", ipeak, "：每个 peak 的 TSS 数量不符合预期。")
    }
    bed$peak.type <- rep(ipeak, nrow(bed))
    cell.TSS[[ipeak]] <- bed
  }
  if (length(intersect(cell.TSS$bidirectional$peak.name,
                        cell.TSS$unidirectional$peak.name)) > 0L) {
    stop(icell, "：双向与单向 peak 使用了相同 ID，请先核对命名。")
  }
  TSS.data[[icell]] <- rbind(cell.TSS$bidirectional, cell.TSS$unidirectional)

  cell.overlap <- list()
  for (ienhancer in enhancer.list) {
    input.file <- file.path(enhancer.dir, paste0(icell, "_states_", ienhancer,
      "_overlap_csRNAseq_PINTs_merged_peaks.bed"))
    input <- read.bed(input.file, overlap.columns,
                       c("enhancer.start", "enhancer.end", "peak.start", "peak.end"))
    bed <- input$data
    bed$overlap.bp <- pmin(bed$enhancer.end, bed$peak.end) -
                        pmax(bed$enhancer.start, bed$peak.start)
    if (any(bed$enhancer.chr != bed$peak.chr | bed$overlap.bp <= 0)) {
      stop("交集记录必须同染色体且 overlap > 0 bp：", input.file)
    }
    bed$enhancer.category <- rep(ienhancer, nrow(bed))
    cell.overlap[[ienhancer]] <- bed
    input.audit[[length(input.audit) + 1L]] <- cbind(
      data.frame(cell = icell, input.kind = "enhancer_peak_overlap",
                  category = ienhancer, strand = "all"), input$audit)
  }
  cell.overlap <- do.call(rbind, cell.overlap)
  missing.peaks <- setdiff(cell.overlap$peak.name, TSS.data[[icell]]$peak.name)
  if (length(missing.peaks) > 0L) {
    stop(icell, "：enhancer overlap 中的 peak 在 TSS 中不存在：",
          paste(head(missing.peaks, 10), collapse = ", "))
  }
  parent.peaks <- unique(cell.overlap[c("peak.chr", "peak.start", "peak.end", "peak.name")])
  if (anyDuplicated(parent.peaks$peak.name)) {
    stop(icell, "：同一个 peak ID 在交集文件中对应多个区域。")
  }
  selected.TSS <- TSS.data[[icell]][TSS.data[[icell]]$peak.name %in%
                                    parent.peaks$peak.name, , drop = FALSE]
  parent.index <- match(selected.TSS$peak.name, parent.peaks$peak.name)
  if (any(selected.TSS$chr != parent.peaks$peak.chr[parent.index] |
          selected.TSS$start < parent.peaks$peak.start[parent.index] |
          selected.TSS$end > parent.peaks$peak.end[parent.index])) {
    stop(icell, "：所选 TSS 不在对应 parent peak 内，请检查坐标版本。")
  }
  cell.overlap$peak.type <- TSS.data[[icell]]$peak.type[
    match(cell.overlap$peak.name, TSS.data[[icell]]$peak.name)]
  overlap.data[[icell]] <- cell.overlap
}
input.audit <- do.call(rbind, input.audit)

dir.create(output.dir, recursive = TRUE, showWarnings = FALSE)
for (ifolder in output.folders) {
  dir.create(file.path(output.dir, ifolder), recursive = TRUE, showWarnings = FALSE)
}
TSS.summary <- list()

for (icell in names(cell.folders)) {
  cell.overlap <- overlap.data[[icell]]
  cell.TSS <- TSS.data[[icell]]
  TSS.membership <- list()
  for (icategory in category.list) {
    if (icategory == "merged_enhancer") {
      selected.peaks <- unique(cell.overlap$peak.name)
    } else {
      selected.peaks <- unique(cell.overlap$peak.name[
        cell.overlap$enhancer.category == icategory])
    }
    category.TSS <- sort.TSS(cell.TSS[cell.TSS$peak.name %in% selected.peaks, , drop = FALSE])
    TSS.membership[[icategory]] <- cbind(
      data.frame(cell = rep(icell, nrow(category.TSS)),
                  enhancer.category = rep(icategory, nrow(category.TSS))), category.TSS)

    for (ipeak in names(output.folders)) {
      type.TSS <- category.TSS
      if (ipeak != "merged") {
        type.TSS <- type.TSS[type.TSS$peak.type == ipeak, , drop = FALSE]
      }
      for (istrand in names(strand.suffix)) {
        output.TSS <- type.TSS[TSS.columns]
        if (istrand != "all") {
          output.TSS <- output.TSS[output.TSS$strand ==
            c(plus = "+", minus = "-")[[istrand]], , drop = FALSE]
        }
        output.file <- file.path(output.dir, output.folders[[ipeak]], paste0(
          icell, "_states_", icategory, "_overlap_csRNAseq_PINTs_", ipeak,
          "_peaks_TSS", strand.suffix[[istrand]], ".bed"))
        write.TSS(output.TSS, output.file)
        simple.file <- ""
        if (write.simple.bed) {
          simple.file <- sub("\\.bed$", "_simple.bed", output.file)
          write.TSS(output.TSS[1:4], simple.file)
        }
        TSS.summary[[length(TSS.summary) + 1L]] <- data.frame(
          cell = icell, enhancer.category = icategory, peak.type = ipeak, strand = istrand,
          n.selected.peaks = length(unique(type.TSS$peak.name)),
          n.peaks.with.output.TSS = length(unique(output.TSS$peak.name)),
          n.TSS.records = nrow(output.TSS),
          n.unique.stranded.sites = nrow(unique(output.TSS[c("chr", "start", "end", "strand")])),
          n.unique.unstranded.sites = nrow(unique(output.TSS[c("chr", "start", "end")])),
          output.file = output.file, simple.file = simple.file)
      }
    }
  }
  TSS.membership <- do.call(rbind, TSS.membership)
  write.csv(TSS.membership, file.path(output.dir, paste0(icell,
              "_enhancer_TSS_membership.csv")), row.names = FALSE, na = "")
  write.csv(cell.overlap, file.path(output.dir, paste0(icell,
              "_enhancer_peak_overlap.csv")), row.names = FALSE, na = "")
  message(icell, "：完成四种 enhancer 类别、三种 peak 类型、三种分链方式。")
}
TSS.summary <- do.call(rbind, TSS.summary)
write.csv(TSS.summary, file.path(output.dir, "TSS_category_summary.csv"), row.names = FALSE)
write.csv(input.audit, file.path(output.dir, "TSS_input_audit.csv"), row.names = FALSE)
message("完成。BED6 文件数：", nrow(TSS.summary), "；输出位置：", output.dir)
