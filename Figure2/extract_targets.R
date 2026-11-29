if (!exists("output.root")) stop("请先 source 00_config.R")
library(GenomicRanges)

read_bed <- function(path, columns) {
  if (!file.exists(path)) stop("缺少输入：", path)
  if (file.info(path)$size == 0) {
    x <- as.data.frame(matrix(character(), 0, length(columns)))
  } else {
    x <- read.delim(path, header = FALSE, sep = "\t", quote = "", comment.char = "#",
                    colClasses = "character", stringsAsFactors = FALSE, fill = FALSE)
  }
  if (ncol(x) != length(columns) || anyNA(x)) stop("BED 列数或缺失值异常：", path)
  names(x) <- columns
  for (nm in intersect(c("start", "end", "start2", "end2"), names(x))) x[[nm]] <- as.numeric(x[[nm]])
  for (suffix in if ("start2" %in% names(x)) c("", "2") else "") {
    st <- x[[paste0("start", suffix)]]; en <- x[[paste0("end", suffix)]]
    chr <- x[[paste0("chr", suffix)]]
    if (any(!nzchar(chr) | chr == ".") || any(!is.finite(st) | !is.finite(en) |
        st < 0 | st >= en | st != floor(st) | en != floor(en))) stop("BED 坐标异常：", path)
  }
  unique(x)
}
bed_key <- function(chr, start, end, sep = "_") {
  paste(chr, sprintf("%.0f", start), sprintf("%.0f", end), sep = sep)
}
to_gr <- function(x) GRanges(x$chr, IRanges::IRanges(start = x$start + 1, end = x$end))
read_enhancer <- function(path, overlap = FALSE) {
  cols <- c("chr", "start", "end", "enhancer.name")
  if (overlap) cols <- c(cols, "chr2", "start2", "end2", "peak.name")
  x <- read_bed(path, cols)
  if (overlap && any(x$chr != x$chr2 | pmin(x$end, x$end2) <= pmax(x$start, x$start2))) {
    stop("交集行没有正长度重叠：", path)
  }
  x <- unique(x[, 1:4])
  x$enhancer.id <- bed_key(x$chr, x$start, x$end, sep = ":")
  if (any(!nzchar(x$enhancer.name) | x$enhancer.name == ".") ||
      anyDuplicated(x$enhancer.id) || anyDuplicated(x$enhancer.name)) stop("enhancer 名称/坐标不唯一：", path)
  x
}
empty_prediction <- function() data.frame(
  enhancer.id = character(), gene.id = character(), gene.symbol = character(),
  method = character(), loop.id = character(), enhancer.anchor = character(),
  target.anchor = character(), promoter.anchor.distance.to.TSS = numeric(),
  enhancer.midpoint.distance.to.TSS = numeric(), stringsAsFactors = FALSE)

read_anchor_annotation <- function(path, anchors) {
  a <- read.delim(path, check.names = FALSE, colClasses = "character", stringsAsFactors = FALSE)
  needed <- c("seqnames", "start", "end", "V4", "annotation", "geneId", "SYMBOL", "distanceToTSS")
  if (!all(needed %in% names(a))) stop("anchor 注释字段不完整：", path)
  if ("transcriptId" %in% names(a)) stop("需要 2v2 gene-level 注释，不能混用 transcript-level：", path)
  expected.key <- bed_key(anchors$chr, anchors$start, anchors$end)
  if (!setequal(a$V4, expected.key)) stop("anchor 注释与 loops 不匹配：", path)
  idx <- match(a$V4, expected.key)
  if (anyNA(a[, c("seqnames", "start", "end", "V4")]) ||
      any(a$seqnames != anchors$chr[idx] | as.numeric(a$start) != anchors$start[idx] + 1 |
            as.numeric(a$end) != anchors$end[idx])) stop("anchor 坐标/基因组输入版本不一致：", path)
  a
}
hic_predictions <- function(enh, loops, annotation1, annotation2) {
  ans <- empty_prediction()
  enh.gr <- to_gr(enh)
  for (side in 1:2) {
    anchor <- if (side == 1) loops[, c("chr", "start", "end")] else
      setNames(loops[, c("chr2", "start2", "end2")], c("chr", "start", "end"))
    opposite <- if (side == 1) annotation2 else annotation1
    keep <- !is.na(opposite$annotation) & grepl("Promoter", opposite$annotation) &
      !is.na(opposite$SYMBOL) & nzchar(opposite$SYMBOL) & opposite$SYMBOL != "NA" &
      !is.na(opposite$geneId) & nzchar(opposite$geneId)
    opposite <- opposite[keep, ]
    h <- findOverlaps(enh.gr, to_gr(anchor), ignore.strand = TRUE, minoverlap = 1)
    if (!length(h) || !nrow(opposite)) next
    ei <- S4Vectors::queryHits(h); li <- S4Vectors::subjectHits(h)
    opposite.key <- if (side == 1) bed_key(loops$chr2, loops$start2, loops$end2) else
      bed_key(loops$chr, loops$start, loops$end)
    pair <- data.frame(enhancer.id = enh$enhancer.id[ei], loop.id = loops$loop.id[li],
                        enhancer.anchor = paste0("anchor", side), target.anchor = opposite.key[li])
    genes <- data.frame(target.anchor = opposite$V4, gene.id = opposite$geneId,
                         gene.symbol = opposite$SYMBOL,
                         promoter.anchor.distance.to.TSS = as.numeric(opposite$distanceToTSS))
    pair <- merge(pair, genes, by = "target.anchor", sort = FALSE)
    pair$method <- rep("HiC_opposite_promoter", nrow(pair))
    pair$enhancer.midpoint.distance.to.TSS <- rep(NA_real_, nrow(pair))
    ans <- rbind(ans, pair[, names(ans)])
  }
  unique(ans)
}
nearest_predictions <- function(enh, genes, max.distance = Inf) {
  ans <- empty_prediction()
  for (ichr in intersect(unique(enh$chr), unique(genes$chr))) {
    q <- enh[enh$chr == ichr, ]; g <- genes[genes$chr == ichr, ]
    tss <- sort(unique(g$tss0))
    mid <- (q$start + q$end - 1) / 2
    k <- findInterval(mid, tss)
    left <- tss[pmax(1L, k)]; right <- tss[pmin(length(tss), k + 1L)]
    d <- pmin(abs(mid - left), abs(mid - right))
    candidates <- unique(rbind(
      data.frame(enhancer.id = q$enhancer.id, tss0 = left, distance.to.TSS = abs(mid - left)),
      data.frame(enhancer.id = q$enhancer.id, tss0 = right, distance.to.TSS = abs(mid - right))))
    candidates <- candidates[candidates$distance.to.TSS == d[match(candidates$enhancer.id, q$enhancer.id)] &
                               candidates$distance.to.TSS <= max.distance, ]
    p <- merge(candidates, g[, c("tss0", "gene.id", "gene.symbol")], by = "tss0", sort = FALSE)
    if (!nrow(p)) next
    p$method <- rep("nearest_active_TSS", nrow(p)); p$loop.id <- rep(NA_character_, nrow(p))
    p$enhancer.anchor <- rep(NA_character_, nrow(p))
    p$target.anchor <- paste0(ichr, ":TSS0:", sprintf("%.0f", p$tss0))
    p$enhancer.midpoint.distance.to.TSS <- p$distance.to.TSS
    p$promoter.anchor.distance.to.TSS <- rep(NA_real_, nrow(p))
    ans <- rbind(ans, p[, names(ans)])
  }
  unique(ans)
}

all.membership <- list()
for (icell in cell.list) {
  out <- cell_output(icell)
  dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)
  tables <- file.path(out, "tables")
  enhancer <- data.frame(); reference <- list(); positive <- list(); negative <- list()
  for (cat in category.list[category.list != "merged_enhancer"]) {
    prefix <- paste0(icell, "_states_", cat)
    ref <- read_enhancer(file.path(reference.dir, paste0(prefix, "_named.bed")))
    pos <- read_enhancer(file.path(enhancer.dir, paste0(prefix, "_overlap_csRNAseq_PINTs_merged_peaks.bed")), TRUE)
    neg <- read_enhancer(file.path(enhancer.dir, paste0(prefix, "_Notoverlap_csRNAseq_PINTs_merged_peaks.bed")))
    reference[[cat]] <- ref; positive[[cat]] <- pos; negative[[cat]] <- neg
  }
  reference$merged_enhancer <- unique(do.call(rbind, reference))
  prefix <- paste0(icell, "_states_merged_enhancer")
  positive$merged_enhancer <- read_enhancer(file.path(enhancer.dir, paste0(prefix, "_overlap_csRNAseq_PINTs_merged_peaks.bed")))
  negative$merged_enhancer <- read_enhancer(file.path(enhancer.dir, paste0(prefix, "_Notoverlap_csRNAseq_PINTs_merged_peaks.bed")))
  for (cat in category.list) {
    ref <- reference[[cat]]; pos <- positive[[cat]]; neg <- negative[[cat]]
    combined <- rbind(pos, neg)
    if (!nrow(ref) || anyDuplicated(ref$enhancer.id) ||
        length(intersect(pos$enhancer.id, neg$enhancer.id)) ||
        !setequal(combined$enhancer.id, ref$enhancer.id) ||
        any(combined$enhancer.name != ref$enhancer.name[match(combined$enhancer.id, ref$enhancer.id)])) {
      stop("enhancer 分母/名称或有无交叠分区异常：", icell, " / ", cat)
    }
    if (cat == "merged_enhancer" &&
        (!setequal(pos$enhancer.id, unlist(lapply(positive[setdiff(names(positive), cat)], `[[`, "enhancer.id"))) ||
         !setequal(neg$enhancer.id, unlist(lapply(negative[setdiff(names(negative), cat)], `[[`, "enhancer.id"))))) {
      stop("merged enhancer 与三个类别的分组并集不一致：", icell)
    }
    ref$csRNA.status <- ifelse(ref$enhancer.id %in% pos$enhancer.id, group.levels[1], group.levels[2])
    enhancer <- rbind(enhancer, data.frame(cell = icell, category = cat, ref))
  }
  master <- enhancer[enhancer$category == "merged_enhancer", ]

  use.hic <- icell %in% names(loop.files) || (icell == "HEK293T" && hek.method == "HiC")
  if (use.hic) {
    if (icell == "HEK293T") {
      if (!hek.loop.build %in% c("hg38", "GRCh38") || !nzchar(hek.loop.source) || !file.exists(hek.loop.file)) {
        stop("HEK293T Hi-C 需先确认文件、hg38/GRCh38 及可追溯来源。")
      }
      loop.path <- hek.loop.file
    } else loop.path <- loop.files[[icell]]
    loops <- read_bed(loop.path, c("chr", "start", "end", "chr2", "start2", "end2"))
    loops$loop.id <- paste(bed_key(loops$chr, loops$start, loops$end, sep = ":"),
                           bed_key(loops$chr2, loops$start2, loops$end2, sep = ":"), sep = ":")
    anchors1 <- loops[, c("chr", "start", "end")]
    anchors2 <- setNames(loops[, c("chr2", "start2", "end2")], c("chr", "start", "end"))
    if (icell != "HEK293T") {
      a1 <- read_anchor_annotation(file.path(loop.annotation.dir, paste0(icell, "_loops_pair1_named.bed_annotation.txt")), anchors1)
      a2 <- read_anchor_annotation(file.path(loop.annotation.dir, paste0(icell, "_loops_pair2_named.bed_annotation.txt")), anchors2)
    } else {
      library(ChIPseeker)
      library(TxDb.Hsapiens.UCSC.hg38.knownGene)
      library(org.Hs.eg.db)
      annotate_anchor <- function(a) {
        a <- unique(a); gr <- to_gr(a)
        S4Vectors::mcols(gr)$V4 <- bed_key(a$chr, a$start, a$end)
        as.data.frame(ChIPseeker::annotatePeak(gr, tssRegion = promoter.window, level = "gene",
                       TxDb = TxDb.Hsapiens.UCSC.hg38.knownGene, annoDb = "org.Hs.eg.db", verbose = FALSE))
      }
      a1 <- annotate_anchor(anchors1); a2 <- annotate_anchor(anchors2)
    }
    prediction <- hic_predictions(master, loops, a1, a2)
    write.csv(loops, file.path(tables, "HiC_loops_used.csv"), row.names = FALSE)
    write.csv(unique(rbind(a1, a2)), file.path(tables, "HiC_anchor_annotation_used.csv"), row.names = FALSE)
    method <- "HiC_opposite_promoter"
  } else {
    if (icell != "HEK293T" || hek.method != "nearest_active_TSS") stop("未知 target 方法：", icell)
    library(ChIPseeker)
    library(TxDb.Hsapiens.UCSC.hg38.knownGene)
    library(org.Hs.eg.db)
    active <- lapply(c("1_ActiveTSS", "2_FlankingTSSupstream", "3_FlankingTSSdownstream"), function(st) {
      read_bed(file.path(category.root, "1state", paste0(icell, "_states_", st, ".bed")),
                 c("chr", "start", "end", "code", "state"))
    })
    active <- unique(do.call(rbind, active))
    if (!nrow(active)) stop("没有活跃 promoter states：", icell)
    a <- as.data.frame(ChIPseeker::annotatePeak(to_gr(active), tssRegion = promoter.window,
             level = "gene", TxDb = TxDb.Hsapiens.UCSC.hg38.knownGene, annoDb = "org.Hs.eg.db", verbose = FALSE))
    write.csv(a, file.path(tables, "active_state_gene_annotation.csv"), row.names = FALSE)
    a <- a[!is.na(a$annotation) & grepl("Promoter", a$annotation) & !is.na(a$SYMBOL) &
             nzchar(a$SYMBOL) & !is.na(a$geneId) & a$geneStrand %in% c(1, 2), ]
    tx.genes <- suppressMessages(GenomicFeatures::genes(TxDb.Hsapiens.UCSC.hg38.knownGene))
    gene.index <- match(as.character(a$geneId), names(tx.genes))
    if (anyNA(gene.index)) stop("活跃 promoter 的 geneId 无法匹配当前 TxDb：", icell)
    active.genes <- tx.genes[gene.index]
    genes <- unique(data.frame(chr = as.character(seqnames(active.genes)),
                      tss0 = ifelse(as.character(strand(active.genes)) == "+",
                                    start(active.genes), end(active.genes)) - 1,
                      gene.id = as.character(a$geneId), gene.symbol = a$SYMBOL))
    if (!nrow(genes) || anyNA(genes)) stop("活跃 TSS 候选为空或坐标不完整：", icell)
    write.csv(genes, file.path(tables, "active_TSS_candidates.csv"), row.names = FALSE)
    prediction <- nearest_predictions(master, genes, nearest.max.distance)
    method <- "nearest_active_TSS"
  }

  links <- merge(enhancer, prediction, by = "enhancer.id", sort = FALSE)
  links <- unique(links)
  write.csv(links, file.path(tables, "enhancer_target_links.csv"), row.names = FALSE)
  pair.columns <- c("cell", "category", "enhancer.id", "enhancer.name", "chr", "start", "end",
                    "csRNA.status", "gene.id", "gene.symbol", "method")
  write.csv(unique(links[, pair.columns]), file.path(tables, "enhancer_target_pairs.csv"), row.names = FALSE)
  counts <- table(unique(prediction[, c("enhancer.id", "gene.symbol")])$enhancer.id)
  enhancer$n.targets <- as.integer(counts[match(enhancer$enhancer.id, names(counts))])
  enhancer$n.targets[is.na(enhancer$n.targets)] <- 0L
  enhancer$method <- method
  enhancer$target.status <- ifelse(enhancer$n.targets > 0, "Linked", "No candidate target")
  write.csv(enhancer, file.path(tables, "enhancer_target_summary.csv"), row.names = FALSE)
  membership <- data.frame(cell = character(), category = character(), gene.symbol = character(),
                             gene.ids = character(), group = character(), n.enhancers.with = integer(),
                             n.enhancers.without = integer(), method = character())
  for (cat in category.list) {
    z <- links[links$category == cat, ]
    if (!nrow(z)) next
    by.gene <- split(z, z$gene.symbol)
    rows <- lapply(by.gene, function(zg) {
      nw <- length(unique(zg$enhancer.id[zg$csRNA.status == group.levels[1]]))
      nn <- length(unique(zg$enhancer.id[zg$csRNA.status == group.levels[2]]))
      grp <- if (nw > 0 && nn > 0) "Shared" else if (nw > 0) group.levels[1] else group.levels[2]
      data.frame(cell = icell, category = cat, gene.symbol = zg$gene.symbol[1],
                 gene.ids = paste(sort(unique(zg$gene.id)), collapse = ";"), group = grp,
                 n.enhancers.with = nw, n.enhancers.without = nn, method = method)
    })
    membership <- rbind(membership, do.call(rbind, rows))
  }
  write.csv(membership, file.path(tables, "target_gene_membership.csv"), row.names = FALSE)
  write.csv(membership[membership$group == "Shared", ], file.path(tables, "shared_target_genes.csv"), row.names = FALSE)
  write.csv(membership[membership$group %in% group.levels, ], file.path(tables, "exclusive_target_genes.csv"), row.names = FALSE)
  for (cat in category.list) write.csv(membership[membership$category == cat, ],
                             file.path(tables, paste0(cat, "_target_genes.csv")), row.names = FALSE)
  all.membership[[icell]] <- membership
  writeLines(c(paste("Cell:", icell), paste("Method:", method), "Genome: hg38 / GRCh38",
                 "Promoter annotation: ChIPseeker gene-level, TSS -2500/+2500 bp, UCSC knownGene",
                 "Gene groups: exclusive With, exclusive Without; Shared retained separately",
                 paste("TPM zeros retained:", keep.zero.tpm)), file.path(out, "analysis_settings.txt"))
  message(icell, ": target CSV 已生成；", nrow(prediction), " 条关联证据。")
}

if (setequal(cell.list, names(cell.folders))) {
  combined <- do.call(rbind, all.membership)
  if (nrow(combined)) {
    key <- paste(combined$category, combined$gene.symbol, sep = "|")
    detected.cells <- tapply(combined$cell, key, function(x) paste(sort(unique(x)), collapse = ";"))
    n.cells <- tapply(combined$cell, key, function(x) length(unique(x)))
    combined$predicted.in.cells <- unname(detected.cells[key])
    combined$n.cells.predicted <- unname(n.cells[key])
    combined$cell.specific.prediction <- combined$n.cells.predicted == 1L
  } else {
    combined$predicted.in.cells <- character(); combined$n.cells.predicted <- integer()
    combined$cell.specific.prediction <- logical()
  }
  write.csv(combined, file.path(output.root, "predicted_targets_across_cells.csv"), row.names = FALSE)
  write.csv(combined[combined$cell.specific.prediction, ],
              file.path(output.root, "cell_specific_predicted_targets.csv"), row.names = FALSE)
}
