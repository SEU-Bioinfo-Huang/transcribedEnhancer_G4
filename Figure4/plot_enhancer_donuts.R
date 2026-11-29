source(file.path(code.dir, "strand_config.R"))

if (supporting.draw.plots) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("缺少 ggplot2，请先运行 install.packages('ggplot2')。")
  }
  suppressPackageStartupMessages(library(ggplot2))
  if (!length(supporting.formats) || any(!supporting.formats %in% c("donut", "pie"))) {
    stop("supporting.formats 只能包含 'donut'、'pie'，或二者。")
  }
  if (!length(supporting.categories) || any(!supporting.categories %in% category.list)) {
    stop("supporting.categories 必须来自 category.list。")
  }

  supporting.counts <- read.csv(file.path(output.dir, "3enhancer_level", "1tables",
                                          "enhancer_hierarchy_counts.csv"),
                                stringsAsFactors = FALSE, check.names = FALSE)
  supporting.columns <- c("cell", "category", "stage", "TSS.strand", "status",
                           "n.enhancers", "total.enhancers", "fraction")
  if (!all(supporting.columns %in% names(supporting.counts))) {
    stop("enhancer_hierarchy_counts.csv 缺少绘图所需列，请先运行 03。")
  }
  supporting.stage.levels <- list(
    transcription = c("transcribed", "non_transcribed"),
    peak_class = c("bidirectional_only", "unidirectional_only", "both_peak_types"),
    strand_G4 = c("G4plus_only", "G4minus_only", "G4both", "G4none", "no_TSS"))
  if (!length(supporting.stages) || any(!supporting.stages %in% names(supporting.stage.levels))) {
    stop("supporting.stages 只能包含 peak_class、strand_G4、transcription。")
  }
  supporting.labels <- c(
    transcribed = "Transcribed", non_transcribed = "Non-transcribed",
    bidirectional_only = "Bidirectional only", unidirectional_only = "Unidirectional only",
    both_peak_types = "Both peak types", G4plus_only = "G4 + only",
    G4minus_only = "G4 - only", G4both = "G4 + and G4 -", G4none = "No G4 overlap")
  supporting.colors <- list(transcription = hierarchy.transcription.colors,
                            peak_class = hierarchy.peak.colors,
                            strand_G4 = hierarchy.G4.colors)
  for (istage in names(supporting.stage.levels)) {
    if (!all(supporting.stage.levels[[istage]] %in% names(supporting.colors[[istage]]))) {
      stop("辅助图颜色缺少类别：", istage)
    }
  }

  supporting.spread <- function(y, gap = 0.34, lower = -1.02, upper = 1.02) {
    if (!length(y)) return(numeric())
    iorder <- order(y)
    yy <- pmin(pmax(y[iorder], lower), upper)
    if (length(yy) > 1L) {
      for (ii in seq.int(2L, length(yy))) yy[ii] <- max(yy[ii], yy[ii - 1L] + gap)
      if (tail(yy, 1L) > upper) {
        yy[length(yy)] <- upper
        for (ii in seq.int(length(yy) - 1L, 1L)) yy[ii] <- min(yy[ii], yy[ii + 1L] - gap)
      }
    }
    answer <- numeric(length(y))
    answer[iorder] <- yy
    answer
  }
  supporting.percent <- function(x) {
    if (x > 0 && x < 0.001) return("<0.1%")
    sprintf("%.1f%%", 100 * x)
  }
  supporting.theme <- theme_void(base_size = 10, base_family = font.family) +
    theme(plot.title = element_text(size = 12, face = "bold", hjust = 0.5,
                                    colour = "#252525", margin = margin(b = 5)),
          plot.subtitle = element_text(size = 9.5, hjust = 0.5, lineheight = 1.15,
                                       colour = "#454545", margin = margin(b = 10)),
          plot.caption = element_text(size = 8, hjust = 0.5, lineheight = 1.15,
                                      colour = "#555555", margin = margin(t = 8)),
          plot.margin = margin(12, 14, 12, 14), legend.position = "none")

  supporting.draw <- function(dat, labels, colors, title.text, subtitle.text,
                              caption.text, style) {
    total <- unique(dat$total.enhancers)
    inner <- if (style == "donut") 0.59 else 0
    p <- ggplot() + coord_equal(xlim = c(-2.65, 2.65), ylim = c(-1.22, 1.22),
                                expand = FALSE, clip = "off") +
      supporting.theme + labs(title = title.text, subtitle = subtitle.text,
                               caption = caption.text)
    if (total == 0) {
      return(p + annotate("text", x = 0, y = 0, label = "No enhancers in this set",
                           family = font.family, colour = "#555555", size = 3.5))
    }
    dat <- dat[dat$n.enhancers > 0, ]
    dat$fraction <- dat$n.enhancers / total
    dat$end <- cumsum(dat$fraction)
    dat$start <- dat$end - dat$fraction
    dat$mid <- 2 * pi * (dat$start + dat$end) / 2
    polygons <- lapply(seq_len(nrow(dat)), function(ii) {
      theta <- seq(2 * pi * dat$start[ii], 2 * pi * dat$end[ii],
                   length.out = max(8L, ceiling(dat$fraction[ii] * 720)))
      if (inner == 0) {
        xx <- c(0, sin(theta), 0)
        yy <- c(0, cos(theta), 0)
      } else {
        xx <- c(sin(theta), inner * sin(rev(theta)))
        yy <- c(cos(theta), inner * cos(rev(theta)))
      }
      data.frame(x = xx, y = yy, status = dat$status[ii], stringsAsFactors = FALSE)
    })
    polygons <- do.call(rbind, polygons)
    p <- p + geom_polygon(data = polygons, aes(x = x, y = y, group = status, fill = status),
                           colour = "white", linewidth = 0.32) +
      scale_fill_manual(values = colors, drop = FALSE)

    dat$side <- ifelse(sin(dat$mid) >= 0, 1, -1)
    dat$anchor.x <- sin(dat$mid) * 1.015
    dat$anchor.y <- cos(dat$mid) * 1.015
    dat$bend.x <- sin(dat$mid) * 1.11
    dat$bend.y <- cos(dat$mid) * 1.11
    dat$text.y <- dat$bend.y
    for (iside in c(-1, 1)) {
      index <- which(dat$side == iside)
      dat$text.y[index] <- supporting.spread(dat$text.y[index])
    }
    dat$outer.x <- dat$side * 1.14
    dat$line.end.x <- dat$side * 1.28
    dat$text.x <- dat$side * 1.35
    dat$label <- paste0(unname(labels[dat$status]), "\n",
                        format(dat$n.enhancers, big.mark = ",", trim = TRUE), " (",
                        vapply(dat$fraction, supporting.percent, character(1)), ")")
    p <- p +
      geom_segment(data = dat, aes(x = anchor.x, y = anchor.y, xend = bend.x, yend = bend.y),
                   linewidth = 0.3, colour = "#777777") +
      geom_segment(data = dat, aes(x = bend.x, y = bend.y, xend = outer.x, yend = bend.y),
                   linewidth = 0.3, colour = "#777777") +
      geom_segment(data = dat, aes(x = outer.x, y = bend.y, xend = line.end.x, yend = text.y),
                   linewidth = 0.3, colour = "#777777") +
      geom_segment(data = dat, aes(x = line.end.x, y = text.y,
                                   xend = text.x - side * 0.055, yend = text.y),
                   linewidth = 0.3, colour = "#777777") +
      geom_text(data = dat, aes(x = text.x, y = text.y, label = label,
                                hjust = ifelse(side == 1, 0, 1)),
                family = font.family, lineheight = 1.12, size = 3.1, colour = "#252525")
    if (style == "donut") {
      p <- p + annotate("text", x = 0, y = 0,
                         label = paste0("n = ", format(total, big.mark = ",", trim = TRUE),
                                        "\nenhancers"),
                         family = font.family, lineheight = 1.18, size = 3.4, colour = "#333333")
    }
    p
  }

  supporting.figure.dir <- file.path(output.dir, "3enhancer_level", "3supporting_figures")
  dir.create(supporting.figure.dir, recursive = TRUE, showWarnings = FALSE)
  for (icell in cell.list) {
    for (icat in unique(supporting.categories)) {
      for (istage in unique(supporting.stages)) {
        strands <- if (istage == "strand_G4") c("plus", "minus") else "all"
        for (istrand in strands) {
          dd <- supporting.counts[supporting.counts$cell == icell &
                                    supporting.counts$category == icat &
                                    supporting.counts$stage == istage &
                                    supporting.counts$TSS.strand == istrand, ]
          levels <- supporting.stage.levels[[istage]]
          if (nrow(dd) != length(levels) || anyDuplicated(dd$status) ||
              !setequal(dd$status, levels)) {
            stop("辅助图计数类别不完整或重复：", icell, " / ", icat, " / ", istage, " / ", istrand)
          }
          dd <- dd[match(levels, dd$status), ]
          total <- unique(dd$total.enhancers)
          if (length(total) != 1L || !is.finite(total) || total < 0 ||
              any(!is.finite(dd$n.enhancers) | dd$n.enhancers < 0 |
                  dd$n.enhancers != round(dd$n.enhancers)) || sum(dd$n.enhancers) != total) {
            stop("辅助图 enhancer 分母不守恒：", icell, " / ", icat, " / ", istage, " / ", istrand)
          }
          stage.text <- switch(istage, transcription = "Transcription status",
                                peak_class = "Peak types in transcribed enhancers",
                                strand_G4 = paste0(strand.sign[[istrand]], " strand TSS: G4 overlap"))
          labels <- supporting.labels
          labels["no_TSS"] <- paste0("No ", strand.sign[[if (istrand == "all") "plus" else istrand]],
                                      " strand TSS")
          n.text <- paste0("n = ", format(total, big.mark = ",", trim = TRUE))
          caption.text <- if (istage == "transcription") {
            paste0("Denominator: all enhancers (", n.text, "). Each enhancer is counted once.")
          } else if (istage == "peak_class") {
            paste0("Denominator: transcribed enhancers (", n.text, ").\n",
                   "Both peak types are retained as a separate group.")
          } else {
            paste0("Denominator: transcribed enhancers (", n.text, "), including those without a ",
                   strand.sign[[istrand]], " strand TSS.\n",
                   "G4 hits are pooled across linked ", strand.sign[[istrand]], " strand TSSs; the two G4 strands may hit different TSSs.\n",
                   "No G4 overlap means a TSS is present; No TSS means this strand is absent.")
          }
          suffix <- if (istage == "strand_G4") paste0("TSS_", istrand, "_strandG4") else istage
          category.label <- if (icat == "merged_enhancer") "Enhancer state" else cat.labels[[icat]]
          for (istyle in unique(supporting.formats)) {
            p.support <- supporting.draw(dd, labels, supporting.colors[[istage]],
                                          paste(cell.labels[[icell]], "cell line"),
                                          paste(category.label, stage.text, sep = "\n"),
                                          caption.text, istyle)
            figure.prefix <- file.path(supporting.figure.dir, paste0(icell, "_states_", icat,
                                        "_", suffix, "_", istyle))
            ggsave(paste0(figure.prefix, ".pdf"), p.support, device = grDevices::pdf,
                    width = 7.2, height = 4.6, units = "in", bg = "white", useDingbats = FALSE)
            ggsave(paste0(figure.prefix, ".png"), p.support, width = 7.2, height = 4.6,
                    units = "in", dpi = figure.dpi, bg = "white")
          }
        }
      }
    }
  }
  message("Enhancer 辅助环图／饼图已输出：", supporting.figure.dir)
}
