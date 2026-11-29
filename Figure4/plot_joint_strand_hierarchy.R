source(file.path(code.dir, "strand_config.R"))
if (!exists("joint.draw.plots")) joint.draw.plots <- TRUE
if (!exists("hierarchy.plot.categories")) hierarchy.plot.categories <- "merged_enhancer"
if (!exists("hierarchy.collapse.states")) hierarchy.collapse.states <- TRUE
if (!exists("hierarchy.enhancer.color")) hierarchy.enhancer.color <- "#4D8A72"
if (!exists("hierarchy.overview")) hierarchy.overview <- FALSE
if (!exists("hierarchy.transcribed.detail")) hierarchy.transcribed.detail <- TRUE
if (!exists("hierarchy.figure.dpi")) hierarchy.figure.dpi <- figure.dpi
if (!exists("hierarchy.state.colors")) hierarchy.state.colors <- c(
  Genicenhancer = "#3FAD99", Activeenhancer = "#268D66", Weakenhancer = "#6CAB46")

if (joint.draw.plots) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("需要 ggplot2：install.packages('ggplot2')")
  joint.plot.categories <- unique(hierarchy.plot.categories)
  joint.collapse.states <- hierarchy.collapse.states
  joint.enhancer.color <- hierarchy.enhancer.color
  joint.overview <- hierarchy.overview
  joint.transcribed.detail <- hierarchy.transcribed.detail
  joint.figure.dpi <- hierarchy.figure.dpi
  joint.state.colors <- hierarchy.state.colors
  if (exists("hierarchy.transcription.colors")) joint.transcription.colors <- hierarchy.transcription.colors
  if (exists("hierarchy.peak.colors")) joint.peak.colors <- hierarchy.peak.colors
  if (exists("hierarchy.G4.colors")) joint.G4.colors <- hierarchy.G4.colors
  if (!length(joint.plot.categories) || any(!joint.plot.categories %in% category.list)) {
    stop("hierarchy.plot.categories 必须来自 category.list。")
  }

  joint.tables.dir <- file.path(output.dir, "3enhancer_level", "1tables")
  joint.figures.dir <- file.path(output.dir, "3enhancer_level", "2figures")
  joint.required <- c("cell", "category", "enhancer.id", "enhancer.state", "transcription",
                      "peak.class", "plus.G4.status", "minus.G4.status", "plus.n.TSS", "minus.n.TSS",
                      "n.bidirectional.peaks", "n.unidirectional.peaks")
  joint.path.columns <- c("enhancer.state", "transcription", "peak.class", "plus.G4.status", "minus.G4.status")
  joint.levels <- list(
    enhancer.state = c("enhancer_state", enhancer.list),
    transcription = c("transcribed", "non_transcribed"),
    peak.class = c("bidirectional_only", "unidirectional_only", "both_peak_types"),
    plus.G4.status = c(status.list, "no_TSS"), minus.G4.status = c(status.list, "no_TSS")
  )
  joint.parts <- list()
  for (icell in cell.list) for (icat in joint.plot.categories) {
    input.file <- file.path(joint.tables.dir, paste0(icell, "_states_", icat,
                                                    "_strandG4_enhancer_groups.csv"))
    if (!file.exists(input.file)) stop("请先运行 03_extract_enhancer_hierarchy.R，缺少：", input.file)
    x <- read.csv(input.file, stringsAsFactors = FALSE, check.names = FALSE)
    if (!all(joint.required %in% names(x))) stop("逐 enhancer 明细缺少必要列：", input.file)
    if (anyNA(x[, joint.required]) || any(!nzchar(x$enhancer.id)) || anyDuplicated(x$enhancer.id)) {
      stop("逐 enhancer 明细存在缺失值或 enhancer.id 重复：", input.file)
    }
    if (any(x$cell != icell) || any(x$category != icat) ||
        any(!x$enhancer.state %in% enhancer.list) ||
        (icat != "merged_enhancer" && any(x$enhancer.state != icat)) ||
        any(!x$transcription %in% joint.levels$transcription)) {
      stop("逐 enhancer 明细的细胞系、类别或转录状态不匹配：", input.file)
    }
    count.columns <- c("plus.n.TSS", "minus.n.TSS", "n.bidirectional.peaks", "n.unidirectional.peaks")
    for (v in count.columns) {
      if (!is.numeric(x[[v]]) && nrow(x) > 0) stop("计数列必须为数值：", v, "；", input.file)
      if (any(!is.finite(x[[v]])) || any(x[[v]] < 0 | x[[v]] != floor(x[[v]]))) {
        stop("TSS / peak 计数须为非负整数：", input.file)
      }
    }
    n.bid <- x$n.bidirectional.peaks
    n.uni <- x$n.unidirectional.peaks
    active <- x$transcription == "transcribed"
    expected.class <- ifelse(n.bid > 0 & n.uni > 0, "both_peak_types",
                              ifelse(n.bid > 0, "bidirectional_only",
                                      ifelse(n.uni > 0, "unidirectional_only", "not_applicable")))
    if (any(active != (n.bid + n.uni > 0)) || any(x$peak.class != expected.class)) {
      stop("转录状态 / peak.class 与实际 peak 数不一致：", input.file)
    }
    if (any(x$plus.n.TSS < n.bid | x$minus.n.TSS < n.bid) ||
        any(x$plus.n.TSS + x$minus.n.TSS != 2 * n.bid + n.uni)) {
      stop("TSS 数与双向/单向 parent peak 数不一致：", input.file)
    }
    for (istrand in c("plus", "minus")) {
      status <- x[[paste0(istrand, ".G4.status")]]
      n.tss <- x[[paste0(istrand, ".n.TSS")]]
      if (any(!status[active] %in% c(status.list, "no_TSS")) ||
          any(status[!active] != "not_applicable") ||
          any((status[active] == "no_TSS") != (n.tss[active] == 0))) {
        stop("链特异 G4 状态与 TSS 数不一致：", input.file, "；", istrand)
      }
    }
    if (nrow(x)) {
      flow <- stats::aggregate(rep(1L, nrow(x)), x[, joint.path.columns, drop = FALSE], sum)
      names(flow)[ncol(flow)] <- "n.enhancers"
      flow$cell <- icell
      flow$category <- icat
      stopifnot(sum(flow$n.enhancers) == nrow(x))
      joint.parts[[length(joint.parts) + 1L]] <- flow
    }
  }
  if (length(joint.parts)) {
    joint.flows <- do.call(rbind, joint.parts)
  } else {
    joint.flows <- data.frame(enhancer.state = character(), transcription = character(),
      peak.class = character(), plus.G4.status = character(), minus.G4.status = character(),
      n.enhancers = integer(), cell = character(), category = character())
  }
  dir.create(joint.figures.dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(joint.flows, file.path(joint.tables.dir, "enhancer_hierarchy_joint_flows.csv"),
             row.names = FALSE, na = "")
  if (!exists("joint.transcription.colors")) {
    joint.transcription.colors <- c(transcribed = "#CD5C5C", non_transcribed = "#347F86")
  }
  if (!exists("joint.peak.colors")) {
    joint.peak.colors <- c(bidirectional_only = "#638BA8", unidirectional_only = "#C79A64",
                              both_peak_types = "#92719C")
  }
  if (!exists("joint.G4.colors")) joint.G4.colors <- c(status.colors, no_TSS = "#F0E9DC")
  joint.node.colors <- c(enhancer_state = joint.enhancer.color,
                             joint.state.colors, joint.transcription.colors,
                             joint.peak.colors, joint.G4.colors)
  joint.node.labels <- c(
    enhancer_state = "Enhancer state",
    Genicenhancer = "Genic enhancer", Activeenhancer = "Active enhancer",
    Weakenhancer = "Weak enhancer", transcribed = "Transcribed",
    non_transcribed = "Non-transcribed", bidirectional_only = "Bidirectional only",
    unidirectional_only = "Unidirectional only", both_peak_types = "Both peak types",
    G4plus_only = "G4+ only", G4minus_only = "G4- only",
    G4both = "G4+ and G4-", G4none = "No G4 overlap", no_TSS = "No TSS"
  )
  joint.percent <- function(x) {
    ifelse(x == 0, "0%", ifelse(x < 0.001, "<0.1%", sprintf("%.1f%%", x * 100)))
  }
  joint.theme <- function() {
    ggplot2::theme_void(base_size = 10, base_family = font.family) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 13, face = "bold", hjust = 0,
                                          margin = ggplot2::margin(b = 5)),
        plot.subtitle = ggplot2::element_text(size = 10, colour = "#3F3F3F", hjust = 0,
                                             margin = ggplot2::margin(b = 12)),
        plot.caption = ggplot2::element_text(size = 8, colour = "#525252", hjust = 0,
                                            lineheight = 1.15,
                                            margin = ggplot2::margin(t = 12)),
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.margin = ggplot2::margin(12, 14, 10, 14),
        legend.position = "none"
      )
  }
  joint.save <- function(p, prefix, n.columns) {
    width.in <- if (n.columns == 5L) 12.5 else 10.7
    ggplot2::ggsave(paste0(prefix, ".pdf"), p, width = width.in, height = 5.6,
                   units = "in", device = grDevices::pdf, useDingbats = FALSE)
    ggplot2::ggsave(paste0(prefix, ".png"), p, width = width.in, height = 5.6,
                   units = "in", dpi = joint.figure.dpi, bg = "white")
  }

  joint.layout <- function(d, stages, denominator) {
    mass.height <- 0.82
    node.width <- 0.10
    node.parts <- list()
    for (i in seq_along(stages)) {
      st <- stages[i]
      ok <- d[[st]] != "not_applicable"
      if (!any(ok)) next
      z <- stats::aggregate(d$n.enhancers[ok], list(node = d[[st]][ok]), sum)
      names(z)[2] <- "n.enhancers"
      z <- z[order(match(z$node, joint.levels[[st]])), , drop = FALSE]
      z$stage <- st
      z$column <- i
      z$x <- (i - 1) * 2.1
      z$height <- z$n.enhancers / denominator * mass.height
      gap <- if (nrow(z) > 1L) (1 - sum(z$height)) / (nrow(z) - 1L) else 0
      if (nrow(z) == 1L) {
        z$ymin <- (1 - z$height) / 2
        z$ymax <- (1 + z$height) / 2
      } else {
        z$ymax <- 1 - c(0, head(cumsum(z$height + gap), -1))
        z$ymin <- z$ymax - z$height
      }
      z$y <- (z$ymin + z$ymax) / 2
      z$xmin <- z$x - node.width / 2
      z$xmax <- z$x + node.width / 2
      z$denominator <- denominator
      z$fraction <- z$n.enhancers / denominator
      node.parts[[i]] <- z
    }
    nodes <- do.call(rbind, node.parts)
    edges <- list()
    polygons <- list()
    edge.id <- 0L
    for (i in seq_len(length(stages) - 1L)) {
      from.stage <- stages[i]
      to.stage <- stages[i + 1L]
      ok <- d[[from.stage]] != "not_applicable" & d[[to.stage]] != "not_applicable"
      if (!any(ok)) next
      z <- stats::aggregate(d$n.enhancers[ok],
                            list(from = d[[from.stage]][ok], to = d[[to.stage]][ok]), sum)
      names(z)[3] <- "n.enhancers"
      from.nodes <- nodes[nodes$stage == from.stage, , drop = FALSE]
      to.nodes <- nodes[nodes$stage == to.stage, , drop = FALSE]
      z <- z[order(match(z$from, from.nodes$node), match(z$to, to.nodes$node)), , drop = FALSE]
      z$from.stage <- from.stage
      z$to.stage <- to.stage
      z$denominator <- denominator
      z$fraction <- z$n.enhancers / denominator
      z$height <- z$fraction * mass.height
      z$source.ymax <- z$source.ymin <- z$target.ymax <- z$target.ymin <- NA_real_
      for (v in unique(z$from)) {
        ii <- which(z$from == v)
        upper <- from.nodes$ymax[match(v, from.nodes$node)]
        z$source.ymax[ii] <- upper - c(0, head(cumsum(z$height[ii]), -1))
        z$source.ymin[ii] <- z$source.ymax[ii] - z$height[ii]
        if (abs(sum(z$n.enhancers[ii]) - from.nodes$n.enhancers[match(v, from.nodes$node)]) > 0) {
          stop("Sankey 流出计数不守恒")
        }
      }
      for (v in unique(z$to)) {
        ii <- which(z$to == v)
        ii <- ii[order(match(z$from[ii], from.nodes$node))]
        upper <- to.nodes$ymax[match(v, to.nodes$node)]
        z$target.ymax[ii] <- upper - c(0, head(cumsum(z$height[ii]), -1))
        z$target.ymin[ii] <- z$target.ymax[ii] - z$height[ii]
        if (abs(sum(z$n.enhancers[ii]) - to.nodes$n.enhancers[match(v, to.nodes$node)]) > 0) {
          stop("Sankey 流入计数不守恒")
        }
      }
      z$xstart <- from.nodes$xmax[match(z$from, from.nodes$node)]
      z$xend <- to.nodes$xmin[match(z$to, to.nodes$node)]
      z$edge.id <- seq_len(nrow(z)) + edge.id
      edge.id <- edge.id + nrow(z)
      edges[[i]] <- z
      for (j in seq_len(nrow(z))) {
        tt <- seq(0, 1, length.out = 81)
        ease <- 3 * tt^2 - 2 * tt^3
        xx <- z$xstart[j] + tt * (z$xend[j] - z$xstart[j])
        upper <- z$source.ymax[j] + ease * (z$target.ymax[j] - z$source.ymax[j])
        lower <- z$source.ymin[j] + ease * (z$target.ymin[j] - z$source.ymin[j])
        stopifnot(all(upper >= lower - 1e-12))
        polygons[[length(polygons) + 1L]] <- data.frame(
          x = c(xx, rev(xx)), y = c(upper, rev(lower)),
          edge.id = z$edge.id[j], fill = unname(joint.node.colors[z$to[j]]),
          stringsAsFactors = FALSE
        )
      }
    }
    list(nodes = nodes, edges = do.call(rbind, edges), polygons = do.call(rbind, polygons))
  }

  joint.node.outputs <- list()
  joint.edge.outputs <- list()
  joint.views <- character()
  if (joint.overview) joint.views <- c(joint.views, "all_enhancers")
  if (joint.transcribed.detail) joint.views <- c(joint.views, "transcribed_enhancers")
  if (!length(joint.plot.categories) || any(!joint.plot.categories %in% category.list)) {
    stop("joint.plot.categories 必须来自 category.list。")
  }
  for (icell in cell.list) for (icat in joint.plot.categories) {
    all.paths <- joint.flows[joint.flows$cell == icell &
                                   joint.flows$category == icat, , drop = FALSE]
    total.n <- sum(all.paths$n.enhancers)
    active.n <- sum(all.paths$n.enhancers[all.paths$transcription == "transcribed"])
    for (iview in joint.views) {
      detail <- iview == "transcribed_enhancers"
      d <- if (detail) all.paths[all.paths$transcription == "transcribed", , drop = FALSE] else all.paths
      denominator <- sum(d$n.enhancers)
      if (joint.collapse.states) d$enhancer.state <- rep("enhancer_state", nrow(d))
      stages <- if (detail) c("enhancer.state", "peak.class", "plus.G4.status", "minus.G4.status") else
        c("enhancer.state", "transcription", "peak.class", "plus.G4.status", "minus.G4.status")
      title <- paste0(cell.labels[icell], " | ", if (detail) "Transcribed enhancers" else "All enhancers")
      category.label <- if (icat == "merged_enhancer") "Enhancer state" else cat.labels[[icat]]
      subtitle <- paste0(category.label, "  |  Paired + and - strand TSS states")
      caption <- paste0(
        "Unit: enhancer. Widths and percentages use ",
        if (detail) "transcribed enhancers" else "all enhancers",
        " (n = ", format(denominator, big.mark = ",", scientific = FALSE, trim = TRUE), ").\n",
        "Ribbons summarize adjacent categories; + and - TSS states are paired within each enhancer, without temporal direction.\n",
        "G4 hits pool all TSSs of each strand. No TSS differs from no G4 overlap. Full combinations: joint flow table."
      )
      if (!detail) caption <- paste0(caption, "\nNon-transcribed enhancers end at the transcription column.")
      prefix <- file.path(joint.figures.dir, paste0(icell, "_states_", icat,
        "_TSS_plus_minus_strandG4_", iview, "_alluvial"))
      if (denominator == 0) {
        p <- ggplot2::ggplot() +
          ggplot2::annotate("text", x = 0.5, y = 0.5,
                            label = if (detail) "No transcribed enhancers" else "No enhancers",
                            size = 4, family = font.family, colour = "#626262") +
          ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
          ggplot2::labs(title = title, subtitle = subtitle, caption = caption) + joint.theme()
        joint.save(p, prefix, length(stages))
        next
      }
      layout <- joint.layout(d, stages, denominator)
      nodes <- layout$nodes
      edges <- layout$edges
      nodes$display.label <- joint.node.labels[nodes$node]
      nodes$display.label[nodes$node == "no_TSS" & nodes$stage == "plus.G4.status"] <- "No + TSS"
      nodes$display.label[nodes$node == "no_TSS" & nodes$stage == "minus.G4.status"] <- "No - TSS"
      nodes$label <- paste0(nodes$display.label, "\n",
                            format(nodes$n.enhancers, big.mark = ",", scientific = FALSE, trim = TRUE),
                            " (", joint.percent(nodes$fraction), ")")
      nodes$label.x <- ifelse(nodes$column == 1L, nodes$xmin - 0.09, nodes$xmax + 0.09)
      nodes$hjust <- ifelse(nodes$column == 1L, 1, 0)
      nodes$label.y <- nodes$y
      for (icolumn in unique(nodes$column)) {
        ii <- which(nodes$column == icolumn)
        ii <- ii[order(nodes$y[ii])]
        yy <- nodes$y[ii]
        if (length(yy) > 1L) {
          for (j in 2:length(yy)) yy[j] <- max(yy[j], yy[j - 1L] + 0.105)
          if (max(yy) > 1.015) {
            yy[length(yy)] <- 1.015
            for (j in (length(yy) - 1L):1L) yy[j] <- min(yy[j], yy[j + 1L] - 0.105)
          }
          if (min(yy) < -0.015) yy <- yy - min(yy) - 0.015
        }
        nodes$label.y[ii] <- yy
      }
      leaders <- nodes[abs(nodes$label.y - nodes$y) > 1e-8, , drop = FALSE]
      leaders$start.x <- ifelse(leaders$column == 1L, leaders$xmin, leaders$xmax)
      leaders$end.x <- leaders$label.x + ifelse(leaders$column == 1L, 0.035, -0.035)
      nodes$fill <- joint.node.colors[nodes$node]
      headers <- data.frame(x = (seq_along(stages) - 1) * 2.1, y = 1.11,
                            label = c(enhancer.state = "Enhancer state",
                                      transcription = "Transcription", peak.class = "PINTS peak type",
                                      plus.G4.status = "+ TSS / G4 overlap",
                                      minus.G4.status = "- TSS / G4 overlap")[stages])
      p <- ggplot2::ggplot() +
        ggplot2::geom_polygon(data = layout$polygons,
                              ggplot2::aes(x, y, group = edge.id, fill = fill),
                              alpha = 0.32, colour = NA) +
        ggplot2::geom_rect(data = nodes,
                           ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
                           colour = NA) +
        ggplot2::geom_segment(data = leaders,
                              ggplot2::aes(x = start.x, xend = end.x, y = y, yend = label.y),
                              colour = "#777777", linewidth = 0.25) +
        ggplot2::geom_text(data = nodes,
                           ggplot2::aes(x = label.x, y = label.y, label = label, hjust = hjust),
                           size = 3.0, family = font.family, colour = "#252525", lineheight = 1.15) +
        ggplot2::geom_text(data = headers, ggplot2::aes(x, y, label = label),
                           size = 3.15, family = font.family, fontface = "bold", colour = "#303030") +
        ggplot2::scale_fill_identity() +
        ggplot2::scale_x_continuous(limits = c(-1.1, (length(stages) - 1) * 2.1 + 1.28), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(-0.06, 1.17), expand = c(0, 0)) +
        ggplot2::coord_cartesian(clip = "off") +
        ggplot2::labs(title = title, subtitle = subtitle, caption = caption) + joint.theme()
      joint.save(p, prefix, length(stages))
      nodes$cell <- icell
      nodes$category <- icat
      nodes$TSS.strands <- "plus_minus"
      nodes$view <- iview
      nodes$total.enhancers <- total.n
      nodes$transcribed.enhancers <- active.n
      joint.node.outputs[[length(joint.node.outputs) + 1L]] <- nodes
      if (!is.null(edges)) {
        edges$cell <- icell
        edges$category <- icat
        edges$TSS.strands <- "plus_minus"
        edges$view <- iview
        joint.edge.outputs[[length(joint.edge.outputs) + 1L]] <- edges
      }
    }
  }

  if (length(joint.node.outputs)) {
    joint.node.table <- do.call(rbind, joint.node.outputs)
  } else {
    joint.node.table <- data.frame(cell = character(), category = character(),
      TSS.strands = character(), view = character(), stage = character(), node = character(),
      n.enhancers = integer(), denominator = integer(), fraction = numeric())
  }
  if (length(joint.edge.outputs)) {
    joint.edge.table <- do.call(rbind, joint.edge.outputs)
  } else {
    joint.edge.table <- data.frame(cell = character(), category = character(),
      TSS.strands = character(), view = character(), from.stage = character(), to.stage = character(),
      from = character(), to = character(), n.enhancers = integer(), denominator = integer(), fraction = numeric())
  }
  write.csv(joint.node.table, file.path(joint.tables.dir, "enhancer_hierarchy_joint_nodes.csv"),
             row.names = FALSE, na = "")
  write.csv(joint.edge.table, file.path(joint.tables.dir, "enhancer_hierarchy_joint_edges.csv"),
             row.names = FALSE, na = "")
  message("Enhancer-level joint-strand Sankey figures saved: ", joint.figures.dir)
}
