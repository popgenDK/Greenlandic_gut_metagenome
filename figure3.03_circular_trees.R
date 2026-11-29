#!/usr/bin/env Rscript

# Figure 3D: circular taxonomic trees (phylum, family, genus, species) of the association of each
# species with the SI genotype (left, large) and the LCT genotype (right, small), drawn in one
# coordinate system with the same node layout. Branch colour = signed FDR (red higher, blue lower in
# the SI or LCT group; grey FDR > 0.05), size = mean relative abundance. The Bifidobacterium species
# labels sit between the trees and connect to the species in both. Legends top right.
# LCT estimates are sign-flipped so red means the same direction as for SI.
#   fig3D_trees.png / .pdf               species with FDR < 5e-7 and all Bifidobacterium species labelled
#   fig3D_trees_bifido.png               only the Bifidobacterium species labelled, without the family arcs
#                                        and legends; no rank letters or "SI"/"LCT" (slide text)
#   fig3D_trees_bifido_arcs.png          only the arcs naming key families outside the SI tree; same size,
#                                        so it lies exactly on top of fig3D_trees_bifido.png
#   fig3D_trees_bifido_legend_abundance.png, _legend_fdr.png   one legend each
#   fig3D_trees_bifido.pdf               everything, white background
#
# Rscript figure3.03_circular_trees.R

source("utils/lightning_base.R")

out <- "figure3_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: Inputs
# ====================================
plotdata <- readRDS("tree_plotdata.rds")
# The tree nodes (taxonomy and mean abundance) and the SI and LCT association statistics from
# 08_circular_tree.03_plot.R (plotdata.rds there), as list(treenodes, treestats)
if (is.null(plotdata$treenodes)) plotdata <- list(treenodes = plotdata[[2]], treestats = plotdata[[3]])
treenodes <- plotdata$treenodes
treestats <- plotdata$treestats
node_pos_file <- file.path(out, "fig3D_node_positions.rds")

# ====================================
# ===== Step: Layout, tree data and drawing functions
# ====================================
plot_rank <- c("Phylum", "Family", "Genus", "Species")
logp_lgd_break <- c(-Inf, -15, -10, -5, -abs(log10(0.05)), abs(log10(0.05)), 5, 10, 15, Inf)
logp_lgd_ticks <- c("<1e-15", "<1e-10", "<1e-5", "<5e-2", ">5e-2", "<5e-2", "<1e-5", "<1e-10", "<1e-15")
no_sig_col <- "#f1f1f1a8"
edge_color_vec <- c("#133a61", "#2166ac", "#67a9cf", "#d1e5f0", no_sig_col, "#fddbc7", "#ef8a62", "#b2182b", "#680f19")

# Layout (plot units; ranks 1-4 sit at radius 1-4 times the scale). The Bifidobacterium version has no labels
# on the left and fewer in the middle, so the LCT tree and the legends move left (lg_dx) and the figure is narrower.
si_center  <- c(0, 0); si_scale  <- 1
lct_scale <- 0.75
ylim <- c(-4.9, 5.6)
layouts <- list(
  full   = list(xlim = c(-9, 17.8),   lct_center = c(14.2, -1.3), lg_dx = 0,    label_offset = 1.1),
  bifido = list(xlim = c(-5.5, 14.85), lct_center = c(11.6, -1.3), lg_dx = -3.35, label_offset = 0.55))

# Node/edge size: log abundance mapped to 1-4 over the tree's range. With `logab` given, that range is
# stored, so the legend (called without it) uses the same scale as the tree.
abun_size <- function(x, logab = NULL) {
  if (!is.null(logab)) logab_range <<- range(logab)
  1 + 3 * (log10(pmin(x, 0.5) * 1.1) - logab_range[1]) / diff(logab_range)
}

# ---- tree data: positions, colours and sizes (as in tree_df_lightning_plot)
prep_tree <- function(target_term, center, scale, mirror = FALSE, save = FALSE, load = FALSE) {
  ts <- treestats
  # LCT estimates are flipped so that red means the same direction as for SI
  if (target_term == "LCT") ts$estimate <- -ts$estimate
  df <- form_tree_dataframe(ts, treenodes, target_term)
  df$label <- sub("s__Limosilactobacillus", "s__L.", df$label)
  df$label <- sub("s__Megasphaera", "s__M.", df$label)
  df$node_lvl <- df$rank
  rank_num <- setNames(seq_along(c("root", plot_rank)) - 1, c("root", plot_rank))
  df$rank <- unname(rank_num[df$node_lvl])
  df$mean_abun <- pmin(df$mean_abun, 0.5)
  logab <- log10(df$mean_abun + df$mean_abun[df$mean_abun > 0] / 10)
  df$size <- abun_size(df$mean_abun, logab)
  df$logP_signed <- ifelse(df$estimate >= 0, 1, -1) * abs(log10(df$fdr))
  df$ecolor <- edge_color_vec[as.numeric(trunc_cut(df$logP_signed, breaks = logp_lgd_break))]
  df$ecolor[df$fdr > 0.05] <- no_sig_col
  df <- tree_node_position(df, rotate = 0, coord_scale = scale, save_node_pos = save,
                           load_node_pos = load, node_pos_file = node_pos_file)
  # mirrored left-right, so Bifidobacterium faces the labels and keeps their top-to-bottom order
  if (mirror) df$node_x <- -df$node_x
  df$node_x <- df$node_x + center[1]
  df$node_y <- df$node_y + center[2]
  df
}

si  <- prep_tree("SI",  center = si_center,  scale = si_scale,  save = TRUE)

draw_tree <- function(df, center, scale, size_factor) {
  for (r in 1:4) draw_circle(center = center, radius = r * scale, lty = 2, lwd = 1, col = "#555555")
  ch <- df[df$rank != 0, ]
  pa <- df[match(ch$parent, df$node), ]
  # grey edges first, so coloured branches are drawn on top
  o <- order(ch$ecolor != no_sig_col, abs(ch$logP_signed))
  segments(pa$node_x[o], pa$node_y[o], ch$node_x[o], ch$node_y[o], lwd = ch$size[o] * size_factor, col = ch$ecolor[o])
  o <- order(df$ecolor != no_sig_col, abs(df$logP_signed))
  points(df$node_x[o], df$node_y[o], pch = 16, col = df$ecolor[o], cex = df$size[o] * size_factor)
}

halo_text <- function(x, y, label, cex, font = 2, col = "black", halo = "white", r = 0.05, ...) {
  for (a in seq(0, 2 * pi, length.out = 17)[-17]) text(x + r * cos(a), y + r * sin(a), label, cex = cex, font = font, col = halo, ...)
  text(x, y, label, cex = cex, font = font, col = col, ...)
}

# Text bent along a circle, centred on angle `am`, one character at a time. In the top half it runs clockwise
# with the letters' tops outward; in the bottom half counter-clockwise with the tops inward, so it reads left to right.
curved_text <- function(label, center, r, am, cex, font = 3, col = "black") {
  chars <- strsplit(label, "")[[1]]
  w <- strwidth(chars, cex = cex, font = font)
  pos <- (cumsum(w) - w / 2 - sum(w) / 2) / r   # angle of each character from the centre of the label
  top <- sin(am) >= 0
  a <- if (top) am - pos else am + pos
  srt <- a * 180 / pi + if (top) -90 else 90
  # all characters sit on one baseline circle (adj y = 0), so letters with and without ascenders or
  # descenders line up; the baseline is placed so the x-height is centred on r
  h <- strheight("x", cex = cex, font = font)
  rb <- if (top) r - h / 2 else r + h / 2
  for (i in seq_along(chars)) text(center[1] + rb * cos(a[i]), center[2] + rb * sin(a[i]), chars[i],
                                   srt = srt[i], adj = c(0.5, 0), cex = cex, font = font, col = col)
}

# Arcs just outside the SI tree over all species of a family, with the family name curved outside the arc.
# Veillonellaceae sits between two other arcs, so its name goes further out to clear theirs.
key_families <- c("f__Lachnospiraceae", "f__Oscillospiraceae", "f__Lactobacillaceae", "f__Veillonellaceae", "f__Rikenellaceae")
family_text_extra <- c(f__Veillonellaceae = 0.5)
draw_family_arcs <- function(df, center, scale, r_arc = 4.32, text_gap = 0.38, cex = 1.9) {
  n_leaf <- sum(df$rank == 4)
  for (fam in key_families) {
    fnode <- df$node[df$label %in% fam]
    genera <- df$node[df$parent %in% fnode & df$rank == 3]
    a <- df$angle[df$parent %in% genera & df$rank == 4]
    # ends stop short of the next species, so neighbouring families (Lactobacillaceae, Veillonellaceae) show a gap
    a0 <- min(a) - 0.1 * pi / n_leaf; a1 <- max(a) + 0.1 * pi / n_leaf
    th <- seq(a0, a1, length.out = 100)
    lines(center[1] + r_arc * scale * cos(th), center[2] + r_arc * scale * sin(th), lwd = 7, col = "#4A5568", lend = 1)
    extra <- if (fam %in% names(family_text_extra)) family_text_extra[[fam]] else 0
    curved_text(sub("^f__", "", fam), center, (r_arc + text_gap + extra) * scale, (a0 + a1) / 2, cex = cex, col = "#1F2A37")
  }
}

# part: "all", "main" (everything but the family arcs) or "arcs" (only the family arcs)
draw_figure <- function(bg, bifido_only = FALSE, part = "all") {
  par(mar = c(0, 0, 0, 0), bg = bg)
  plot(NA, NA, xlim = xlim, ylim = ylim, asp = 1, axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  if (bifido_only && part != "main") draw_family_arcs(si, si_center, si_scale)
  if (part == "arcs") return(invisible())

  draw_tree(si,  si_center,  si_scale,  size_factor = 1)
  draw_tree(lct, lct_center, lct_scale, size_factor = 0.8)

  # ---- rank letters along one radius of each tree
  rank_letters <- c("P", "F", "G", "S")
  if (!bifido_only) {
    text(si_center[1] - (1:4 - 0.5) * si_scale, si_center[2] + 0.28, rank_letters, cex = 2.2, col = "#666666")
    text(lct_center[1] - 0.35, lct_center[2] + (1:4 - 0.5) * lct_scale, rank_letters, cex = 2, col = "#666666")
  }

  # ---- species labels (SI tree): fdr < 5e-7 or Bifidobacterium
  tip_cex <- 1.9; inner_cex <- 1.5
  is_bifido <- grepl("s__Bifidobacterium", si$label)
  tips <- si[si$node_lvl == "Species" & (if (bifido_only) is_bifido else si$fdr < 5e-7 | is_bifido), ]
  tips$label_text <- sub("\\(.*", "", sub("^s__", "", tips$label))
  if (bifido_only) tips$label_text <- sub("^Bifidobacterium ", "B. ", tips$label_text)
  tips$label_text_width  <- strwidth(tips$label_text, cex = tip_cex, font = 3)
  tips$label_text_height <- strheight("Ag", cex = tip_cex, font = 3) * (if (bifido_only) 1.3 else 1.12)
  # adjust_label_pos decides the side from node_x relative to 0, the SI centre
  tips <- adjust_label_pos(tips, offset_x = label_offset, offset_y = -0.1, text_pad = 0.01)
  edge_x <- tips$label_x - tips$side_x * tips$label_text_width / 2
  segments(tips$node_x, tips$node_y, edge_x, tips$label_y, lwd = 1.5, col = "black")
  text(tips$label_x, tips$label_y, tips$label_text, cex = tip_cex, font = 3)

  # Bifidobacterium labels also connect to the same species in the LCT tree:
  # a thin line from the end of the name to a common column, then on to the LCT node
  bif <- tips[grepl("^(Bifidobacterium|B\\.) ", tips$label_text), ]
  bif_lct <- lct[match(bif$node, lct$node), ]
  right_x <- bif$label_x + bif$label_text_width / 2 + 0.08
  col_x <- max(right_x) + 0.15
  message("label column ends at x = ", round(col_x, 2), "; LCT tree starts at x = ", lct_center[1] - 4 * lct_scale)
  segments(right_x, bif$label_y, col_x, bif$label_y, lwd = 1, col = "#888888")
  segments(col_x, bif$label_y, bif_lct$node_x, bif_lct$node_y, lwd = 1.5, col = "black")
  if (bifido_only) {
    # headline over the stack of short names
    top <- which.max(bif$label_y)
    text(min(bif$label_x - bif$label_text_width / 2), bif$label_y[top] + 1.5 * bif$label_text_height[top],
         "Bifidobacterium", adj = c(0, 0.5), cex = tip_cex * 1.1, font = 4)
  }

  # ---- inner labels (SI tree)
  if (!bifido_only) {
  inner <- si[si$label %in% c("g__Bifidobacterium", "p__Bacillota", "p__Actinomycetota"), ]
  inner$label_text <- sub("^[pg]__", "", inner$label)
  # placed by hand: Bacillota to the right of its node, the other two below theirs
  inner_dx <- c(p__Bacillota = 0.15, p__Actinomycetota = 0, g__Bifidobacterium = 0)
  inner_dy <- c(p__Bacillota = 0, p__Actinomycetota = -0.42, g__Bifidobacterium = -0.42)
  inner_adj <- list(p__Bacillota = c(0, 0.5), p__Actinomycetota = c(0.5, 0.5), g__Bifidobacterium = c(0.5, 0.5))
  for (i in seq_len(nrow(inner))) {
    lb <- inner$label[i]
    halo_text(inner$node_x[i] + inner_dx[lb], inner$node_y[i] + inner_dy[lb], inner$label_text[i],
              cex = inner_cex, font = 3, adj = inner_adj[[lb]], r = 0.025)
  }
  }

  # ---- big centre labels
  # (left out of the Bifidobacterium version: the slide puts "SI" and "LCT" above the trees as text)
  if (!bifido_only) {
    halo_text(si_center[1] - 0.3, si_center[2] + 0.35, "SI", cex = 4.2, r = 0.06)
    halo_text(lct_center[1] + 0.45, lct_center[2] - 0.45, "LCT", cex = 3.6, r = 0.06)
  }

  if (part != "main" || !bifido_only) draw_legend(lg_dx)
}

# Legends (top right): strongest positive on the left, as in the reference layout. lg_dx shifts them sideways.
draw_legend <- function(lg_dx, which = c("abundance", "fdr")) {
  lg_title_x <- 12.2 + lg_dx
  lg_x0 <- 12.6 + lg_dx; lg_x1 <- 17.6 + lg_dx
  # relative abundance
  if ("abundance" %in% which) {
  ab_y <- 5.0
  ab_vals <- c(0.25, 0.05, 0.005, 0.001)
  ab_size <- abun_size(ab_vals)
  ab_vals <- paste0(ab_vals * 100, "%")
  ab_x <- seq(lg_x0 + 0.5, lg_x1 - 0.5, length.out = 4)
  points(ab_x, rep(ab_y - 0.15, 4), pch = 19, cex = ab_size)
  text(ab_x, ab_y + 0.35, ab_vals, cex = 1.7)
  text(lg_title_x, ab_y, "Mean relative\nabundance", adj = c(1, 0.5), cex = 2, font = 2)
  }
  # FDR colour bar
  if ("fdr" %in% which) {
  bar_y0 <- 3.0; bar_y1 <- 3.4
  cols <- rev(edge_color_vec)
  bx <- seq(lg_x0, lg_x1, length.out = length(cols) + 1)
  rect(bx[-length(bx)], bar_y0, bx[-1], bar_y1, col = cols, border = NA)
  rect(lg_x0, bar_y0, lg_x1, bar_y1, col = NA, border = "black")
  text((bx[-1] + bx[-length(bx)]) / 2, bar_y1 + 0.08, rev(logp_lgd_ticks), srt = 60, adj = c(0, 0.5), cex = 1.5)
  text(lg_title_x, (bar_y0 + bar_y1) / 2, "FDR", adj = c(1, 0.5), cex = 2, font = 2)
  text(lg_x0, bar_y0 - 0.25, "positive", adj = c(0, 0.5), cex = 1.5, col = "#b2182b")
  text(lg_x1, bar_y0 - 0.25, "negative", adj = c(1, 0.5), cex = 1.5, col = "#2166ac")
  }
}

# Each legend alone, cropped to its own box (transparent), for placing freely on a slide
legend_boxes <- function(lg_dx) list(
  abundance = list(x = c(9.4, 17.9) + lg_dx, y = c(4.35, 5.6)),
  fdr       = list(x = c(10.9, 18.2) + lg_dx, y = c(2.55, 4.3)))

# ====================================
# ===== Step: Full and Bifidobacterium versions
# ====================================
px_per_unit <- 3600 / diff(layouts$full$xlim)
h <- round(px_per_unit * diff(ylim))
for (bifido_only in c(FALSE, TRUE)) {
  lay <- layouts[[if (bifido_only) "bifido" else "full"]]
  xlim <- lay$xlim; lct_center <- lay$lct_center; lg_dx <- lay$lg_dx; label_offset <- lay$label_offset
  lct <- prep_tree("LCT", center = lct_center, scale = lct_scale, mirror = TRUE, load = TRUE)
  stem <- file.path(out, if (bifido_only) "fig3D_trees_bifido" else "fig3D_trees")
  w <- round(px_per_unit * diff(xlim))
  png(paste0(stem, ".png"), width = w, height = h, res = 150, bg = "transparent")
  draw_figure("transparent", bifido_only, part = if (bifido_only) "main" else "all"); dev.off()
  if (bifido_only) {
    png(paste0(stem, "_arcs.png"), width = w, height = h, res = 150, bg = "transparent")
    draw_figure("transparent", bifido_only, part = "arcs"); dev.off()
    boxes <- legend_boxes(lg_dx)
    for (lg in names(boxes)) {
      box <- boxes[[lg]]
      png(paste0(stem, "_legend_", lg, ".png"), width = round(px_per_unit * diff(box$x)),
          height = round(px_per_unit * diff(box$y)), res = 150, bg = "transparent")
      par(mar = c(0, 0, 0, 0))
      plot(NA, NA, xlim = box$x, ylim = box$y, asp = 1, axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
      draw_legend(lg_dx, lg); dev.off()
    }
  }
  pdf(paste0(stem, ".pdf"), width = w / 150, height = h / 150); draw_figure("white", bifido_only); dev.off()
}
