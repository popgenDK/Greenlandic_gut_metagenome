# Shared data, groups, colours and ggplot helpers for Figure 1D-F (figure1.04-06): the UniFrac PCoA
# coloured by species abundance, and species, diet and ancestry by urbanicity.
suppressPackageStartupMessages({ library(ggplot2); library(grid) })
source("utils/figure1_common.R")          # loc, top12 (names, taxids, colours)

# ====================================
# ===== Inputs
# ====================================
metadata <- readRDS("metadata.rds")
# The sample information of the 655 population-survey participants (GR_location not NA): GR_location,
# INUadmix, age, sex and traditional_epct (energy % from traditional Greenlandic food, NA if no diet data)
metadata <- metadata[!is.na(metadata$GR_location), ]
abundance <- as.matrix(readRDS("abundance.rds"))[, metadata$fastqID]
# The Kraken2 relative abundance of the selected species (rows taxid_<NCBI taxid>, columns fastqID)
pcoa <- readRDS("diversity.rds")$pcoa_survey
# Weighted UniFrac PCoA of the 655 survey samples from 06_diversity.R (ape::pcoa)
pcoa$vectors <- pcoa$vectors[metadata$fastqID, ]

# Urbanicity: the capital (Nuuk), towns and rural settlements (data/location_type.tsv)
grp <- c("Capital", "Town", "Settlement")
metadata$urb <- factor(c(Nuuk = "Capital", Town = "Town", Rural = "Settlement")[loc$type[match(metadata$GR_location, loc$name)]],
                       levels = grp)
stopifnot(!anyNA(metadata$urb))

# The 12 top species, top-to-bottom order of the dot plot; the same colours as Figure 1C
sp <- setNames(as.character(top12$taxid), sub("^(\\w)\\w* ", "\\1. ", top12$name))
sp <- sp[c("B. longum", "A. onderdonkii", "B. adolescentis", "B. wexlerae", "R. faecis", "A. putredinis",
           "C. aerofaciens", "S. copri", "A. rectalis", "F. prausnitzii", "B. uniformis", "P. vulgatus")]
stopifnot(!anyNA(sp), all(paste0("taxid_", sp) %in% rownames(abundance)))
spcol <- setNames(top12$col[match(sp, top12$taxid)], names(sp))

# Group colours and shapes, as the location types in Figure 1A
gcol   <- setNames(typeCol[c("Nuuk", "Town", "Rural")], grp)
gshape <- setNames(typePch[c("Nuuk", "Town", "Rural")], grp)

# ====================================
# ===== Look and saving
# ====================================
size_in <- 4.6                            # every panel is 4.6 x 4.6 in
transparent <- theme(plot.background = element_rect(fill = "transparent", colour = NA),
                     panel.background = element_rect(fill = "transparent", colour = NA),
                     legend.background = element_rect(fill = "transparent", colour = NA))
base <- theme_classic(base_size = 24) +
  theme(axis.text = element_text(size = 20, colour = "black"),
        axis.title.y = element_text(margin = margin(r = 2))) +
  transparent
nokey <- theme(legend.position = "none")

# Transparent PNG and white-background PDF
save_plot <- function(stem, p, w = size_in, h = size_in) {
  ggsave(paste0(stem, ".png"), p, width = w, height = h, dpi = 300, bg = "transparent")
  ggsave(paste0(stem, ".pdf"), p, width = w, height = h, bg = "white", device = cairo_pdf)
}
# Two ggplots stacked (top : bottom = 2.6 : 1)
save_stack <- function(stem, top, bot, w = size_in, h = size_in) {
  draw <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(2.6, 1), "null"))))
    print(top, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
    print(bot, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
  }
  png(paste0(stem, ".png"), width = w, height = h, units = "in", res = 300, bg = "transparent")
  draw(); invisible(dev.off())
  cairo_pdf(paste0(stem, ".pdf"), width = w, height = h, bg = "white")
  draw(); invisible(dev.off())
}
# A legend on its own, cropped to its size
save_key <- function(stem, p, box, pad_w = 0.1) {
  g <- ggplotGrob(p)
  # ggplot2 >= 3.5 names the box by its side ("guide-box-right"); older versions "guide-box"
  i <- which(g$layout$name == box)
  if (!length(i)) i <- which(g$layout$name == "guide-box")
  key <- g$grobs[[i]]
  pdf(NULL)                               # a device is needed to measure the grob
  w <- convertWidth(sum(key$widths), "in", valueOnly = TRUE) + pad_w
  h <- convertHeight(sum(key$heights), "in", valueOnly = TRUE) + 0.1
  invisible(dev.off())
  png(paste0(stem, ".png"), width = w, height = h, units = "in", res = 300, bg = "transparent")
  grid.newpage(); grid.draw(key); invisible(dev.off())
  cairo_pdf(paste0(stem, ".pdf"), width = w, height = h, bg = "white")
  grid.newpage(); grid.draw(key); invisible(dev.off())
}

# ====================================
# ===== Mean ± SEM by urbanicity, and the effect of town and settlement vs the capital
# ====================================
# y: column of metadata. Top: group means ± SEM with every individual; bottom: β and 95% CI of
# town and settlement from lm(y ~ urbanicity + age + sex). Returns list(top, bot, s = means, f = effects).
group_panel <- function(y, ylab, ybreaks, ylim, beta_lab, xr, xbreaks) {
  dd <- metadata[!is.na(metadata[[y]]), ]
  dd$val <- dd[[y]]
  s <- do.call(rbind, lapply(grp, function(g) {
    x <- dd$val[dd$urb == g]
    data.frame(urb = g, mean = mean(x), sem = sd(x) / sqrt(length(x)), n = length(x))
  }))
  s$urb <- factor(s$urb, levels = grp)
  fit <- lm(val ~ urb + age + sex, data = dd)
  ci  <- confint(fit)
  terms <- c("urbTown", "urbSettlement")
  f <- data.frame(urb = factor(c("Town", "Settlement"), levels = c("Settlement", "Town")),
                  beta = coef(fit)[terms], lo = ci[terms, 1], hi = ci[terms, 2],
                  p = coef(summary(fit))[terms, 4])
  stopifnot(min(f$lo) > xr[1], max(f$hi) < xr[2])
  set.seed(1)
  top <- ggplot() +
    geom_col(data = s, aes(urb, mean), width = 0.75, fill = "white", colour = "black", linewidth = 0.5) +
    geom_jitter(data = dd, aes(urb, val, shape = urb, colour = urb), width = 0.25, height = 0,
                size = 1.1, stroke = 0.5, fill = NA) +
    geom_errorbar(data = s, aes(urb, ymin = mean - sem, ymax = mean + sem), width = 0.3, linewidth = 0.9) +
    scale_shape_manual(values = gshape, guide = "none") +
    scale_colour_manual(values = gcol, guide = "none") +
    scale_y_continuous(breaks = ybreaks) +
    coord_cartesian(ylim = ylim, expand = FALSE, xlim = c(0.45, 3.55), clip = "off") +
    labs(x = NULL, y = ylab) +
    base +
    theme(axis.title.y = element_text(size = 17, margin = margin(r = 2)),
          axis.text.x = element_text(size = 18),
          plot.margin = margin(12, 20, 0, 5))
  bot <- ggplot(f, aes(y = urb)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_segment(aes(x = xr[1], xend = xr[2], yend = urb), linetype = "dotted", colour = "grey60") +
    annotate("segment", x = xr[1], xend = xr[2] - 0.03 * diff(xr), y = -Inf, yend = -Inf, linewidth = 1) +
    geom_rect(aes(xmin = lo, xmax = hi, ymin = as.numeric(urb) - 0.18, ymax = as.numeric(urb) + 0.18),
              fill = "white", colour = "black", linewidth = 0.4) +
    geom_point(aes(x = beta, shape = urb, fill = urb), colour = "black", stroke = 0.5, size = 3.8) +
    scale_shape_manual(values = gshape, guide = "none") +
    scale_fill_manual(values = gcol, guide = "none") +
    scale_x_continuous(breaks = xbreaks) +
    coord_cartesian(xlim = xr, clip = "off") +
    labs(x = beta_lab, y = NULL) +
    base +
    theme(axis.line = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = 18),
          axis.title.x = element_text(size = 20),
          plot.margin = margin(0, 20, 5, 5))
  list(top = top, bot = bot, s = s, f = f)
}

# ====================================
# ===== UniFrac PCoA coloured by one species' relative abundance
# ====================================
pct <- round(100 * pcoa$values$Relative_eig[1:4], 1)
ab_lo <- 0.011; ab_hi <- 28               # colour-scale limits, %
pcoa_pal <- rev(c("#67001F", "#B2182B", "#D6604D", "#F4A582", "#FDDBC7",
                  "#F7F7F7", "#D1E5F0", "#92C5DE", "#4393C3", "#2166AC", "#053061"))
scale_ab <- scale_colour_gradientn(
  colours = pcoa_pal, trans = "log10", limits = c(ab_lo, ab_hi),
  breaks = c(ab_lo, 0.1, 1, 10, ab_hi), labels = c("<0.011", "0.1", "1", "10", ">28"))
pcoa_panel <- function(taxid, a, b) {
  x <- as.numeric(abundance[paste0("taxid_", taxid), ]) * 100
  d <- data.frame(x = pcoa$vectors[, a], y = pcoa$vectors[, b], abund = pmin(pmax(x, ab_lo), ab_hi))
  d <- d[order(d$abund), ]                # high abundance drawn on top
  ggplot(d, aes(x, y, colour = abund)) +
    geom_point(size = 1.3, alpha = 0.95) +
    scale_ab +
    labs(x = sprintf("PCo%d (%.1f%%)", a, pct[a]), y = sprintf("PCo%d (%.1f%%)", b, pct[b])) +
    base +
    theme(panel.border = element_rect(fill = NA, colour = "black"),
          axis.line = element_blank(),
          axis.title.x = element_text(margin = margin(t = 4)),
          plot.margin = margin(12, 6, 2, 2),
          legend.title = element_blank(),
          legend.text = element_text(size = 19),
          legend.key.height = unit(1, "cm"))
}
