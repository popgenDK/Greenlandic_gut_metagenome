#!/usr/bin/env Rscript

# Figure 1C: the 12 most abundant species: a stacked bar of their mean relative abundance beside
# violin plots of their relative abundance across the 655 participants (log scale; white dot = median,
# thick line = interquartile range, black vertical line = mean), most abundant at the bottom.
# The two plots have the same height and margins, so the violins sit right of the bar.
#
# Rscript figure1.03_top_species.R

source("utils/figure1_common.R")

out <- "figure1_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: Inputs
# ====================================
metadata <- readRDS("metadata.rds")
metadata <- metadata[!is.na(metadata$GR_location), ]      # the 655 population-survey participants
abundance <- as.matrix(readRDS("abundance.rds"))
# The Kraken2 relative abundance of the selected species (rows taxid_<NCBI taxid>, columns fastqID)

# ====================================
# ===== Step: Relative abundance (%) of the 12 species, most abundant first
# ====================================
y <- 100 * t(abundance[paste0("taxid_", top12$taxid), metadata$fastqID])
ord <- order(colMeans(y), decreasing = TRUE)
y <- y[, ord]
mu <- colMeans(y)
colC <- top12$col[ord]
shortC <- sub("^(\\w)\\w* ", "\\1. ", top12$name[ord])

stats <- data.frame(species = top12$name[ord], mean_pct = round(mu, 2),
                    median_pct = round(apply(y, 2, median), 2), row.names = NULL)
print(stats)
write.table(stats, file.path(out, "fig1C_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ====================================
# ===== Step: Stacked bar and violins
# ====================================
# Horizontal violin per species on a log10 scale, clipped to xlim (%)
drawViolins <- function(y, col, xlim = c(1e-3, 100), halfWidth = 0.42) {
  ty <- log10(y); xr <- log10(xlim)
  plot(NA, xlim = xr, ylim = c(0.5, ncol(y) + 0.5), xaxs = "i", yaxs = "i", yaxt = "n", xaxt = "n",
       xlab = "Relative abundance (%)", ylab = "")
  u <- par("usr"); clip(u[1], u[2], u[3], u[4])
  for (j in seq_len(ncol(y))) {
    d <- density(ty[, j], from = min(ty[, j]), to = max(ty[, j]), n = 1024)
    w <- halfWidth * d$y / max(d$y)
    polygon(c(d$x, rev(d$x)), c(j + w, rev(j - w)), col = col[j], border = "grey20")
    q <- quantile(ty[, j], c(0.25, 0.5, 0.75))
    segments(q[1], j, q[3], j, lwd = 5, col = "grey20", lend = 1)
    segments(log10(mean(y[, j])), j - 0.36, log10(mean(y[, j])), j + 0.36, lwd = 3.5, col = "black", lend = 1)
    points(q[2], j, pch = 21, bg = "white", col = "grey20", cex = 1.6)
  }
  at <- (-6:3)[10^(-6:3) >= xlim[1] & 10^(-6:3) <= xlim[2]]
  axis(1, at = at, labels = format(10^at, scientific = FALSE, drop0trailing = TRUE))
}

savePlot(file.path(out, "fig1C_bar"), 0.5 * 12.5 * 1.15 / 4.35, 8, function() {
  par(oma = c(0, 0, 3, 0), mar = c(5.5, 6.5, 0.5, 0.5), cex.axis = 2, cex.lab = 2.4,
      mgp = c(3.8, 1, 0), las = 1)
  barplot(matrix(mu), col = colC, border = "grey20", width = 1, space = 0.25,
          xlim = c(0, 1.5), ylim = c(0, sum(mu)), yaxs = "i",
          ylab = "Relative mean abundance (%)")
})
savePlot(file.path(out, "fig1C_violin"), 12.5 * 3.2 / 4.35, 8, function() {
  par(oma = c(0, 0, 3, 0), mar = c(5.5, 13, 0.5, 2.5), cex.axis = 2, cex.lab = 2.4,
      mgp = c(3.8, 1, 0), las = 1)
  drawViolins(y, colC)
  axis(2, at = seq_along(shortC), labels = shortC, font = 3, tick = FALSE, line = -0.3)
})
