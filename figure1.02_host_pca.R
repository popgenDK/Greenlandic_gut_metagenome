#!/usr/bin/env Rscript

# Figure 1B: principal components of the host genomes (PC1, PC2) of the 655 participants, coloured by
# Inuit ancestry proportion (blue, 1) through purple to red (European, 0). The colour key is a
# separate image at the same scale, made to sit in the empty bottom-right corner of the plot.
#
# Rscript figure1.02_host_pca.R

source("utils/figure1_common.R")

out <- "figure1_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: Inputs
# ====================================
pcs <- readRDS("host_pca.rds")
# One row per participant: PC1 and PC2 from 02_host_ancestry.sh (PCAone, the 655 participants with
# gut metagenomes) and EUadmix, the European ancestry proportion from ADMIXTURE
stopifnot(all(c("PC1", "PC2", "EUadmix") %in% colnames(pcs)))
inu <- 1 - pcs$EUadmix

# ====================================
# ===== Step: PCA and colour key
# ====================================
savePlot(file.path(out, "fig1B_pca"), 8, 8, function() {
  par(oma = c(0, 0, 3, 0), mar = c(5.5, 7.5, 0.5, 1), cex.axis = 1.8, cex.lab = 2.4,
      mgp = c(4.6, 1, 0), las = 1)
  o <- order(inu)                                  # highest Inuit ancestry drawn last
  plot(pcs$PC1[o], pcs$PC2[o], pch = 21, bg = admixPal[round(100 * inu[o]) + 1],
       col = "grey25", lwd = 0.6, cex = 1.9, xlab = "PC1", ylab = "PC2", xaxt = "n")
  axis(1, at = pretty(pcs$PC1), gap.axis = 0.1)    # keep every tick label
})

savePlot(file.path(out, "fig1B_key"), 3, 1.1, function() {
  par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  xb <- seq(0.04, 0.96, length.out = 102); y0 <- 0.38; y1 <- 0.62
  rect(xb[-102], y0, xb[-1], y1, col = rev(admixPal), border = NA)
  rect(xb[1], y0, xb[102], y1, border = "grey25")
  xt <- xb[c(1, 51, 101)] + diff(xb[1:2]) / 2
  segments(xt, y0, y1 = y0 - 0.07, col = "grey25")
  text(xt, y0 - 0.07, c("1", "0.5", "0"), pos = 1, cex = 1.5, offset = 0.3)
  text(0.5, y1 + 0.02, "Inuit ancestry proportion", pos = 3, cex = 1.5, offset = 0.3)
})
