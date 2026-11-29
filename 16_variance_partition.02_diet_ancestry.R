#!/usr/bin/env Rscript

# Figure 6B: how the variance explained by diet and ancestry is split into a unique part for each and
# a shared part. Two predictor groups only (46 food items; Inuit ancestry), all 178 species jointly
# (whole community), n = 586, adjusted R2 in %.
#   bar 1: diet alone and ancestry alone, stacked
#   bar 2: diet + ancestry in one model (joint)
#   bar 1 - bar 2 = the shared part (counted twice in bar 1)
#   bar 3: unique diet = joint - ancestry, unique ancestry = joint - diet, and the shared part
#
# Rscript 16_variance_partition.02_diet_ancestry.R

source("utils/variance_partition.R")

out <- "variance_partition_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: Adjusted R2 of diet, ancestry and both
# ====================================
d <- read_variance_inputs()
Y <- d$abund
D <- adj_r2(Y, d$meta[, d$foods])
A <- adj_r2(Y, d$meta[, "INUadmix", drop = FALSE])
DA <- adj_r2(Y, cbind(d$meta[, d$foods], d$meta[, "INUadmix", drop = FALSE]))
uD <- DA - A
uA <- DA - D
sh <- D + A - DA
res <- data.frame(quantity = c("Diet alone", "Ancestry alone", "Diet + ancestry (joint)", "Unique diet",
                               "Unique ancestry", "Shared"),
                  adjR2_percent = round(c(D, A, DA, uD, uA, sh), 3))
print(res)
write.table(res, file.path(out, "fig6B_diet_ancestry.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ====================================
# ===== Step: Illustration
# ====================================
colD <- "#7A9A50"; colA <- "#6BAED6"; colJ <- "#5B6C8F"; colS <- "#8B6BB5"
draw <- function() {
  par(mar = c(5.2, 4.6, 0.6, 0.6), mgp = c(1.35, 0.35, 0), tcl = -0.3, las = 1, cex = 1.05, cex.axis = 1.6)
  w <- 0.36
  x <- c(1, 2, 3.25)
  top <- ceiling(D + A + 0.6)
  plot(NA, xlim = c(0.5, 4.2), ylim = c(0, top), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  axis(2, at = 0:top)
  abline(h = 0, col = "grey30")
  mtext(expression("Mean" ~ R[adj]^2 ~ "(% of all bacteria)"), side = 2, line = 1.4, las = 0, cex = 1.25 * 1.05 * 1.45)
  seg <- function(xc, y0, y1, col, lab = NULL, txt = "white") {
    rect(xc - w, y0, xc + w, y1, col = col, border = "white", lwd = 2)
    if (!is.null(lab)) text(xc, (y0 + y1) / 2, lab, col = txt, font = 2, cex = 1.3)
  }
  f <- function(v) sprintf("%.2f", v)
  xlab <- function(i, lab) text(x[i], -0.15, lab, adj = c(0.5, 1), font = 2, cex = 1.55, xpd = TRUE)
  # bar 1: each alone
  seg(x[1], 0, D, colD, paste0("Diet\n", f(D)))
  seg(x[1], D, D + A, colA, paste0("Ancestry\n", f(A)))
  xlab(1, "Separate\nmodels")
  # bar 2: joint model
  seg(x[2], 0, DA, colJ, paste0("Diet +\nancestry\n", f(DA)))
  xlab(2, "Joint\nmodel")
  # difference = shared
  segments(x[1] + w, D + A, x[2] + w + 0.06, D + A, lty = 2, col = "grey30", lwd = 2)
  segments(x[2] + w, DA, x[2] + w + 0.06, DA, lty = 2, col = "grey30", lwd = 2)
  arrows(x[2] + w + 0.04, DA, x[2] + w + 0.04, D + A, code = 3, length = 0.08, lwd = 2, col = colS)
  text(x[2], D + A + 0.28, paste0("difference = shared ", f(sh)), col = colS, font = 2, cex = 1.35)
  # bar 3: final split
  seg(x[3], 0, uD, colD, paste0("Unique\ndiet\n", f(uD)))
  seg(x[3], uD, uD + sh, colS, paste0("Shared\n", f(sh)))
  seg(x[3], uD + sh, DA, colA, f(uA), txt = "black")
  text(x[3] + w + 0.04, uD + sh + uA / 2, "Unique\nancestry", adj = 0, cex = 1.3, font = 2, xpd = TRUE)
  xlab(3, "Partitioned\nmodel")
}
png(file.path(out, "fig6B_diet_ancestry.png"), width = 1200, height = 860, res = 150)
draw()
dev.off()
pdf(file.path(out, "fig6B_diet_ancestry.pdf"), width = 8, height = 5.73)
draw()
dev.off()
