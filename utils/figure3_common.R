# Shared data, genotype-group colours and helpers for Figure 3B (α-diversity) and 3C (β-diversity),
# figure3.01_shannon.R and figure3.02_beta_diversity.R.

# ====================================
# ===== Inputs
# ====================================
metadata <- readRDS("metadata.rds")
# The sample information of all 684 samples: fastqID, Project ("GR" population survey, "SIM" intervention
# study), plot_category (genotype group)
diversity <- readRDS("diversity.rds")
# Shannon diversity and the weighted UniFrac PCoA of all 684 samples, from 06_diversity.R
shannon <- diversity$shannon
pcoa <- diversity$pcoa
# PCoA axis signs are arbitrary: orient PCo1 so the SI group lies to the right of 0, as in the figure
si_ids <- metadata$fastqID[metadata$plot_category == "SINP"]
if (mean(pcoa$vectors[si_ids, 1]) < 0) pcoa$vectors[, 1] <- -pcoa$vectors[, 1]

# ====================================
# ===== Genotype groups and cohorts
# ====================================
# Group order and names as in the figure: Ref, SI, LCT
groups     <- c("SIP_LP", "SINP", "SIP_LNP")
group_col  <- c(SIP_LP = "#59a14f", SINP = "#e15759", SIP_LNP = "#4e79a7")
group_name <- c(SIP_LP = expression(Ref[grp]), SINP = expression(SI[grp]), SIP_LNP = expression(LCT[grp]))

meta_of <- function(ids, col) metadata[[col]][match(ids, metadata$fastqID)]
grp_of  <- function(ids) meta_of(ids, "plot_category")
is_sim  <- function(ids) meta_of(ids, "Project") == "SIM"       # intervention study, drawn as triangles

# ====================================
# ===== Helpers
# ====================================
# Points on the `level` contour of a bivariate normal fitted to (x, y)
ellipse_norm_points <- function(x, y, level = 0.8, n = 200) {
  mu <- c(mean(x), mean(y))
  r  <- sqrt(qchisq(level, df = 2))
  t  <- seq(0, 2 * pi, length.out = n)
  pts <- (cbind(cos(t), sin(t)) * r) %*% chol(cov(cbind(x, y)))
  list(x = pts[, 1] + mu[1], y = pts[, 2] + mu[2])
}

# Save a plot function as transparent PNG and PDF (white background unless pdf_bg is given)
save_plot <- function(prefix, fun, width = 3.6, height = 3.6, res = 300, pdf_bg = "white") {
  png(paste0(prefix, ".png"), width = width, height = height, units = "in", res = res, bg = "transparent")
  fun(); invisible(dev.off())
  pdf(paste0(prefix, ".pdf"), width = width, height = height, bg = pdf_bg)
  fun(); invisible(dev.off())
}

# Separate keys: genotype groups, the cohort point types, and the intervention study ("Enhanced") alone
save_group_key <- function(prefix) {
  png(paste0(prefix, ".png"), width = 1, height = 0.9, units = "in", res = 300, bg = "transparent")
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", legend = group_name[groups], col = group_col[groups], pch = 15,
         pt.cex = 1.6, cex = 1.1, x.intersp = 0.7, y.intersp = 1, bty = "n")
  invisible(dev.off())
}
save_cohort_key <- function(prefix) {
  png(paste0(prefix, ".png"), width = 2.0, height = 0.6, units = "in", res = 300, bg = "transparent")
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", legend = c("Health survey", "SIM"), pch = c(16, 17), pt.cex = c(0.8, 1.2),
         col = "grey25", cex = 1.0, x.intersp = 0.8, y.intersp = 1, bty = "n")
  invisible(dev.off())
}
save_enhanced_key <- function(prefix) {
  png(paste0(prefix, ".png"), width = 1.4, height = 0.35, units = "in", res = 300, bg = "transparent")
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("left", legend = "Enhanced", pch = 17, pt.cex = 1.2, col = "grey25", cex = 1.0, x.intersp = 0.8, bty = "n")
  invisible(dev.off())
}
