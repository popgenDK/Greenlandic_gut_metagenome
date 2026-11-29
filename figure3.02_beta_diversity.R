#!/usr/bin/env Rscript

# Figure 3C: β-diversity. PCoA of weighted UniFrac distances (PCo1 vs PCo2) of all 684 samples,
# coloured by genotype group; samples from the intervention study as triangles, population survey as
# circles. The 80% normal ellipses per group are a separate overlay of the same size and axis limits.
# Axis titles are slide text (the % explained are printed). The group and cohort keys are separate images
# (fig3_cohort_key: survey and SIM; fig3_enhanced_key: the intervention study only).
#
# Rscript figure3.02_beta_diversity.R
# R packages: colorspace

source("utils/figure3_common.R")

out <- "figure3_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: PCo1 and PCo2 per sample
# ====================================
v   <- pcoa$vectors[rownames(pcoa$vectors) %in% metadata$fastqID, 1:2]
exp <- pcoa$values$Relative_eig[1:2]
cat(sprintf("x: PCo1 (%.2f%%)  y: PCo2 (%.2f%%)\n", exp[1] * 100, exp[2] * 100))
grp <- grp_of(rownames(v))
sim <- is_sim(rownames(v))
ord <- order(grp == "SINP", sim)     # Ref and LCT first so the SI points are on top

# ====================================
# ===== Step: PCoA, ellipse overlay and keys
# ====================================
par_beta <- function() par(mar = c(1.7, 2.6, 0.3, 0.3), mgp = c(2.2, 0.5, 0), tcl = -0.25, las = 1)
plot_beta <- function() {
  par_beta()
  # SI points nearly opaque so they stand out on top of the others
  alpha <- ifelse(grp == "SINP", 0.95, 0.6)
  plot(v[ord, 1], v[ord, 2], col = mapply(adjustcolor, group_col[grp[ord]], alpha = alpha[ord]),
       pch = ifelse(sim, 17, 16)[ord], cex = 1.5 * ifelse(sim, 0.75, 0.6)[ord], lwd = 1.5,
       cex.lab = 1.2, cex.axis = 0.9, xlab = "", ylab = "", xaxt = "n")
  axis(1, at = c(-0.4, 0, 0.4), cex.axis = 0.9)
}
plot_ellipses <- function() {
  par_beta()
  plot(v[, 1], v[, 2], type = "n", axes = FALSE, xlab = "", ylab = "")
  for (g in groups) {
    e <- ellipse_norm_points(v[grp == g, 1], v[grp == g, 2], level = 0.8)
    polygon(e, border = colorspace::darken(group_col[g], 0.2), lwd = 1.2)
  }
}
save_plot(file.path(out, "fig3C_beta"), plot_beta)
save_plot(file.path(out, "fig3C_beta_ellipses"), plot_ellipses, pdf_bg = "transparent")
save_group_key(file.path(out, "fig3_group_key"))
save_cohort_key(file.path(out, "fig3_cohort_key"))
save_enhanced_key(file.path(out, "fig3_enhanced_key"))
