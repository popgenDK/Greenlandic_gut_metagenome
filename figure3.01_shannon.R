#!/usr/bin/env Rscript

# Figure 3B: α-diversity. Shannon diversity per genotype group (Ref, SI, LCT): boxplot with every
# sample on top; samples from the intervention study as triangles, population survey as circles.
# No y-axis title (slide text).
#
# Rscript figure3.01_shannon.R

source("utils/figure3_common.R")

out <- "figure3_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: Shannon diversity per sample and group
# ====================================
d <- data.frame(id = names(shannon), shannon = unname(shannon))
d <- d[d$id %in% metadata$fastqID, ]
d$grp <- factor(grp_of(d$id), levels = groups)
d$sim <- is_sim(d$id)
print(aggregate(shannon ~ grp, d, function(x) c(n = length(x), median = median(x), mean = mean(x))))

# ====================================
# ===== Step: Boxplot
# ====================================
plot_shannon <- function() {
  par(mar = c(1.7, 2.3, 0.3, 0.3), mgp = c(2.2, 0.5, 0), tcl = -0.25, las = 1)
  boxplot(shannon ~ grp, data = d, col = group_col[groups], outline = FALSE,
          names = rep("", 3), xlab = "", ylab = "",
          ylim = range(d$shannon), boxwex = 0.65, lwd = 0.8, cex.lab = 1.2)
  set.seed(1)
  x <- as.integer(d$grp) + runif(nrow(d), -0.25, 0.25)
  # circles and triangles of similar size; the intervention study drawn last so it is on top
  points(x[!d$sim], d$shannon[!d$sim], pch = 16, cex = 0.55, col = adjustcolor("black", 0.55))
  points(x[d$sim],  d$shannon[d$sim],  pch = 17, cex = 0.65, col = adjustcolor("black", 0.85))
  axis(1, at = 1:3, labels = group_name[groups], tick = FALSE, line = -0.3, cex.axis = 1.1)
}
save_plot(file.path(out, "fig3B_shannon"), plot_shannon)
