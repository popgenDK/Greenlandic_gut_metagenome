#!/usr/bin/env Rscript

# Figure S10: unique and shared variance for species (A), MetaCyc pathways (B) and weighted UniFrac (C)
# side by side on a common y axis, and one table with every piece of each bar, the totals and the
# permutation p-values of the unique parts.
# Needs the three runs of 16_variance_partition.03_unique_shared.R (species, pathway, unifrac).
#
# Rscript 16_variance_partition.05_combined.R

source("utils/variance_partition.R")

out <- "variance_partition_results"
resp <- c(Species = "species", Pathways = "pathway", UniFrac = "unifrac")
nm <- c("Diet", "Ancestry", "Location", "SI", "Sex/age/BMI")
k <- length(nm)

# ====================================
# ===== Step: Read the fractions and tests
# ====================================
fr <- lapply(resp, function(r) read.delim(file.path(out, paste0("unique_shared_fractions_", r, ".tsv")), stringsAsFactors = FALSE))
tests <- lapply(resp, function(r) read.delim(file.path(out, paste0("unique_shared_tests_", r, ".tsv")), stringsAsFactors = FALSE))
M <- lapply(fr, group_parts, nm = nm)

# ====================================
# ===== Step: Three panels and a legend
# ====================================
cols <- c("#5B6C8F", "#7A9A50", "#6BAED6", "#D9822B", "#C2A83E", "#B8BEC4", "#8B6BB5", "#D9CCEA")
ymax <- 4.5
ymin <- min(sapply(M, function(m) min(colSums(pmin(m, 0))))) * 1.3
ylabs <- list(expression("Mean" ~ R[adj]^2 ~ "(% of species)"),
              expression("Mean" ~ R[adj]^2 ~ "(% of pathways)"),
              expression(R[adj]^2 ~ "(% of UniFrac variation)"))
titles <- c("A  Species", "B  Pathways", "C  UniFrac")
drawLegend <- function(cex = 1.25) {
  lab <- c("Unique", "Shared with:", "Diet", "Ancestry", "Urbanicity (Nuuk/town/settlement)", "SI", "Sex+age+BMI",
           "Shared by >2 groups:", "Diet + ancestry + urbanicity", "Other combinations")
  col <- c(cols[1], NA, cols[2:6], NA, cols[7:8])
  legend("topleft", legend = lab, fill = ifelse(is.na(col), NA, col), border = ifelse(is.na(col), NA, "white"),
         text.font = ifelse(is.na(col), 2, 1), bty = "n", cex = cex, y.intersp = 1.15, xpd = TRUE)
}
drawAll <- function(withLegend = TRUE) {
  if (withLegend) layout(matrix(1:4, 1), widths = c(1, 1, 1, 0.78)) else layout(matrix(1:3, 1))
  par(oma = c(0, 0.4, 0, 0))
  for (i in seq_along(M)) {
    m <- M[[i]]
    par(mar = c(6.2, 4.3, 2.6, 0.8), mgp = c(2.4, 0.5, 0), tcl = -0.3, las = 1, cex.axis = 1.35)
    bp <- barplot(pmax(m, 0), col = cols, border = "white", ylim = c(ymin, ymax), names.arg = rep("", k),
                  space = 0.2, axes = FALSE)
    barplot(pmin(m, 0), col = cols, border = "white", add = TRUE, axes = FALSE, names.arg = rep("", k), space = 0.2)
    axis(2, at = 0:floor(ymax))
    mtext(ylabs[[i]], side = 2, line = 2.3, las = 0, cex = 1.05)
    abline(h = 0, col = "grey30")
    text(bp + 0.15, par("usr")[3] - 0.08, show_name(nm), srt = 35, adj = c(1, 1), xpd = TRUE, cex = 1.35, font = 2)
    mtext(titles[i], side = 3, line = 0.6, adj = 0, cex = 1.15, font = 2)
  }
  if (!withLegend) return(invisible())
  par(mar = c(0, 0, 2.6, 0))
  plot.new()
  drawLegend()
}
png(file.path(out, "figS10_unique_shared_combined.png"), width = 2400, height = 1000, res = 150)
drawAll()
dev.off()
pdf(file.path(out, "figS10_unique_shared_combined.pdf"), width = 16, height = 6.67)
drawAll()
dev.off()
# The three panels without the legend, and the legend as its own plot, so it can be placed freely
png(file.path(out, "figS10_unique_shared_panels.png"), width = 1900, height = 1000, res = 150)
drawAll(withLegend = FALSE)
dev.off()
pdf(file.path(out, "figS10_unique_shared_panels.pdf"), width = 12.67, height = 6.67)
drawAll(withLegend = FALSE)
dev.off()
png(file.path(out, "figS10_unique_shared_legend.png"), width = 640, height = 440, res = 150, bg = "transparent")
par(mar = c(0, 0, 0, 0))
plot.new()
drawLegend(1.2)
dev.off()
pdf(file.path(out, "figS10_unique_shared_legend.pdf"), width = 4.27, height = 2.93)
par(mar = c(0, 0, 0, 0))
plot.new()
drawLegend(1.2)
dev.off()

# ====================================
# ===== Step: Joint table (the pieces of every bar)
# ====================================
tab <- do.call(rbind, lapply(names(resp), function(r) {
  m <- M[[r]]
  p <- setNames(tests[[r]]$p, tests[[r]]$group)[nm]
  x <- data.frame(response = r, group = show_name(nm), total = colSums(m), t(m), p = unname(p),
                  full_model = sum(fr[[r]]$adjR2_percent), check.names = FALSE)
  for (g in nm) x[nm == g, paste("Shared with", g)] <- NA   # a group does not share with itself
  x
}))
names(tab) <- sub("^Shared with (.*)$", "shared_with_\\1", names(tab))
names(tab)[names(tab) == "Shared by diet + ancestry + urbanicity"] <- "shared_diet_ancestry_urbanicity"
names(tab)[names(tab) == "Shared by >2, other combinations"] <- "shared_other_gt2"
names(tab) <- sub("Location", "Urbanicity", sub("Sex/age/BMI", "Sex+age+BMI", names(tab)))
num <- sapply(tab, is.numeric) & names(tab) != "p"
tab[num] <- lapply(tab[num], round, 2)
print(tab, row.names = FALSE)
write.table(tab, file.path(out, "figS10_unique_shared_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
