#!/usr/bin/env Rscript

# Figure 6C (species) and Figure S10 (pathways, UniFrac): unique and shared variance of five predictor
# groups, diet (46 food items), Inuit ancestry, urbanicity (Nuuk / town / rural settlement), SI genotype,
# and sex + age + BMI; n = 586, whole community.
# All 31 fractions come from the adjusted R2 of every subset of the five groups by inclusion-exclusion
# (utils/variance_partition.R). Each unique fraction is tested by permutation (partial RDA, 999
# permutations). Each bar is a group's total R2adj, split into its unique part, the parts shared with
# exactly one other group, the part shared by diet + ancestry + urbanicity, and other overlaps of more
# than two groups; small negative overlaps are drawn below zero.
#
# Rscript 16_variance_partition.03_unique_shared.R            species (Figure 6C)
# Rscript 16_variance_partition.03_unique_shared.R pathway    MetaCyc pathways (Figure S10)
# Rscript 16_variance_partition.03_unique_shared.R unifrac    weighted UniFrac (Figure S10)

source("utils/variance_partition.R")

args <- commandArgs(trailingOnly = TRUE)
response <- if (length(args)) args[1] else "species"
stopifnot(response %in% c("species", "pathway", "unifrac"))
out <- "variance_partition_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: Inputs and predictor groups
# ====================================
d <- read_variance_inputs()
meta <- d$meta
Y <- switch(response, species = d$abund, pathway = read_pathways(meta), unifrac = read_unifrac_axes(meta))
ylabExpr <- switch(response,
                   species = expression("Mean" ~ R[adj]^2 ~ "(% of all bacteria)"),
                   pathway = expression("Mean" ~ R[adj]^2 ~ "(% of all pathways)"),
                   unifrac = expression(R[adj]^2 ~ "(% of UniFrac variation)"))
cat(response, ": n =", nrow(Y), " responses:", ncol(Y), "\n")
groups <- full_model_groups(meta, d$foods)
nm <- names(groups)

# ====================================
# ===== Step: All 31 fractions and permutation tests of the unique fractions
# ====================================
fr <- all_fractions(Y, groups)
fr <- fr[order(fr$n_groups, -fr$adjR2_percent), ]
write.table(transform(fr, adjR2_percent = round(adjR2_percent, 4)),
            file.path(out, paste0("unique_shared_fractions_", response, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
m <- group_parts(fr, nm)
print(round(m, 3))

pv <- unique_fraction_tests(Y, groups)
tests <- data.frame(group = nm, total_adjR2_percent = round(colSums(m), 4),
                    unique_adjR2_percent = round(m["Unique", ], 4), p = pv)
print(tests, row.names = FALSE)
write.table(tests, file.path(out, paste0("unique_shared_tests_", response, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

# ====================================
# ===== Step: Stacked bars
# ====================================
cols <- c("#5B6C8F", "#7A9A50", "#6BAED6", "#D9822B", "#C2A83E", "#B8BEC4", "#8B6BB5", "#D9CCEA")
legendGroup <- sub("^Urbanicity$", "Urbanicity (Nuuk/town/rural)", sub("Sex\\+", "sex+", show_name(nm)))
items <- c(list(Unique = cols[1], "Shared with:" = NA),
           setNames(as.list(cols[2:6]), legendGroup),
           list("Shared by >2 groups:" = NA, "Diet + ancestry + urbanicity" = cols[7], "Other combinations" = cols[8]))
draw <- function() {
  k <- length(nm)
  pos <- pmax(m, 0)
  neg <- pmin(m, 0)
  ymax <- ceiling(max(colSums(pos)) * 1.05 * 2) / 2 + 0.2
  par(mar = c(4.2, 2.6, 0.5, 0.6), mgp = c(1.35, 0.35, 0), tcl = -0.3, las = 1, cex = 1.05, cex.lab = 1.25, cex.axis = 1.1)
  ylim <- c(min(0, min(colSums(neg)) * 1.3), ymax)
  bp <- barplot(pos, col = cols, border = "white", ylim = ylim, names.arg = rep("", k), space = 0.2, axes = FALSE)
  mtext(ylabExpr, side = 2, line = 0.8, las = 0, cex = 1.25 * 1.05)
  axis(2, at = 0:floor(ylim[2]))
  barplot(neg, col = cols, border = "white", add = TRUE, axes = FALSE, names.arg = rep("", k), space = 0.2)
  abline(h = 0, col = "grey30")
  text(bp + 0.15, par("usr")[3] - 0.08, show_name(nm), srt = 25, adj = c(1, 1), xpd = TRUE, font = 2)
}
# The legend as its own plot (transparent png and pdf), so it can be placed freely
drawLegend <- function() {
  par(mar = c(0, 0, 0, 0), cex = 1.05)
  plot.new()
  isHead <- is.na(unlist(items))
  legend("topleft", legend = names(items), fill = ifelse(isHead, NA, unlist(items)),
         border = ifelse(isHead, NA, "white"), text.font = ifelse(isHead, 2, 1), bty = "n", cex = 0.95)
}
png(file.path(out, paste0("unique_shared_", response, ".png")), width = 825, height = 780, res = 150)
draw()
dev.off()
pdf(file.path(out, paste0("unique_shared_", response, ".pdf")), width = 5.5, height = 5.2)
draw()
dev.off()
png(file.path(out, "unique_shared_legend.png"), width = 560, height = 420, res = 150, bg = "transparent")
drawLegend()
dev.off()
pdf(file.path(out, "unique_shared_legend.pdf"), width = 3.73, height = 2.8)
drawLegend()
dev.off()
