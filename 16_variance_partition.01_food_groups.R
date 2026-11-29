#!/usr/bin/env Rscript

# Figure 6A: variance explained per species by each food group and by ancestry, in three ways.
# For each species, adjusted R2 (%) of linear models:
#   Total                       = the group alone
#   Given ancestry              = food groups: R2adj(group + ancestry) - R2adj(ancestry)
#   Given ancestry + covariates = food groups: R2adj(group + ancestry + cov) - R2adj(ancestry + cov)
#   Given diet                  = ancestry: R2adj(ancestry + all food groups) - R2adj(all food groups)
#   Given diet + covariates     = ancestry: R2adj(ancestry + all food groups + cov) - R2adj(all food groups + cov)
# cov = urbanicity (Nuuk / town / rural settlement), BMI, age, SI and sex; the other food groups are not
# in a food group's models. 8 food groups (46 food items), n = 586.
# Also written (not plotted): the unique part of every group, R2adj(full model) - R2adj(full model
# without the group).
#
# Rscript 16_variance_partition.01_food_groups.R           species (Figure 6A)
# Rscript 16_variance_partition.01_food_groups.R pathway   MetaCyc pathways instead of species

source("utils/variance_partition.R")

args <- commandArgs(trailingOnly = TRUE)
out <- "variance_partition_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: Inputs and predictor groups
# ====================================
d <- read_variance_inputs()
meta <- d$meta
Y <- d$abund
sfx <- ""
if (length(args) && args[1] == "pathway") {
  Y <- read_pathways(meta)
  sfx <- "_pathway"
}
cat("n =", nrow(Y), " responses:", ncol(Y), "\n")

foodPred <- d$pred[!d$pred$group %in% c("Ancestry", "Sex", "Age", "BMI", "unused"), ]
diet <- unique(foodPred$group)
groups <- c(lapply(setNames(diet, diet), function(g) meta[, foodPred$variable[foodPred$group == g], drop = FALSE]),
            list(Ancestry = meta[, "INUadmix", drop = FALSE],
                 SI = meta[, "SI", drop = FALSE],
                 Sex = meta[, "sex", drop = FALSE],
                 Age = meta[, "age", drop = FALSE],
                 BMI = meta[, "bmi", drop = FALSE],
                 Urbanicity = model.matrix(~ location_type, meta)[, -1]))
nm <- names(groups)
anc <- "Ancestry"
R2 <- function(s) adj_r2(Y, bind_groups(groups, s), per = TRUE)

# ====================================
# ===== Step: Total, conditional and unique R2adj per response
# ====================================
full <- R2(nm)
total <- sapply(nm, R2)
unique <- sapply(nm, function(g) full - R2(setdiff(nm, g)))
givenAnc <- sapply(diet, function(g) R2(c(g, anc)) - total[, anc])
givenDiet <- R2(c(anc, diet)) - R2(diet)
covs <- c("Urbanicity", "BMI", "Age", "SI", "Sex")
ancCov <- R2(c(anc, covs))
givenAncCov <- sapply(diet, function(g) R2(c(g, anc, covs)) - ancCov)
givenDietCov <- R2(c(anc, diet, covs)) - R2(c(diet, covs))

showGroups <- c(diet, anc)
parts <- lapply(setNames(showGroups, showGroups), function(g) {
  if (g == anc) list(Total = total[, g], "Given diet" = givenDiet, "Given diet + covariates" = givenDietCov)
  else list(Total = total[, g], "Given ancestry" = givenAnc[, g], "Given ancestry + covariates" = givenAncCov[, g])
})
uniq <- data.frame(group = nm, unique_mean = round(colMeans(unique), 3), unique_median = round(apply(unique, 2, median), 3))
print(uniq, row.names = FALSE)
write.table(uniq, file.path(out, paste0("fig6A_unique_means", sfx, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
summ <- do.call(rbind, lapply(names(parts), function(g) {
  x <- parts[[g]]
  data.frame(group = g, part = names(x), median = sapply(x, median), mean = sapply(x, mean), row.names = NULL)
}))
print(summ, digits = 3)
cat("full model, mean R2adj:", round(mean(full), 2), "%\n")
write.table(transform(summ, median = round(median, 3), mean = round(mean, 3)),
            file.path(out, paste0("fig6A_food_groups_means", sfx, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
perResp <- data.frame(response = colnames(Y), check.names = FALSE,
                      do.call(cbind, lapply(names(parts), function(g)
                        setNames(as.data.frame(parts[[g]]), paste(g, names(parts[[g]]), sep = ": ")))))
write.table(perResp, file.path(out, paste0("fig6A_food_groups_per_response", sfx, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ====================================
# ===== Step: Violins (y axis cut at -1.5 to 7.5 %)
# ====================================
ylimT <- c(-1.5, 7.5)
cat("values outside", ylimT, ":", sum(sapply(parts, function(x) sum(sapply(x, function(v) sum(v < ylimT[1] | v > ylimT[2]))))), "\n")
partCols <- c(Total = "#2C6E9E", "Given ancestry" = "#E3A35B", "Given ancestry + covariates" = "#B39DD0",
              "Given diet" = "#8FBF6A", "Given diet + covariates" = "#D6C9E8")
legLabs <- c(Total = "Total (group alone)", "Given ancestry" = "Given ancestry",
             "Given ancestry + covariates" = "Food groups: given ancestry,\nurbanicity, BMI, age, SI, sex",
             "Given diet" = "Given diet (all food groups)",
             "Given diet + covariates" = "Ancestry: given diet,\nurbanicity, BMI, age, SI, sex")
violin <- function(x, at, col, halfWidth) {
  dens <- density(x, from = min(x), to = max(x), n = 256)
  w <- dens$y / max(dens$y) * halfWidth
  polygon(c(at - w, rev(at + w)), c(dens$x, rev(dens$x)), col = col, border = "grey25", lwd = 0.6)
}
draw <- function() {
  par(mar = c(2.6, 2.7, 0.4, 0.4), mgp = c(1.7, 0.3, 0), tcl = -0.3, las = 1, cex = 1.35)
  k <- length(showGroups)
  plot(NA, xlim = c(0.5, k + 0.5), ylim = ylimT, xaxs = "i", yaxs = "i", xaxt = "n", xlab = "", ylab = "")
  abline(h = 0, col = "grey60")
  abline(v = seq(1.5, k - 0.5), col = "grey90")
  set.seed(1)
  for (i in seq_len(k)) {
    x <- parts[[i]]
    slot <- 0.84 / length(x)
    for (j in seq_along(x)) {
      v <- x[[j]]
      at <- i - 0.42 + slot * (j - 0.5)
      violin(v, at, partCols[names(x)[j]], halfWidth = slot * 0.46)
      points(at + runif(length(v), -slot * 0.15, slot * 0.15), v, pch = 16, cex = 0.25, col = rgb(0, 0, 0, 0.3))
      segments(at - slot * 0.32, mean(v), at + slot * 0.32, mean(v), col = "red", lwd = 3)
    }
  }
  mtext(expression("Adjusted" ~ R^2 ~ "(%)"), side = 2, line = 0.95, las = 0, cex = 1.15 * 1.35)
  labs <- c("Traditional diet (meat&fish)" = "Traditional\ndiet", "Other meat&fish" = "Other\nmeat&fish",
            "Fast food" = "Fast\nfood", "Fruits and Vegetables" = "Fruits and\nvegetables")
  labs <- ifelse(showGroups %in% names(labs), labs[showGroups], showGroups)
  text(seq_len(k), ylimT[1] - 0.06, labs, adj = c(0.5, 1), xpd = TRUE, font = 2, cex = 0.92)
}
# The legend as its own plot (transparent png and pdf), so it can be placed freely
drawLegend <- function() {
  par(mar = c(0, 0, 0, 0), cex = 1.35)
  plot.new()
  legend("topleft", ncol = 1, legend = legLabs, fill = partCols[names(legLabs)], border = "grey25", bty = "n",
         y.intersp = 1.6, cex = 0.9)
}
png(file.path(out, paste0("fig6A_food_groups", sfx, ".png")), width = 1800, height = 820, res = 150)
draw()
dev.off()
pdf(file.path(out, paste0("fig6A_food_groups", sfx, ".pdf")), width = 12, height = 5.47)
draw()
dev.off()
png(file.path(out, paste0("fig6A_food_groups_legend", sfx, ".png")), width = 600, height = 560, res = 150, bg = "transparent")
drawLegend()
dev.off()
pdf(file.path(out, paste0("fig6A_food_groups_legend", sfx, ".pdf")), width = 4, height = 3.73)
drawLegend()
dev.off()
