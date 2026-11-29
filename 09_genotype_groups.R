#!/usr/bin/env Rscript

# ===== Inputs and four Bifidobacterium species
source("utils/abundance_transforms.R")
metadata <- readRDS("metadata.rds")  # all sample information including sex, age, bmi, etc.
abundance <- as.matrix(readRDS("abundance.rds")) # selected bacteria abundance in all individuals
taxa <- c(taxid_1685 = "B. breve", taxid_216816 = "B. longum",
          taxid_1680 = "B. adolescentis", taxid_1681 = "B. bifidum")
groups <- c("SIP_LP", "SINP", "SIP_LNP") # Ref, SI and LCT genotype groups (metadata$plot_category)
colors <- setNames(c("#59a14f", "#e15759", "#4e79a7"), groups)
labels <- expression(Ref[grp], SI[grp], LCT[grp])

# ===== CLR on the full selected matrix, then fit the four species on the CLR scale
stopifnot(!anyDuplicated(metadata$fastqID), all(metadata$fastqID %in% colnames(abundance)),
          all(names(taxa) %in% rownames(abundance)))
abundance_clr <- CLRnorm(abundance, adds = if (any(abundance == 0)) min(abundance[abundance > 0]) / 10 else 0)
metadata$plot_category <- factor(metadata$plot_category, levels = groups, ordered = FALSE)
abundance <- abundance[, metadata$fastqID, drop = FALSE]
results <- do.call(rbind, lapply(names(taxa), function(taxon) {
  spe_abun <- unname(abundance_clr[taxon, metadata$fastqID])
  fit <- lm(spe_abun ~ plot_category + age + sex + geno_PC1 + geno_PC2, data = metadata)
  beta <- coef(summary(fit))[paste0("plot_category", groups[-1]), , drop = FALSE]
  means <- tapply(abundance[taxon, ], metadata$plot_category, mean)
  data.frame(taxon, group = groups[-1], beta = beta[, 1], se = beta[, 2], p = beta[, 4],
             fold_change = unname(means[-1] / means[1]), row.names = NULL)
}))
results$ci.l <- results$beta - qnorm(0.975) * results$se
results$ci.u <- results$beta + qnorm(0.975) * results$se
write.csv(results, "genotype_groups.csv", row.names = FALSE)

# ===== Fig2 abundance and adjusted CLR effects
for (taxon in names(taxa)) {
  raw <- split(abundance[taxon, ] * 100, metadata$plot_category)
  means <- vapply(raw, mean, numeric(1))
  sem <- vapply(raw, function(x) sd(x) / sqrt(length(x)), numeric(1))
  effects <- results[results$taxon == taxon, ]
  png(paste0("genotype_groups_", taxon, ".png"), height = 960, width = 960, res = 320)
  layout(matrix(1:2), heights = c(0.66, 0.34))
  par(mar = c(1, 4, 3, 0), mgp = c(2, 0.6, 0), font.main = 1, cex.main = 1)
  at <- gplots::barplot2(means, ci.l = means - sem, ci.u = means + sem, plot.ci = TRUE,
                         col = colors, las = 1, names.arg = rep("", length(groups)))
  mtext(bquote(bold(italic(.(unname(taxa[taxon]))))), side = 3, cex = 1.6, line = 1)
  mtext("Relative abundance (%)", 2, line = 2.3, cex = 0.85, font = 2)
  axis(1, at = at, labels = labels, tick = FALSE, line = -0.6, cex.axis = 0.85)
  par(mar = c(3.2, 3.8, 0.2, 1))
  plot(1, 1, xlim = range(c(effects$ci.l, effects$ci.u, 0)), ylim = c(0.5, 2.5),
       type = "n", bty = "n", yaxt = "n", ylab = "", xlab = bquote(beta[CLR] %+-% "CI(95%)"))
  abline(v = 0, lty = 2)
  abline(h = 2:1, lty = 3, col = "gray")
  rect(effects$ci.l, 2:1 - 0.1, effects$ci.u, 2:1 + 0.1, col = colors[-1])
  points(effects$beta, 2:1, pch = 19)
  axis(2, at = 2:1, labels = labels[-1], las = 2, tick = FALSE, line = -0.5)
  dev.off()
}
