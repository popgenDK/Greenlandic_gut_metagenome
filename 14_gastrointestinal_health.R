#!/usr/bin/env Rscript

# ===== Inputs
metadata <- as.data.frame(readRDS("metadata.rds"))
questions <- readRDS("gastrointestinal_questions.rds")
description <- readRDS("gastrointestinal_question_labels.rds")
genotypes <- readRDS("gastrointestinal_genotypes.rds")
indvs <- as.data.frame(dplyr::left_join(genotypes, questions))
stopifnot(!anyDuplicated(indvs$GL_person_id), !anyDuplicated(metadata$GL_person_id))

# ===== Original genotype recoding and metadata for additional GR_SIM participants
rownames(indvs) <- indvs$GL_person_id
missing <- !metadata$GL_person_id %in% indvs$GL_person_id
new_ids <- as.character(metadata$GL_person_id[missing])
if (length(new_ids)) {
  indvs[new_ids, "GL_person_id"] <- new_ids
  indvs[new_ids, c("B18_age", "B18_sex", "PC1", "PC2")] <-
    metadata[missing, c("age", "sex", "geno_PC1", "geno_PC2")]
}
indvs$Q82 <- abs(indvs$Q82 - 2)
indvs$SIhom <- indvs$SI_alleles == "C/C"
indvs$LCT_intol <- indvs$LCT_alleles == "G/G"
indvs[metadata$GL_person_id, "SIhom"] <- metadata$SI == 2
indvs[metadata$GL_person_id, "LCT_intol"] <- metadata$LCT == 1
ii <- match(indvs$GL_person_id, metadata$GL_person_id)
indvs$bristolscale <- metadata$scale_value[ii]
indvs$poopfreq <- metadata$poop_freq[ii]

# ===== a draft output of gastrointestinal health analysis as shown in Supplementary Table
outcomes <- c("bristolscale", "poopfreq", "H06", "H08D", "H08F", "H08G", "H08H", "H08I", "Q82", "Q123")
variants <- c(SI = "SIhom", LCT = "LCT_intol")
fits <- setNames(lapply(outcomes, function(outcome) {
  family <- if (outcome == "Q82") "binomial" else "gaussian"
  lapply(variants, function(variant) {
    glm(reformulate(c(variant, "B18_age", "B18_sex", "PC1", "PC2"), outcome),
        data = indvs, family = family)
  })
}), outcomes)
results <- do.call(rbind, lapply(outcomes, function(outcome) {
  do.call(rbind, lapply(names(variants), function(geno) {
    fit <- fits[[outcome]][[geno]]
    b <- coef(summary(fit))[2, ]
    data.frame(outcome, geno, beta = b[1], se = b[2], p = b[4], N = nobs(fit),
               N_effect = sum(model.frame(fit)[[variants[[geno]]]]), row.names = NULL)
  }))
}))
labels <- c(bristolscale = "Bristol scale", poopfreq = "Gut motility",
            setNames(as.character(description$label), description$var))
results$label <- unname(labels[results$outcome])
saveRDS(fits, "gastrointestinal_models.rds")
write.table(results, "gastrointestinal_models.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# ===== Forest panel with 95% Wald intervals on the fitted model scales
pdf("gastrointestinal_forest.pdf", width = 8, height = 6)
par(mar = c(4, 15, 1, 1))
delta <- qnorm(0.975) * results$se
at <- match(results$outcome, rev(outcomes)) + ifelse(results$geno == "SI", 0.13, -0.13)
colors <- c(SI = "#e15759", LCT = "#4e79a7")
plot(0, 0, type = "n", xlim = range(c(0, results$beta - delta, results$beta + delta)),
     ylim = c(0.5, length(outcomes) + 0.8), yaxt = "n", ylab = "", xlab = "Effect (95% CI)")
axis(2, at = seq_along(outcomes), labels = labels[rev(outcomes)], las = 1, cex.axis = 0.7)
abline(v = 0, lty = 2)
segments(results$beta - delta, at, results$beta + delta, at, col = colors[results$geno], lwd = 2)
points(results$beta, at, col = colors[results$geno], pch = 16)
legend("bottomright", names(colors), col = colors, pch = 16, bty = "n")
dev.off()
