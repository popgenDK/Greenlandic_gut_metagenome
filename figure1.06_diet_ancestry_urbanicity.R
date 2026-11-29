#!/usr/bin/env Rscript

# Figure 1F, left and middle: traditional diet (% of energy intake; the participants with diet data)
# and Inuit ancestry proportion (%) in the capital, towns and rural settlements. Top: group means ±
# SEM with every individual; bottom: the effect (β, 95% CI) of town and settlement compared with the
# capital, from lm(y ~ urbanicity + age + sex).
#
# Rscript figure1.06_diet_ancestry_urbanicity.R
# R packages: ggplot2

source("utils/figure1_urbanicity.R")

out <- "figure1_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: Traditional diet by urbanicity
# ====================================
diet <- group_panel("traditional_epct", "Traditional diet (% kcal)", seq(0, 80, 20), c(0, 80),
                    "β ± CI(95%) (% kcal)", c(-2.5, 11), c(0, 5, 10))
save_stack(file.path(out, "fig1F_diet"), diet$top, diet$bot)

# ====================================
# ===== Step: Inuit ancestry by urbanicity
# ====================================
metadata$inu <- metadata$INUadmix * 100
anc <- group_panel("inu", "Inuit ancestry (%)", seq(0, 100, 25), c(0, 102),
                   "β ± CI(95%) (% ancestry)", c(-5, 40), c(0, 10, 20, 30))
save_stack(file.path(out, "fig1F_ancestry"), anc$top, anc$bot)

# ====================================
# ===== Step: Group means and effects
# ====================================
res <- rbind(data.frame(trait = "traditional_epct", merge(diet$s, diet$f, all.x = TRUE)),
             data.frame(trait = "inuit_ancestry_pct", merge(anc$s, anc$f, all.x = TRUE)))
print(res, row.names = FALSE, digits = 3)
write.table(res, file.path(out, "fig1F_urbanicity_effects.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
