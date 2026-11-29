#!/usr/bin/env Rscript

# Figure 1D: weighted UniFrac PCoA coloured by the relative abundance (log10) of B. longum (PCo1 vs
# PCo2) and S. copri (PCo3 vs PCo4); the colour key is a separate image shared by both panels.
# Also the r2 between each of the 12 top species and PCo1-4 (squared Pearson correlation with
# log10(% + 0.001)). The same PCoA coloured by each of the 12 species is Figure S1B (figureS1.01_pcoa_all_species.R).
#
# Rscript figure1.04_pcoa_species.R
# R packages: ggplot2

source("utils/figure1_urbanicity.R")

out <- "figure1_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: r2 between species abundance and PCo1-4
# ====================================
logab <- function(taxid) log10(as.numeric(abundance[paste0("taxid_", taxid), ]) * 100 + 1e-3)
r <- cor(sapply(sp, logab), pcoa$vectors[, 1:4])
r2 <- data.frame(species = names(sp), round(r^2, 2),
                 sign = apply(sign(r), 1, function(s) paste(ifelse(s > 0, "+", "-"), collapse = "")))
colnames(r2)[2:5] <- paste0("PCo", 1:4)
print(r2, row.names = FALSE)
write.table(r2, file.path(out, "fig1D_r2_species_pcoa.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ====================================
# ===== Step: B. longum and S. copri panels and the colour key
# ====================================
p_longum <- pcoa_panel(sp[["B. longum"]], 1, 2) + scale_x_continuous(breaks = c(-0.4, 0, 0.4))
p_copri  <- pcoa_panel(sp[["S. copri"]], 3, 4) + scale_x_continuous(breaks = c(-0.4, -0.2, 0))
save_plot(file.path(out, "fig1D_pcoa_longum"), p_longum + nokey)
save_plot(file.path(out, "fig1D_pcoa_copri"), p_copri + nokey)
save_key(file.path(out, "fig1D_pcoa_key"), p_longum, "guide-box-right")
