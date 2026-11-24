#!/usr/bin/env Rscript

# ===== Inputs and documented genotype contrasts
source("utils/abundance_transforms.R")
metadata <- readRDS("metadata.rds") # all sample information
pathways <- as.data.frame(readRDS("pathway_abundance.rds"))
groups <- c("SIP_LP", "SINP", "SIP_LNP")
g <- factor(metadata$plot_category, groups)
stopifnot(!anyNA(g), !anyDuplicated(metadata$fastqID), all(table(g) > 0))
metadata$SINP <- as.integer(g == "SINP")
metadata$SIP_LNP <- as.integer(g == "SIP_LNP")
rownames(metadata) <- metadata$fastqID

# ===== Filter pathway according to their community-level abundance
keep <- !grepl("UNMAPPED|UNINTEGRATED|UNGROUPED|[|]", pathways$pathway)
x <- as.matrix(pathways[keep, metadata$fastqID, drop = FALSE])
rownames(x) <- pathways$pathway[keep]
detected <- function(x, group) rowSums(x[, g == group, drop = FALSE] > 0)
x <- x[detected(x, "SINP") >= 10 & detected(x, "SIP_LNP") >= 0.1 * sum(g == "SIP_LNP") &
       detected(x, "SIP_LP") >= 0.1 * sum(g == "SIP_LP"), , drop = FALSE]
clr <- CLRnorm(x, adds = min(x[x > 0]) / 10)
Y <- t(apply(clr, 1, qtrans))

# ===== community-level pathway comparison among genotype groups
fit_pathways <- function(Y, formula) {
  fits <- variancePartition::fitVarPartModel(Y, formula, metadata)
  partial <- as.data.frame(variancePartition::extractVarPart(fits, parallel = FALSE))
  results <- do.call(rbind, lapply(rownames(Y), function(pathway) {
    b <- coef(summary(fits[[pathway]]))[-1, , drop = FALSE]
    data.frame(pathway, covariate = rownames(b), effect = b[, 1], se = b[, 2], t.value = b[, 3],
               p.value = b[, 4], variance_partition = as.numeric(partial[pathway, rownames(b)]),
               row.names = NULL)
  }))
  results$fdr <- p.adjust(results$p.value, method = "BH")
  list(fits = fits, results = results[order(results$fdr), ])
}
primary <- fit_pathways(Y, ~ age + sex + SINP + SIP_LNP)
supplementary <- fit_pathways(Y, ~ SINP + SIP_LNP + age + sex + geno_PC1 + geno_PC2)

# comparison of Sum of stratified abundance among genotype groups
stratified <- grepl("[|]", pathways$pathway) & !grepl("UNMAPPED|UNINTEGRATED|UNGROUPED", pathways$pathway)
strata <- pathways[stratified, , drop = FALSE]
pathway_ids <- vapply(stringr::str_split(strata$pathway, ": ", n = 2), `[`, character(1), 1)
summed <- rowsum(as.matrix(strata[, metadata$fastqID, drop = FALSE]), pathway_ids, reorder = FALSE)
summed <- summed[detected(summed, "SINP") >= 10 & detected(summed, "SIP_LNP") >= 0.1 * sum(g == "SIP_LNP") &
                 detected(summed, "SIP_LP") >= 0.1 * sum(g == "SIP_LP"), , drop = FALSE]
summed_qt <- t(apply(CLRnorm(summed, adds = min(summed[summed > 0]) / 10), 1, qtrans))
stratified_fit <- fit_pathways(summed_qt, ~ SINP + SIP_LNP + age + sex + geno_PC1 + geno_PC2)

# Species-adjusted community-level pathway comparison
taxa <- c(Bifidobacterium_longum = "taxid_216816", Bifidobacteirum_breve = "taxid_1685",
          Bifidobacterium_adolescentis = "taxid_1680", Megasphaera_elsdenii = "taxid_907",
          Phocaeicola_vulgatus = "taxid_821")
abundance <- as.matrix(readRDS("abundance.rds"))
clr_species <- CLRnorm(abundance, adds = if (any(abundance == 0)) min(abundance[abundance > 0]) / 10 else 0)
metadata <- cbind(metadata, setNames(as.data.frame(t(clr_species[taxa, metadata$fastqID, drop = FALSE])), names(taxa)))
species_adjusted <- fit_pathways(Y, ~ age + sex + SINP + SIP_LNP + Bifidobacterium_longum +
                                    Bifidobacteirum_breve + Bifidobacterium_adolescentis +
                                    Megasphaera_elsdenii + Phocaeicola_vulgatus)
saveRDS(list(primary = primary, supplementary = supplementary, stratified = stratified_fit,
             species_adjusted = species_adjusted), "pathway_models.rds")
write.csv(supplementary$results, "pathway_associations.csv", row.names = FALSE)

# ===== drafted pathway plot for those in the manuscript
pathway_dt.metacyc.GR_SIM <- as.data.frame(readRDS("pathway_dt.metacyc.GR_SIM.rds"))
pathway_dt.metacyc.spe_idmap <- readRDS("pathway_species_idmap.rds")
cmap_new <- readRDS("pathway_species_colors.rds")
rownames(cmap_new) <- cmap_new$mwas_name
metadata_gwas.GR_SIM <- metadata
group1_all <- metadata$fastqID[g == "SIP_LP"]
group2_all <- metadata$fastqID[g == "SINP"]
group3_all <- metadata$fastqID[g == "SIP_LNP"]
geno_col_vector <- setNames(c("#59a14f", "#e15759", "#4e79a7"), groups)
genogrp_col_vector <- c(Ref_grp = "#59a14f", SI_grp = "#e15759", LCT_grp = "#4e79a7")
geno_genogrp_names <- c(Ref_grp = expression(Ref[grp]), SI_grp = expression(SI[grp]), LCT_grp = expression(LCT[grp]))
new_col_list <- Polychrome::createPalette(60, c("#ff00ff", "#ffff00", "#00ffff"))
listed_mwas <- character()
CI_calculation <- function(beta, se) c(beta - qnorm(0.975) * se, beta + qnorm(0.975) * se)
pathway_association <- reshape(supplementary$results[, c("pathway", "covariate", "effect", "se")],
                               idvar = "pathway", timevar = "covariate", direction = "wide")
rownames(pathway_association) <- pathway_association$pathway

run_pdf_figure_nonstratified <- function(pathway_name, pwy_title, figpath = "pathway.svg", standalone=TRUE, title_bg="transparent", title_fg="black", plot_bg="white", total_col="grey60"){
pathway_name_short <- strsplit(pathway_name, ":")[[1]][1]
pathway_rows_incomp <- pathway_dt.metacyc.GR_SIM[grep(paste0("^", gsub("([()&;-])", "\\\\\\1", pathway_name), "$"), pathway_dt.metacyc.GR_SIM$pathway), c("pathway", metadata_gwas.GR_SIM$fastqID)]
pathway_rows_incomp_mean <- cbind(group1_all_mean=rowMeans(pathway_rows_incomp[, group1_all]), group2_all_mean=rowMeans(pathway_rows_incomp[, group2_all]), group3_all_mean=rowMeans(pathway_rows_incomp[, group3_all]))
sem_fun <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
pathway_rows_incomp_sem <- c(group1_all_sem = sem_fun(unlist(pathway_rows_incomp[1, group1_all])),
                             group2_all_sem = sem_fun(unlist(pathway_rows_incomp[1, group2_all])),
                             group3_all_sem = sem_fun(unlist(pathway_rows_incomp[1, group3_all])))

coef_df <- setNames(as.data.frame(t(cbind(CI_calculation(pathway_association[pathway_name, "effect.SINP"], pathway_association[pathway_name, "se.SINP"]), CI_calculation(pathway_association[pathway_name, "effect.SIP_LNP"], pathway_association[pathway_name, "se.SIP_LNP"])))), c("ci_low", "ci_up"))
coef_df$beta <- c(pathway_association[pathway_name, "effect.SINP"], pathway_association[pathway_name, "effect.SIP_LNP"])
coef_df$geno_grp <- c("SI_grp", "LCT_grp")

if (standalone) {
    svg(figpath, width=5.8, height=6.3)
    layout(rbind(matrix(rep(1, 24), nrow=8), matrix(rep(2, 9), nrow=3)))
}
par(mar = c(4, 13, 2, 2), mgp = c(8, 1, 0), bg = plot_bg)
bardf <- pathway_rows_incomp_mean                       # Use the community total only
rownames(bardf)[1] <- "Unstratified"
yrange <- c(0, max(bardf[1, ] + pathway_rows_incomp_sem)) * 1.2
bp <- gplots::barplot2(bardf[1, ], col = total_col, xaxt="n", yaxt = "n", cex.axis=2, las=1, ylab="Abundance (CPM)", cex.lab=4, ylim = yrange,
                       plot.ci = TRUE,
                       ci.l = bardf[1, ] - pathway_rows_incomp_sem,
                       ci.u = bardf[1, ] + pathway_rows_incomp_sem,
                       ci.lwd = 2)
title(main=pwy_title, cex.main = 4, line = -3, col.main = title_fg)
yaxts <- pretty(c(0, max(bardf[1, ] + pathway_rows_incomp_sem)), 2)
yaxts <- yaxts[yaxts < yrange[2]]
axis(2, at = yaxts, labels = FALSE)
text(-0, yaxts, labels = yaxts, cex = 3, srt = 20, xpd = TRUE, adj = c(1, 0.5))
text(bp, -yrange[2]/12, labels=geno_genogrp_names[c("Ref_grp", "SI_grp", "LCT_grp")], cex=3, xpd=TRUE)
par(mar=c(8,12,0.2,2), mgp = c(2,2,0), bg = plot_bg)
xrange <- range(c(pmin(0, coef_df$ci_low), pmax(0, coef_df$ci_up)))
plot(1,1, xlim=xrange,type='n', bty='n', yaxt='n', ylab='', ylim=c(0.5,2.2), cex.lab = 3, cex.axis = 3, xlab="")
mtext(bquote(beta["CLR, SD"] ~"(95%CI)"), side = 1, line = 7, cex = 2.7)
h <- 0.25
abline(v=0, lty=2, lwd = 2)
abline(h=1:2, lty=3, col='#444444', lwd = 2)
rect(coef_df$ci_low, 2:1-h, coef_df$ci_up, 2:1+h, col=genogrp_col_vector[coef_df$geno_grp[1:2]])
points(coef_df$beta, 2:1, bg='black', pch=19, cex = 4)
axis(2, at=2:1, labels = geno_genogrp_names[coef_df$geno_grp[1:2]], las=2, tick=F, col.ticks = 2:3, line=-1.6, cex.axis = 4)
if (standalone) dev.off()
}

run_pdf_figure_stack_strat <- function(pathway_name, pwy_title, figpath = "pathway.svg", standalone=TRUE, title_bg="transparent", title_fg="black", plot_bg="white"){
pathway_name_short <- strsplit(pathway_name, ":")[[1]][1]
pathway_rows <- pathway_dt.metacyc.GR_SIM[grep(paste0("^", gsub("([()&;-])", "\\\\\\1", pathway_name), "\\|"), pathway_dt.metacyc.GR_SIM$pathway), c("pathway", metadata_gwas.GR_SIM$fastqID)]
pathway_rows$species <- sub(".*\\|", "", pathway_rows$pathway)
sample_names <- metadata_gwas.GR_SIM$fastqID
rownames(pathway_rows) <- pathway_rows$species
pathway_rows$species <- NULL
pathway_rows$pathway <- NULL
pathway_rows_mean <- cbind(group1_all_mean=rowMeans(pathway_rows[, group1_all]), group2_all_mean=rowMeans(pathway_rows[, group2_all]), group3_all_mean=rowMeans(pathway_rows[, group3_all]))
pathway_rows_mean <- pathway_rows_mean[order(rowMeans(pathway_rows), decreasing = TRUE), , drop = FALSE]
rownames(pathway_rows_mean) <- ifelse(sub(".*s__", "s__", rownames(pathway_rows_mean)) %in% pathway_dt.metacyc.spe_idmap$TAXNAME, pathway_dt.metacyc.spe_idmap$mwas_name[match(sub(".*s__", "s__", rownames(pathway_rows_mean)), pathway_dt.metacyc.spe_idmap$TAXNAME)], rownames(pathway_rows_mean))
sp_rows    <- setdiff(rownames(pathway_rows_mean), "unclassified")
top_sp     <- sp_rows[seq_len(min(8, length(sp_rows)))]
other_sp   <- setdiff(sp_rows, top_sp)
pathway_rows_mean <- rbind(
    pathway_rows_mean[top_sp, , drop = FALSE],
    if (length(other_sp) > 0) rbind(Others = colSums(pathway_rows_mean[other_sp, , drop = FALSE])),
    if ("unclassified" %in% rownames(pathway_rows_mean)) pathway_rows_mean["unclassified", , drop = FALSE]
)
 
set.seed(999)
cmap <- data.frame(mwas_name=rownames(pathway_rows_mean), species=pathway_dt.metacyc.spe_idmap$TAXNAME[match(rownames(pathway_rows_mean), pathway_dt.metacyc.spe_idmap$mwas_name)], color=sample(new_col_list, dim(pathway_rows_mean)[1]))
cmap$color <- ifelse(is.na(cmap_new[cmap$mwas_name, "color"]), cmap$color, cmap_new[cmap$mwas_name, "color"])
cmap[cmap$mwas_name == "Others", "species"] <- "Other_species"
cmap[cmap$mwas_name == "unclassified", "species"] <- "unclassified"
cmap[cmap$mwas_name == "Unclassified", "species"] <- "Unclassified"
cmap[cmap$mwas_name == "unclassified", "color"] <- "#9e9e9e"
cmap <- rbind(cmap, cmap_new[!cmap_new$mwas_name %in% cmap$mwas_name, colnames(cmap)])
rownames(cmap) <- cmap$mwas_name
cmap_new <<- cmap
coef_df <- setNames(as.data.frame(t(cbind(CI_calculation(pathway_association[pathway_name, "effect.SINP"], pathway_association[pathway_name, "se.SINP"]), CI_calculation(pathway_association[pathway_name, "effect.SIP_LNP"], pathway_association[pathway_name, "se.SIP_LNP"])))), c("ci_low", "ci_up"))
coef_df$beta <- c(pathway_association[pathway_name, "effect.SINP"], pathway_association[pathway_name, "effect.SIP_LNP"])
coef_df$geno_grp <- c("SI_grp", "LCT_grp")
listed_mwas <<- unique(c(listed_mwas, rownames(pathway_rows_mean)))
 
if (standalone) {
    svg(figpath, width=5.8, height=6.3)
    layout(rbind(matrix(rep(1, 24), nrow=8), matrix(rep(2, 9), nrow=3)))
}
par(mar = c(4, 13, 2, 3), mgp = c(8, 1, 0), bg = plot_bg)
bardf <- pathway_rows_mean # Sum of stratified abundance

yrange <- c(0, max(colSums(bardf)))*1.2
bp <- barplot(bardf, col = cmap$color[match(rownames(bardf), cmap$mwas_name)], xaxt="n", yaxt = "n", cex.axis=2, las=1, ylab="Abundance (CPM)", cex.lab=4, ylim = yrange)
title(main=pwy_title, cex.main = 4, line = -3, col.main = title_fg)
yaxts <- pretty(c(0, max(colSums(bardf))), 2)
yaxts <- yaxts[yaxts < yrange[2]]
axis(2, at = yaxts, labels = FALSE)
text(-0, yaxts, labels = yaxts, cex = 3, srt = 20, xpd = TRUE, adj = c(1, 0.5))
text(bp, -yrange[2]/12, labels=geno_genogrp_names[c("Ref_grp", "SI_grp", "LCT_grp")], cex=3, xpd=TRUE)
par(mar=c(8,12,0.2,3), mgp = c(2,2,0), bg = plot_bg)
xrange <- range(c(pmin(0, coef_df$ci_low), pmax(0, coef_df$ci_up)))
plot(1,1, xlim=xrange,type='n', bty='n', yaxt='n', ylab='', ylim=c(0.5,2.2), cex.lab = 3, cex.axis = 3, xlab="")
mtext(bquote(beta["CLR, SD"] ~"(95%CI)"), side = 1, line = 7, cex = 3)
h <- 0.25
abline(v=0, lty=2, lwd = 2)
abline(h=1:2, lty=3, col='#444444', lwd = 2)
rect(coef_df$ci_low, 2:1-h, coef_df$ci_up, 2:1+h, col=genogrp_col_vector[coef_df$geno_grp[1:2]])
points(coef_df$beta, 2:1, bg='black', pch=19, cex = 4)
axis(2, at=2:1, labels = geno_genogrp_names[coef_df$geno_grp[1:2]], las=2, tick=F, col.ticks = 2:3, line=-1.6, cex.axis = 4)

if (standalone) dev.off()
}
run_pdf_figure_stack_strat("FUCCAT-PWY: fucose degradation","FUCCAT-PWY", figpath = "pathway_FUCCAT-PWY_species.svg", title_fg="#d98603")
run_pdf_figure_nonstratified("PWY-5384: sucrose degradation IV (sucrose phosphorylase)","PWY-5384", figpath = "pathway_PWY-5384_total.svg", title_fg=adjustcolor("#058b3c", 1), total_col=geno_col_vector[c("SIP_LP", "SINP", "SIP_LNP")])
run_pdf_figure_nonstratified("PWY-621: sucrose degradation III (sucrose invertase)","PWY-621", figpath = "pathway_PWY-621_total.svg", title_fg=adjustcolor("#fe0805", 1), total_col=geno_col_vector[c("SIP_LP", "SINP", "SIP_LNP")])
run_pdf_figure_nonstratified("PWY-7345: superpathway of anaerobic sucrose degradation","PWY-7345", figpath = "pathway_PWY-7345_total.svg", title_fg=adjustcolor("#5e03fd", 1), total_col=geno_col_vector[c("SIP_LP", "SINP", "SIP_LNP")])
run_pdf_figure_nonstratified("GLYCOLYSIS: glycolysis I (from glucose 6-phosphate)","GLYCOLYSIS", figpath = "pathway_GLYCOLYSIS_total.svg", total_col=geno_col_vector[c("SIP_LP", "SINP", "SIP_LNP")])
run_pdf_figure_nonstratified("PWY-5484: glycolysis II (from fructose 6-phosphate)","PWY-5484", figpath = "pathway_PWY-5484_total.svg", total_col=geno_col_vector[c("SIP_LP", "SINP", "SIP_LNP")])
run_pdf_figure_nonstratified("P124-PWY: Bifidobacterium shunt","P124-PWY", figpath = "pathway_P124-PWY_total.svg", title_fg=adjustcolor("#0954f3", 1), total_col=geno_col_vector[c("SIP_LP", "SINP", "SIP_LNP")])
run_pdf_figure_nonstratified("P41-PWY: pyruvate fermentation to acetate and (S)-lactate I","P41-PWY", figpath = "pathway_P41-PWY_total.svg", title_fg=adjustcolor("#d98603", 1), total_col=geno_col_vector[c("SIP_LP", "SINP", "SIP_LNP")])
run_pdf_figure_nonstratified("PWY-5100: pyruvate fermentation to acetate and lactate II","PWY-5100", figpath = "pathway_PWY-5100_total.svg", title_fg=adjustcolor("#d98603", 1), total_col=geno_col_vector[c("SIP_LP", "SINP", "SIP_LNP")])
run_pdf_figure_stack_strat("PWY-5384: sucrose degradation IV (sucrose phosphorylase)","PWY-5384", figpath = "pathway_PWY-5384_species.svg", title_fg=adjustcolor("#058b3c", 1))
run_pdf_figure_stack_strat("PWY-621: sucrose degradation III (sucrose invertase)","PWY-621", figpath = "pathway_PWY-621_species.svg", title_fg=adjustcolor("#fe0805", 1))
run_pdf_figure_stack_strat("PWY-7345: superpathway of anaerobic sucrose degradation","PWY-7345", figpath = "pathway_PWY-7345_species.svg", title_fg=adjustcolor("#5e03fd", 1))
run_pdf_figure_stack_strat("GLYCOLYSIS: glycolysis I (from glucose 6-phosphate)","GLYCOLYSIS", figpath = "pathway_GLYCOLYSIS_species.svg")
run_pdf_figure_stack_strat("PWY-5484: glycolysis II (from fructose 6-phosphate)","PWY-5484", figpath = "pathway_PWY-5484_species.svg")
run_pdf_figure_stack_strat("P124-PWY: Bifidobacterium shunt","P124-PWY", figpath = "pathway_P124-PWY_species.svg", title_fg=adjustcolor("#0954f3", 1))
run_pdf_figure_stack_strat("P41-PWY: pyruvate fermentation to acetate and (S)-lactate I","P41-PWY", figpath = "pathway_P41-PWY_species.svg", title_fg=adjustcolor("#d98603", 1))
run_pdf_figure_stack_strat("PWY-5100: pyruvate fermentation to acetate and lactate II","PWY-5100", figpath = "pathway_PWY-5100_species.svg", title_fg=adjustcolor("#d98603", 1))
