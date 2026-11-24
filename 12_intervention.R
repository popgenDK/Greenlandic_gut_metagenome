#!/usr/bin/env Rscript

# ===== Inputs and within-library normalization
source("utils/abundance_transforms.R")
CI_calculation <- function(beta, se) {
  rbind(beta - qnorm(0.975) * se, beta + qnorm(0.975) * se)
}
idmap_df <- readRDS("kraken_taxon_idmap.rds") # mapping list of taxonomy ID and species name
krak_prof.projGR_SIM.S.list <- readRDS("selected_species_list.rds")
sim_sam_info <- readRDS("SIM_sample_info.rds") # SIM intervention cohort, sample information
sim_abun_df_S_raw <- readRDS("SIM_abundance_raw.rds") # SIM intervention cohort, gut bacteria species abundance estimated by Kraken2
sim_abun_df_S_mwas <- as.data.frame(sim_abun_df_S_raw[, grepl(".bracken_num$", colnames(sim_abun_df_S_raw))])
rownames(sim_abun_df_S_mwas) <- paste("taxid_", sim_abun_df_S_raw$taxonomy_id, sep="")
colnames(sim_abun_df_S_mwas) <- sub(".[KPCOFGS]\\d*.bracken_num", "", colnames(sim_abun_df_S_mwas))
sim_abun_df_S_mwas <- sim_abun_df_S_mwas[, sim_sam_info$fastqID]
sim_abun_df_S_mwas_frac <- as.data.frame(mapply("/", sim_abun_df_S_mwas, colSums(sim_abun_df_S_mwas)))
rownames(sim_abun_df_S_mwas_frac) <-rownames(sim_abun_df_S_mwas)

sim_abun_df_S_mwas_frac_filt <- sim_abun_df_S_mwas_frac[krak_prof.projGR_SIM.S.list, sim_sam_info$fastqID]
sim_abun_df_S_mwas_frac_filt_clr <- CLRnorm(sim_abun_df_S_mwas_frac_filt, adds=ifelse(any(sim_abun_df_S_mwas_frac_filt == 0), min(sim_abun_df_S_mwas_frac_filt[sim_abun_df_S_mwas_frac_filt>0]/10), 0))

# Align pre/post observations by participant
sim_sam_info <- subset(sim_sam_info, intervent_stage %in% c("V2", "V3", "V4", "V5"))
sim_sam_info <- sim_sam_info[order(sim_sam_info$sample_ID), ]
visits <- split(as.character(sim_sam_info$sample_ID), sim_sam_info$intervent_stage)
stopifnot(length(visits) == 4, !anyDuplicated(visits$V2),
          all(vapply(visits, identical, logical(1), visits$V2)))

# ===== relative abundance changes of B. longum (taxid_216816) in before- and after-diet
sem_u_func <- function(x){mean(x) + sd(x)/sqrt(length(x))}
sem_l_func <- function(x){mean(x) - sd(x)/sqrt(length(x))}


target_bac <- "taxid_216816"
target_bacname <- sub("s__", "", idmap_df[target_bac, "TAXNAME"])

bac_abun_vector <- unlist(sim_abun_df_S_mwas_frac_filt[target_bac, ])

GL_before_SI <- bac_abun_vector[sim_sam_info$fastqID[sim_sam_info$SI == 1 & ((sim_sam_info$first_diet == "GL" & sim_sam_info$intervent_stage == "V2") | (sim_sam_info$first_diet == "DK" & sim_sam_info$intervent_stage == "V4"))]]*100
GL_after_SI <- bac_abun_vector[sim_sam_info$fastqID[sim_sam_info$SI == 1 & ((sim_sam_info$first_diet == "GL" & sim_sam_info$intervent_stage == "V3") | (sim_sam_info$first_diet == "DK" & sim_sam_info$intervent_stage == "V5"))]]*100
DK_before_SI <- bac_abun_vector[sim_sam_info$fastqID[sim_sam_info$SI == 1 & ((sim_sam_info$first_diet == "DK" & sim_sam_info$intervent_stage == "V2") | (sim_sam_info$first_diet == "GL" & sim_sam_info$intervent_stage == "V4"))]]*100
DK_after_SI <- bac_abun_vector[sim_sam_info$fastqID[sim_sam_info$SI == 1 & ((sim_sam_info$first_diet == "DK" & sim_sam_info$intervent_stage == "V3") | (sim_sam_info$first_diet == "GL" & sim_sam_info$intervent_stage == "V5"))]]*100
GL_before_noSI <- bac_abun_vector[sim_sam_info$fastqID[sim_sam_info$SI == 0 & ((sim_sam_info$first_diet == "GL" & sim_sam_info$intervent_stage == "V2") | (sim_sam_info$first_diet == "DK" & sim_sam_info$intervent_stage == "V4"))]]*100
GL_after_noSI <- bac_abun_vector[sim_sam_info$fastqID[sim_sam_info$SI == 0 & ((sim_sam_info$first_diet == "GL" & sim_sam_info$intervent_stage == "V3") | (sim_sam_info$first_diet == "DK" & sim_sam_info$intervent_stage == "V5"))]]*100
DK_before_noSI <- bac_abun_vector[sim_sam_info$fastqID[sim_sam_info$SI == 0 & ((sim_sam_info$first_diet == "DK" & sim_sam_info$intervent_stage == "V2") | (sim_sam_info$first_diet == "GL" & sim_sam_info$intervent_stage == "V4"))]]*100
DK_after_noSI <- bac_abun_vector[sim_sam_info$fastqID[sim_sam_info$SI == 0 & ((sim_sam_info$first_diet == "DK" & sim_sam_info$intervent_stage == "V3") | (sim_sam_info$first_diet == "GL" & sim_sam_info$intervent_stage == "V5"))]]*100

log2(mean(GL_after_SI)/mean(GL_before_SI))
log2(mean(DK_after_SI)/mean(DK_before_SI))


grp_GL_SI <- list(Before=GL_before_SI, After=GL_after_SI)
grp_DK_SI <- list(Before=DK_before_SI, After=DK_after_SI)
grp_GL_noSI <- list(Before=GL_before_noSI, After=GL_after_noSI)
grp_DK_noSI <- list(Before=DK_before_noSI, After=DK_after_noSI)
length(grp_GL_SI$Before)
length(grp_GL_noSI$Before)
length(grp_DK_SI$Before)
length(grp_DK_noSI$Before)

yrange <- range(c(0, sapply(grp_GL_SI, mean), sapply(grp_GL_SI, sem_u_func), sapply(grp_DK_SI, mean), sapply(grp_DK_SI, sem_u_func), sapply(grp_GL_noSI, mean), sapply(grp_GL_noSI, sem_u_func), sapply(grp_DK_noSI, mean), sapply(grp_DK_noSI, sem_u_func)))*1.2

collist <- c("#9FC9DC", "#D8A657", "#06d6a0","#118ab2")

png("intervention_longum.png", width = 1080, height = 1080, res = 300)
par(mar = c(3, 3, 2, 2), mgp = c(1.5,0.6,0))
gbp1 <- gplots::barplot2(
    sapply(grp_GL_SI, mean), col = "transparent", ylim = yrange, border = "transparent", space = c(0, 0), xaxt = "n", xaxs="i", xlim = c(0.4, 1.6), 
    plot.ci = TRUE, ci.u = sapply(grp_GL_SI, sem_u_func), ci.l = sapply(grp_GL_SI, sem_l_func),
    las = 1, cex.axis = 1, ylab = "Relative abundance (%)", cex.lab = 1.5,
    ci.color = collist[1], ci.lwd = 3, ci.width = 0.1, ci.lty = 1
)
gbp2 <- gplots::barplot2(
    sapply(grp_DK_SI, mean), col = "transparent", ylim = yrange, border = "transparent", space = c(0, 0), xaxt = "n", xaxs="i", yaxt = "n",
    plot.ci = TRUE, ci.u = sapply(grp_DK_SI, sem_u_func), ci.l = sapply(grp_DK_SI, sem_l_func), add = TRUE,
    ci.color = collist[2], ci.lwd = 3, ci.width = 0.1, ci.lty = 1
)
gbp3 <- gplots::barplot2(
    sapply(grp_GL_noSI, mean), col = "transparent", ylim = yrange, border = "transparent", space = c(0, 0), xaxt = "n", xaxs="i", yaxt = "n",
    plot.ci = TRUE, ci.u = sapply(grp_GL_noSI, sem_u_func), ci.l = sapply(grp_GL_noSI, sem_l_func), add = TRUE,
    ci.color = collist[1], ci.lwd = 3, ci.width = 0.1, ci.lty = 1
)
gbp4 <- gplots::barplot2(
    sapply(grp_DK_noSI, mean), col = "transparent", ylim = yrange, border = "transparent", space = c(0, 0), xaxt = "n", xaxs="i", yaxt = "n",
    plot.ci = TRUE, ci.u = sapply(grp_DK_noSI, sem_u_func), ci.l = sapply(grp_DK_noSI, sem_l_func), add = TRUE,
    ci.color = collist[2], ci.lwd = 3, ci.width = 0.1, ci.lty = 1
)
points(c(gbp1), sapply(grp_GL_SI, mean), pch = 16, cex = 1, col = collist[1])
lines(c(gbp1), sapply(grp_GL_SI, mean), lwd = 3, col = collist[1], lty = 1)
points(c(gbp2), sapply(grp_DK_SI, mean), pch = 16, cex = 1, col = collist[2])
lines(c(gbp2), sapply(grp_DK_SI, mean), lwd = 3, col = collist[2], lty = 1)
points(c(gbp3), sapply(grp_GL_noSI, mean), pch = 16, cex = 1, col = collist[1])
lines(c(gbp3), sapply(grp_GL_noSI, mean), lwd = 3, col = collist[1], lty = 6)
points(c(gbp4), sapply(grp_DK_noSI, mean), pch = 16, cex = 1, col = collist[2])
lines(c(gbp4), sapply(grp_DK_noSI, mean), lwd = 3, col = collist[2], lty = 6)
lines(c(0, max(gbp2)+gbp2[1]/2), c(0, 0), lwd = 2)
axis(1, c(gbp1+gbp2)/2, labels = c("Before", "After"), lwd = 0.5, lwd.ticks = 0.8, cex.axis = 1, padj = 0)
text(sum(gbp1+gbp2)/4, y = -max(yrange)/9, "Intervention", cex = 1.5, xpd = TRUE)
legend("topleft", 
       legend = c("Western", "Traditional", "SI", "Non-SI"), pch = c(15, 15, NA, NA),
       lty = c(NA, NA, 1, 6),
       col = c(collist[2:1], "black", "black"),
       pt.cex = 1, cex = 0.8, lwd = 2, bty = "n", inset=c(0.05, 0))
dev.off()
intervention_df_covar <- data.frame(
    subject = c(sim_sam_info$sample_ID[sim_sam_info$intervent_stage=="V3"], sim_sam_info$sample_ID[sim_sam_info$intervent_stage=="V5"]),
    arm = factor(paste0("first_", c(sim_sam_info$first_diet[sim_sam_info$intervent_stage=="V3"], sim_sam_info$first_diet[sim_sam_info$intervent_stage=="V5"])), ordered = FALSE),
    period = factor(ifelse(c(sim_sam_info$intervent_stage[sim_sam_info$intervent_stage=="V3"], sim_sam_info$intervent_stage[sim_sam_info$intervent_stage=="V5"])=="V3", "first", "second"), ordered = FALSE),
    SI = c(sim_sam_info$SI[sim_sam_info$intervent_stage=="V3"], sim_sam_info$SI[sim_sam_info$intervent_stage=="V5"]),
    treatment = factor(c(sim_sam_info$first_diet[sim_sam_info$intervent_stage=="V3"], ifelse(sim_sam_info$first_diet[sim_sam_info$intervent_stage=="V5"]=="GL", "DK", "GL")), ordered = FALSE)
)
intervention_df_covar$treatment_geno <- paste(intervention_df_covar$treatment, ifelse(intervention_df_covar$SI==1, "SI", "WT"), sep = "_")

intervention_analysis <- do.call("rbind", lapply(krak_prof.projGR_SIM.S.list, function(target_bac){
    intervention_df_run <- cbind(intervention_df_covar, 
        data.frame(
        baseline = c(unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$intervent_stage=="V2"]]), unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$intervent_stage=="V4"]]))*100,
        bac = c(unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$intervent_stage=="V3"]]), unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$intervent_stage=="V5"]]))*100,
        baseline_clr = c(unlist(sim_abun_df_S_mwas_frac_filt_clr[target_bac, sim_sam_info$fastqID[sim_sam_info$intervent_stage=="V2"]]), unlist(sim_abun_df_S_mwas_frac_filt_clr[target_bac, sim_sam_info$fastqID[sim_sam_info$intervent_stage=="V4"]])),
        bac_clr = c(unlist(sim_abun_df_S_mwas_frac_filt_clr[target_bac, sim_sam_info$fastqID[sim_sam_info$intervent_stage=="V3"]]), unlist(sim_abun_df_S_mwas_frac_filt_clr[target_bac, sim_sam_info$fastqID[sim_sam_info$intervent_stage=="V5"]]))
        )
    )
    model_int <- lm(bac_clr ~ -1+ offset(baseline_clr) +treatment_geno + arm+period,data=intervention_df_run) # treatment_geno should be before the other (dummy) varibale so that R won't drop the level in it
    model_int_raw <- lm(bac ~ -1+ offset(baseline) +treatment_geno + arm+period,data=intervention_df_run) # treatment_geno should be before the other (dummy) varibale so that R won't drop the level in it

    model_int_coef <- setNames(as.data.frame(coefficients(summary(model_int))), c("beta", "se", "tvalue", "pvalue"))
    model_int_coef$item <- rownames(model_int_coef)
    model_int_coef$species <- sub("s__", "", idmap_df[target_bac, "TAXNAME"])
    model_int_coef$taxid <- sub("taxid_", "", target_bac)

    model_int_coef$SI_DK_before_mean <- mean(c(unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 1 & sim_sam_info$intervent_stage=="V2" & sim_sam_info$first_diet == "DK"]]), unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 1 & sim_sam_info$intervent_stage=="V4" & sim_sam_info$first_diet == "GL"]])))
    model_int_coef$SI_DK_after_mean <- mean(c(unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 1 & sim_sam_info$intervent_stage=="V3" & sim_sam_info$first_diet == "DK"]]), unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 1 & sim_sam_info$intervent_stage=="V5" & sim_sam_info$first_diet == "GL"]])))
    model_int_coef$SI_GL_before_mean <- mean(c(unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 1 & sim_sam_info$intervent_stage=="V2" & sim_sam_info$first_diet == "GL"]]), unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 1 & sim_sam_info$intervent_stage=="V4" & sim_sam_info$first_diet == "DK"]])))
    model_int_coef$SI_GL_after_mean <- mean(c(unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 1 & sim_sam_info$intervent_stage=="V3" & sim_sam_info$first_diet == "GL"]]), unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 1 & sim_sam_info$intervent_stage=="V5" & sim_sam_info$first_diet == "DK"]])))

    model_int_coef$noSI_DK_before_mean <- mean(c(unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 0 & sim_sam_info$intervent_stage=="V2" & sim_sam_info$first_diet == "DK"]]), unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 0 & sim_sam_info$intervent_stage=="V4" & sim_sam_info$first_diet == "GL"]])))
    model_int_coef$noSI_DK_after_mean <- mean(c(unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 0 & sim_sam_info$intervent_stage=="V3" & sim_sam_info$first_diet == "DK"]]), unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 0 & sim_sam_info$intervent_stage=="V5" & sim_sam_info$first_diet == "GL"]])))
    model_int_coef$noSI_GL_before_mean <- mean(c(unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 0 & sim_sam_info$intervent_stage=="V2" & sim_sam_info$first_diet == "GL"]]), unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 0 & sim_sam_info$intervent_stage=="V4" & sim_sam_info$first_diet == "DK"]])))
    model_int_coef$noSI_GL_after_mean <- mean(c(unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 0 & sim_sam_info$intervent_stage=="V3" & sim_sam_info$first_diet == "GL"]]), unlist(sim_abun_df_S_mwas_frac_filt[target_bac, sim_sam_info$fastqID[sim_sam_info$SI == 0 & sim_sam_info$intervent_stage=="V5" & sim_sam_info$first_diet == "DK"]])))

    model_int_coef[, c("beta_raw", "se_raw", "tvalue_raw", "pvalue_raw")] <- setNames(as.data.frame(coefficients(summary(model_int_raw))), c("beta_raw", "se_raw", "tvalue_raw", "pvalue_raw"))

    return(model_int_coef[, c("species", "item", "beta", "se", "pvalue", "SI_DK_before_mean", "SI_DK_after_mean", "SI_GL_before_mean", "SI_GL_after_mean", "noSI_DK_before_mean", "noSI_DK_after_mean", "noSI_GL_before_mean", "noSI_GL_after_mean", "taxid", "tvalue", "beta_raw", "se_raw", "tvalue_raw", "pvalue_raw")])
}))



write.table(intervention_analysis, "intervention_models.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# ===== forest plot of multiple Bifidobacteria species abundance change after intervention
target_taxid <- c("2922857", "1689", "158787", "1685", "28026", "1683", "216816", "1686", "1681", "1680", "2985571")

collist <- c("#9FC9DC", "#D8A657", "#06d6a0","#118ab2")

dk_si <- intervention_analysis[intervention_analysis$item == "treatment_genoDK_SI", ]
dk_si <- dk_si[match(target_taxid, dk_si$taxid), ]
dk_si[, c("ci.l", "ci.u")] <- as.data.frame(t(CI_calculation(dk_si$beta, dk_si$se)))
dk_si <- dk_si[nrow(dk_si):1, ]
gl_si <- intervention_analysis[intervention_analysis$item == "treatment_genoGL_SI", ]
gl_si <- gl_si[match(target_taxid, gl_si$taxid), ]
gl_si[, c("ci.l", "ci.u")] <- as.data.frame(t(CI_calculation(gl_si$beta, gl_si$se)))
gl_si <- gl_si[nrow(gl_si):1, ]
dk_nosi <- intervention_analysis[intervention_analysis$item == "treatment_genoDK_WT", ]
dk_nosi <- dk_nosi[match(target_taxid, dk_nosi$taxid), ]
dk_nosi[, c("ci.l", "ci.u")] <- as.data.frame(t(CI_calculation(dk_nosi$beta, dk_nosi$se)))
dk_nosi <- dk_nosi[nrow(dk_nosi):1, ]
gl_nosi <- intervention_analysis[intervention_analysis$item == "treatment_genoGL_WT", ]
gl_nosi <- gl_nosi[match(target_taxid, gl_nosi$taxid), ]
gl_nosi[, c("ci.l", "ci.u")] <- as.data.frame(t(CI_calculation(gl_nosi$beta, gl_nosi$se)))
gl_nosi <- gl_nosi[nrow(gl_nosi):1, ]


xrange <- range(c(dk_si$ci.l, dk_si$ci.u, gl_si$ci.l, gl_si$ci.u, dk_nosi$ci.l, dk_nosi$ci.u, gl_nosi$ci.l, gl_nosi$ci.u))*0.95
spe_mid_pos <- 1:length(target_taxid)-0.5
rect_h <- 0.1
rect_offset <- 0.07
png("intervention_forest.png", width = 1080, height = 1080, res = 300)
par(mar = c(2.5, 8, 2, 0.5), mgp = c(1, 0.15, 0), tcl = -0.2)
plot(0, 0, xlim = xrange, ylim = c(0, length(target_taxid)), bty = "n", yaxt = "n", col = "transparent", xlab = "", ylab = "", cex.axis = 1, yaxs = "i")
rect(dk_si$ci.l, spe_mid_pos + 4.2*rect_offset - rect_h/2, dk_si$ci.u, spe_mid_pos + 4.2*rect_offset + rect_h/2, col = collist[2], border = collist[2])
points(dk_si$beta, spe_mid_pos + 4.2*rect_offset, pch = 16, col = "black", bg = "white", cex = 0.6)
rect(gl_si$ci.l, spe_mid_pos + 1.8*rect_offset - rect_h/2, gl_si$ci.u, spe_mid_pos + 1.8*rect_offset + rect_h/2, col = collist[1], border = collist[1])
points(gl_si$beta, spe_mid_pos + 1.8*rect_offset, pch = 16, col = "black", bg = "white", cex = 0.6)

rect(dk_nosi$ci.l, spe_mid_pos - 1.8*rect_offset - rect_h/2, dk_nosi$ci.u, spe_mid_pos - 1.8*rect_offset + rect_h/2, col = NA, lwd = 1.2, border = collist[2])
points(dk_nosi$beta, spe_mid_pos - 1.8*rect_offset, pch = 21, col = "black", bg = "white", cex = 0.6)
rect(gl_nosi$ci.l, spe_mid_pos - 4.2*rect_offset - rect_h/2, gl_nosi$ci.u, spe_mid_pos - 4.2*rect_offset + rect_h/2, col = NA, lwd = 1.2, border = collist[1])
points(gl_nosi$beta, spe_mid_pos - 4.2*rect_offset, pch = 21, col = "black", bg = "white", cex = 0.6)
abline(v=0, lwd = 1, lty = 4)
text(xrange[1]*1.1, spe_mid_pos, sub("Bifidobacterium", "B. ", dk_si$species), font = 3, cex = 0.8, xpd = TRUE, adj = 1)
abline(h = 1:length(target_taxid), lty = 4, lwd = 1, col = "#999999")
legend("bottomleft", legend = c("Western", "Traditional"), col = c(collist[2:1]), xpd = TRUE, bty = "n", pch = 15, pt.cex = 1, cex = 0.7, x.intersp = 0.6, y.intersp = 0.8, inset = c(-0.40, -0.1))
legend("bottomleft", legend = c("SI", "Non-SI"), col = "Black", xpd = TRUE, bty = "n", pch = c(16, 21), lwd = c(1, 1), lty = c(0, 0), pt.cex = 1, cex = 0.7, x.intersp = -0.05, y.intersp = 0.8, inset = c(-0.75, -0.1))

title(main=bquote("Impact of diet on bifidobacteria species"), adj = 1, line = 0.5, cex.main = 1, font =2)
text(0, -1.2, labels = bquote(beta[CLR] %+-% "CI(95%)"), xpd = TRUE, cex = 1)

dev.off()
