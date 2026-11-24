#!/usr/bin/env Rscript

source("utils/gemma_inputs.R")

covar_df <- as.data.frame(readRDS("Greenland_sample_information.rds")) # IDs, genotype and other sample information 

# Named list of traits. Each record includes iid (original .indvs order), RINT transformed trait data, grm and bfile for plink where LCT genotypes have been recoded as dominant.
archived <- readRDS("clinical_QT_REC_inputs.rds")
out <- "clinical"
dir.create(out, showWarnings = FALSE)
gemma_rec <- Sys.getenv("GEMMAREC")

# ===== the wrapper of gemma run for clinical traits
gemma_in_r <- function(y, covars, snps, model, userFolder, covar_df, inputs = archived) {
  stopifnot(model == "REC")
  input <- inputs[[y]]
  if (is.null(input)) stop("Missing archived QT/REC inputs for ", y)
  fam <- read.table(paste0(input$bfile, ".fam"), colClasses = "character")
  ids <- as.character(input$iid)
  stopifnot(!anyDuplicated(ids), identical(ids, fam[[2]]), length(input$qt) == length(ids),
            all(dim(input$grm) == length(ids)), all(ids %in% covar_df$particid))
  d <- covar_df[match(ids, covar_df$particid), , drop = FALSE]
  formula <- reformulate(covars, y)
  covs <- model.matrix(formula, model.frame(formula, data = d, na.action = na.pass))
  stopifnot(nrow(covs) == length(ids))

  dir.create(userFolder, showWarnings = FALSE, recursive = TRUE)
  prefix <- file.path(userFolder, "input")
  write_plain(snps, paste0(prefix, ".snps"))
  write_plain(input$qt, paste0(prefix, ".pheno"))
  write_plain(covs, paste0(prefix, ".covar"))
  write_plain(input$grm, paste0(prefix, ".grm"))

  args <- c("-bfile", input$bfile, "-model", "rec", "-minor", "-p", paste0(prefix, ".pheno"),
            "-c", paste0(prefix, ".covar"), "-k", paste0(prefix, ".grm"), "-snps", paste0(prefix, ".snps"),
            "-lmm", 3, "-maf", 0, "-miss", 1, "-r2", 1, "-outdir", userFolder, "-o", "result")
  log <- system2(gemma_rec, shQuote(args), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(log, "status"))) stop(paste(log, collapse = "\n"))
  writeLines(log, file.path(userFolder, "stdout.log"))
  result <- read.delim(file.path(userFolder, "result.assoc.txt"))
  stopifnot(nrow(result) == 1L, result$rs == snps)
  list(results = result, log = log, log2 = readLines(file.path(userFolder, "result.log.txt")),
       missing = colSums(is.na(covs)))
}

# Run GEMMA GWAS for actual traits
traits <- c("B18merged_bmi", "B18merged_FATPCT", "B18merged_waist", "B18merged_hip", "SAT", "VAT",
            "B18merged_TRIG", "B18merged_HDLC", "B18merged_LDLC", "B18merged_CHOL", "B18merged_PGLU0",
            "B18merged_PGLU120", "B18merged_INSU0", "B18merged_INSU120", "B18merged_HBA1C",
            "B18_ISI_matsuda", "B18merged_homair", "B18merged_btdiast", "B18merged_btsyst", "MAP", "PP",
            "B18merged_pulse", "OLINK_FABP2", "OLINK_CCL11", "OLINK_FGF_21_CVD", "OLINK_CCL25",
            "OLINK_LEP", "OLINK_VEGFD", "OLINK_ACE2", "OLINK_VSIG2", "OLINK_CCL28", "OLINK_IL1RL2",
            "OLINK_IL_18R1", "OLINK_FGF_5", "OLINK_PRSS8", "OLINK_IL_1ra", "OLINK_CCL3_CVD",
            "OLINK_CCL4", "OLINK_CCL17", "OLINK_CCL19", "OLINK_CCL20", "OLINK_CCL23")
# The complete combined Olink panel in the supplementary GEMMA script.
OlinkTrait_all <- c("OLINK_ACE2", "OLINK_ADA", "OLINK_ADAM_TS13", "OLINK_ADM", "OLINK_AGRP", "OLINK_AMBP", 
    "OLINK_ANGPT1", "OLINK_ARTN", "OLINK_AXIN1", "OLINK_Beta_NGF", "OLINK_BMP_6", "OLINK_BNP", "OLINK_BOC", 
    "OLINK_CA5A", "OLINK_CASP_8", "OLINK_CCL11", "OLINK_CCL17", "OLINK_CCL19", "OLINK_CCL20", "OLINK_CCL23", 
    "OLINK_CCL25", "OLINK_CCL28", "OLINK_CCL3_CVD", "OLINK_CCL4", "OLINK_CD244", "OLINK_CD4", "OLINK_CD40_L", 
    "OLINK_CD5", "OLINK_CD6", "OLINK_CD84", "OLINK_CD8A", "OLINK_CDCP1", "OLINK_CEACAM8", "OLINK_CSF_1", 
    "OLINK_CST5", "OLINK_CTRC", "OLINK_CTSL1", "OLINK_CX3CL1", "OLINK_CXCL1_CVD", "OLINK_CXCL10", "OLINK_CXCL11", 
    "OLINK_CXCL5", "OLINK_CXCL6", "OLINK_CXCL9", "OLINK_DCN", "OLINK_DECR1", "OLINK_Dkk_1", "OLINK_DNER", 
    "OLINK_EN_RAGE", "OLINK_FABP2", "OLINK_FGF_19", "OLINK_FGF_21_CVD", "OLINK_FGF_23_CVD", "OLINK_FGF_5", 
    "OLINK_Flt3L", "OLINK_FS", "OLINK_Gal_9", "OLINK_GDF_2", "OLINK_GDNF", "OLINK_GH", "OLINK_GIF", "OLINK_GLO1", 
    "OLINK_GT", "OLINK_HAOX1", "OLINK_HB_EGF", "OLINK_HGF", "OLINK_HO_1", "OLINK_hOSCAR", "OLINK_HSP_27", 
    "OLINK_IDUA", "OLINK_IFN_gamma", "OLINK_IgG_Fc_receptor_II_b", "OLINK_IL_1_alpha", "OLINK_IL_10RA", 
    "OLINK_IL_10RB", "OLINK_IL_12B", "OLINK_IL_15RA", "OLINK_IL_17A", "OLINK_IL_17C", "OLINK_IL_17D", 
    "OLINK_IL_18R1", "OLINK_IL_1ra", "OLINK_IL_20", "OLINK_IL_20RA", "OLINK_IL_22_RA1", "OLINK_IL_24", 
    "OLINK_IL_27", "OLINK_IL_2RB", "OLINK_IL_4RA", "OLINK_IL10", "OLINK_IL13", "OLINK_IL16", "OLINK_IL18_CVD", 
    "OLINK_IL1RL2", "OLINK_IL2", "OLINK_IL33", "OLINK_IL4", "OLINK_IL5", "OLINK_IL6_CVD", "OLINK_IL7", 
    "OLINK_IL8", "OLINK_ITGB1BP2", "OLINK_KIM1", "OLINK_LAP_TGF_beta_1", "OLINK_LEP", "OLINK_LIF_R", 
    "OLINK_LIF", "OLINK_LOX_1", "OLINK_LPL", "OLINK_MARCO", "OLINK_MCP_1", "OLINK_MCP_2", "OLINK_MCP_3", 
    "OLINK_MCP_4", "OLINK_MERTK", "OLINK_MMP_1", "OLINK_MMP_10", "OLINK_MMP12", "OLINK_MMP7", "OLINK_NEMO", 
    "OLINK_NRTN", "OLINK_NT_3", "OLINK_OPG", "OLINK_OSM", "OLINK_PAPPA", "OLINK_PAR_1", "OLINK_PARP_1", 
    "OLINK_PD_L1", "OLINK_PD_L2", "OLINK_PDGF_subunit_B", "OLINK_PGF", "OLINK_PIgR", "OLINK_PRELP", "OLINK_PRSS27", 
    "OLINK_PRSS8", "OLINK_PSGL_1", "OLINK_PTX3", "OLINK_RAGE", "OLINK_REN", "OLINK_SCF_CVD", "OLINK_SERPINA12", 
    "OLINK_SIRT2", "OLINK_SLAMF1", "OLINK_SLAMF7", "OLINK_SOD2", "OLINK_SORT1", "OLINK_SPON2", "OLINK_SRC", 
    "OLINK_ST1A1", "OLINK_STAMBP", "OLINK_STK4", "OLINK_TF", "OLINK_TGF_alpha", "OLINK_TGM2", "OLINK_THBS2", 
    "OLINK_THPO", "OLINK_TIE2", "OLINK_TM", "OLINK_TNF", "OLINK_TNFB", "OLINK_TNFRSF10A", "OLINK_TNFRSF11A", 
    "OLINK_TNFRSF13B", "OLINK_TNFRSF9", "OLINK_TNFSF14", "OLINK_TRAIL_R2", "OLINK_TRAIL", "OLINK_TRANCE", 
    "OLINK_TSLP", "OLINK_TWEAK", "OLINK_uPA", "OLINK_VEGFA", "OLINK_VEGFD", "OLINK_VSIG2", "OLINK_X4E_BP1", 
    "OLINK_XCL1", "OLINK_CD40")
extra_clinical <- c("B18_p_glucagon_t0", "B18_p_glucagon_t30", "B18_p_glucagon_t120",
                    "B18_p_glp1_t0", "B18_p_glp1_t30", "B18_p_glp1_t120",
                    "B18_p_gip_t0", "B18_p_gip_t30", "B18_p_gip_t120",
                    "B18_glp1_tAUC_0_120", "B18_gip_tAUC_0_120", "B18_glucagon_tAUC_0_120")
traits <- unique(c(traits, OlinkTrait_all, extra_clinical))
variants <- c(SI = "chr3:165069176:CCT:C", LCT = "chr2:135851076:G:A.FLIP")
results <- do.call(rbind, lapply(traits, function(trait) {
  do.call(rbind, lapply(names(variants), function(geno) {
    other <- setdiff(names(variants), geno)
    res <- gemma_in_r(trait, c("B18merged_age", "sex", other), variants[[geno]], "REC",
                      file.path(out, paste(trait, geno, sep = "_")), covar_df)
    effect <- if (geno == "SI") covar_df$SI == 2 else covar_df$LCT == 0
    pve_line <- grep("pve est", res$log, value = TRUE)
    pve_se_line <- grep("se\\(pve\\)", res$log, value = TRUE)
    data.frame(geno, pheno = trait, res$results[, c("beta", "se", "p_score")],
               pve = as.numeric(sub(".*=", "", pve_line[1])),
               pve_se = as.numeric(sub(".*=", "", pve_se_line[1])),
               N = sum(!is.na(covar_df[[trait]])),
               N_effect = sum(!is.na(covar_df[[trait]]) & effect, na.rm = TRUE))
  }))
}))
write.csv(results, file.path(out, "greenland_score_tests.csv"), row.names = FALSE)

# ===== SI protein and added-sugar association analyses. The sampling cohort were taken into account.
if ("cohort" %in% commandArgs(trailingOnly = TRUE)) {
  stratified <- readRDS("clinical_QT_REC_cohort_inputs.rds")
  specifications <- list(B18 = c("B18_age", "B2018_addedsugar_epct"),
                         IHIT = c("age_IHIT", "IHIT_addedsugar_epct"))
  for (survey in names(specifications)) {
    fields <- specifications[[survey]]
    take <- which(covar_df$cohort == survey & !is.na(covar_df[[fields[2]]]))
    d <- covar_df[take, , drop = FALSE]
    for (adjusted in c(FALSE, TRUE)) {
      covars <- c(fields[1], "sex", "LCT", if (adjusted) fields[2])
      panel <- if (survey == "IHIT" && adjusted) "OLINK_FGF_21_CVD" else OlinkTrait_all
      result <- do.call(rbind, lapply(panel, function(trait) {
        res <- gemma_in_r(trait, covars, variants[["SI"]], "REC",
                          file.path(out, survey, if (adjusted) "sucrose" else "baseline", trait),
                          d, inputs = stratified[[survey]])
        data.frame(pheno = trait, res$results[, c("beta", "se", "p_score")],
                   N = sum(!is.na(d[[trait]])), N_effect = sum(!is.na(d[[trait]]) & d$SI == 2, na.rm = TRUE))
      }))
      suffix <- if (adjusted) "_sucrose" else ""
      write.csv(result, file.path(out, paste0("olink_", survey, suffix, ".csv")), row.names = FALSE)
    }
  }
}

# ===== dominant-model comparisons between UKB and Greenland data, a draft plot of metabolic data forest plot in the manuscript
ukb_pheno <- readRDS("UKB_LCT_Phenotype_Dominant.rds")
ukb_prot <- readRDS("UKB_LCT_Protein_Dominant.rds")
phenos_pheno_df <- data.frame(pheno=c("B18merged_bmi", "B18merged_FATPCT", "B18merged_waist", "B18merged_hip", "SAT", "VAT", "B18merged_TRIG", "B18merged_HDLC", "B18merged_LDLC", "B18merged_CHOL", "B18merged_PGLU0", "B18merged_PGLU120", "B18merged_INSU0", "B18merged_INSU120", "B18merged_HBA1C", "B18_ISI_matsuda", "B18merged_homair", "B18merged_btdiast", "B18merged_btsyst", "MAP", "PP", "B18merged_pulse"), label=c("BMI", "Body fat (%)", "Waist", "Hip", "SAT", "VAT", "Triglycerides", "HDL-cholesterol", "LDL-cholesterol", "Total cholesterol", "Fasting plasma glucose", "Plasma glucose 2h", "Fasting serum insulin", "Serum insulin 2h", "HbA1c", "Matsuda insulin sensitivity", "HOMA insulin resistance", "Diastolic blood pressure", "Systolic blood pressure", "MAP", "PP", "Pulse"), group=c("Body composition", "Body composition","Body composition","Body composition","Body composition","Body composition", "Lipids", "Lipids", "Lipids", "Lipids", "Glucose homeostasis", "Glucose homeostasis", "Glucose homeostasis", "Glucose homeostasis", "Glucose homeostasis", "Insulin sensitivity", "Insulin sensitivity", "Cardiovascular health", "Cardiovascular health", "Cardiovascular health", "Cardiovascular health", "Cardiovascular health"), ukb_id=c("bmi", "body_fat", "waist", "hip", "", "", "trig", "hdl", "ldl", "cholesterol", "", "", "", "", "hba1c", "", "", "dia_bp", "sys_bp", "map", "pp", "pulse"))
phenos_prot_df <- data.frame(pheno=c("OLINK_FABP2", "OLINK_CCL11", "OLINK_FGF_21_CVD", "OLINK_CCL25", "OLINK_LEP", "OLINK_VEGFD", "OLINK_ACE2", "OLINK_VSIG2", "OLINK_CCL28", "OLINK_IL1RL2"), pheno_ukb=c("OLINK_FABP2", "OLINK_CCL11", "OLINK_FGF21", "OLINK_CCL25", "OLINK_LEP", "OLINK_VEGFD", "OLINK_ACE2", "OLINK_VSIG2", "OLINK_CCL28", "OLINK_IL1RL2"), ukb_id=c("fabp2", "ccl11", "fgf21", "ccl25", "lep", "vegfd", "ace2", "vsig2", "ccl28", "il1rl2"), label=c("FABP2", "CCL11", "FGF21", "CCL25", "LEP", "VEGFD", "ACE2", "VSIG2", "CCL28", "IL1RL2"))

draw_clinical_forest <- function(traits, ukb, key, path) {
  effects <- do.call(rbind, lapply(c("SI", "LCT"), function(group) {
    d <- results[results$geno == group, ]
    d <- d[match(traits$pheno, d$pheno), ]
    data.frame(group, beta = d$beta, se = d$se)
  }))
  ukb <- ukb[match(traits$ukb_id, ukb[[key]]), ]
  effects <- rbind(effects, data.frame(group = "LCT / UKB", beta = ukb$Beta, se = ukb$SE))
  n <- nrow(traits)
  effects$at <- rep(rev(seq_len(n)), 3) + rep(c(0.24, 0, -0.24), each = n)
  ci <- qnorm(0.975) * effects$se
  cols <- c(SI = "#e15759", LCT = "#4e79a7", "LCT / UKB" = "#59c0c2")
  pdf(path, width = 9, height = max(5, n * 0.34))
  par(mar = c(4, 12, 1, 1))
  plot(0, 0, type = "n", yaxt = "n", ylab = "", ylim = c(0.5, n + 0.5),
       xlim = range(c(0, effects$beta - ci, effects$beta + ci), na.rm = TRUE),
       xlab = bquote(beta[SD] %+-% "CI(95%)"))
  axis(2, at = rev(seq_len(n)), labels = traits$label, las = 1)
  abline(v = 0, lty = 2)
  rect(effects$beta - ci, effects$at - 0.08, effects$beta + ci, effects$at + 0.08,
       col = cols[effects$group], border = NA)
  points(effects$beta, effects$at, pch = 23, bg = "white")
  legend("bottomright", names(cols), fill = cols, bty = "n")
  dev.off()
}
draw_clinical_forest(subset(phenos_pheno_df, !group %in% c("Glucose homeostasis", "Insulin sensitivity")),
                     ukb_pheno, "id", file.path(out, "clinical_forest.pdf"))
draw_clinical_forest(subset(phenos_pheno_df, group %in% c("Glucose homeostasis", "Insulin sensitivity")),
                     ukb_pheno, "id", file.path(out, "glucose_insulin_forest.pdf"))
draw_clinical_forest(phenos_prot_df, ukb_prot, "Prot", file.path(out, "olink_forest.pdf"))

# ===== BMI distribution and obesity prevalence (manuscript Fig5)
phe <- covar_df
gSI <- phe$SI
gLCT <- phe$LCT
group <- ifelse(gLCT>0,0,2)
table(group <- ifelse(gSI==2,1,group))
label <- c(expression(Ref["grp"]), expression(SI["grp"]), expression(LCT["grp"]))
ccol <- c(Ref="#59A14F", SI="#E15759", LCT="#4E79A7")

obese <- phe$B18merged_bmi > 30

x <- tapply(obese, group, sum, na.rm = TRUE)                 # number obese
n <- tapply(!is.na(phe$B18merged_bmi), group, sum)           # total with BMI

prop <- x / n

ci <- t(mapply(function(xi, ni) {
  binom.test(xi, ni)$conf.int
}, x, n))

ci_low  <- ci[, 1]
ci_high <- ci[, 2]

library(gplots)

dens0 <- density(phe$B18merged_bmi[group == 0], na.rm = TRUE)
dens1 <- density(phe$B18merged_bmi[group == 1], na.rm = TRUE)
dens2 <- density(phe$B18merged_bmi[group == 2], na.rm = TRUE)
png(file.path(out, "bmi_density.png"),width = 960, height = 960, res=300)
par(mar=c(3,3,2,1), mgp = c(1.65,0.22,0), lwd = 0.5, tcl = -0.2)
plot(dens0, col = ccol[1], lwd = 1, main = "BMI distribution", cex.main = 1.5, xlab = expression("BMI (kg/m)"^2), ylab = "", ylim=c(0,0.13),xlim=c(15,48), cex.lab=1.2,cex.axis=1, las = 1)
lines(dens1, col = ccol[2], lwd = 1)
lines(dens2, col = ccol[3], lwd = 1)
text(6.6, 0.06, labels = "Density", adj = c(0.5, 0.5), cex = 1.2, xpd = TRUE, srt = 90)
points(phe$B18merged_bmi[group == 0], approx(dens0$x, dens0$y, xout = phe$B18merged_bmi[group == 0])$y, col = ccol[1], pch = 3, lwd = 0.4)
points(phe$B18merged_bmi[group == 1], approx(dens1$x, dens1$y, xout = phe$B18merged_bmi[group == 1])$y, col = ccol[2], pch = 3, lwd = 0.4)
points(phe$B18merged_bmi[group == 2], approx(dens2$x, dens2$y, xout = phe$B18merged_bmi[group == 2])$y, col = ccol[3], pch = 3, lwd = 0.4)
legend("topright", legend = label, col = ccol, lwd = 1.2,bty="n",cex=1, x.intersp = 0.5, inset = c(0.01, 0.005), xpd = TRUE)
dev.off()



png(file.path(out, "bmi_obesity.png"),width = 960, height = 960, res=300)
yrange <- c(0, max(ci_high) * 1.1)
par(mar=c(3,3,2,0.5), mgp = c(1.7,0.3,0), tcl = -0.15)
bp <- barplot2(prop, col = ccol[c("Ref","SI", "LCT")], main = "", xaxt = "n", cex.axis=0.7, ylim = yrange, ylab="", cex.lab = 1, las = 1, plot.ci = TRUE, ci.l = ci_low, ci.u = ci_high)
axis(1, at=bp, labels = label, line = 1, cex.axis = 1.2, padj = -0.5, lwd = 0)
text(bp, yrange[2]*0.5, labels = paste0("N=",n), adj = c(0.5, 0.5), cex = 1)
text(-0.5, 0.125, labels = "Proportion with BMI>30 (95%CI)", adj = c(0.5, 0.5), cex = 1, srt = 90, xpd = TRUE)
dev.off()
