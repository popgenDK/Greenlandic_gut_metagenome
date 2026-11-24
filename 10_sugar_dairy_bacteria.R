#!/usr/bin/env Rscript

# ===== Inputs and the 12 taxa prepared for the sugar ~ bacteria analysis in supplementary figures
source("utils/abundance_transforms.R")
metadata <- readRDS("metadata.rds")  # all sample information including sex, age, bmi, etc.
abundance <- as.matrix(readRDS("abundance.rds")) # selected bacteria abundance in all individuals
idmap <- readRDS("kraken_taxon_idmap.rds") # the mapping list of taxid and taxonomy name 
taxa <- paste0("taxid_", c(1680, 216816, 1681, 28026, 1685, 1686, 1683, 2985571, 2922857, 1689, 158787, 33959))
predictors <- c(addedsugar_epct = "Energy from added sugar (%)", Dairy_products = "Dairy product consumption (g/day)")
groups <- c("SIP_LP", "SINP", "SIP_LNP") # SIP_LP is Tol_grp, SINP is SI_grp, SIP_LNP is LCT_grp
colors <- setNames(c("#59a14f", "#e15759", "#4e79a7"), groups)
stopifnot(all(metadata$fastqID %in% colnames(abundance)), all(taxa %in% rownames(abundance)))
clr <- CLRnorm(abundance, adds = if (any(abundance == 0)) min(abundance[abundance > 0]) / 10 else 0)
outcomes <- list(clr = clr[taxa, metadata$fastqID, drop = FALSE],
                 raw = 100 * abundance[taxa, metadata$fastqID, drop = FALSE])

# ===== Supplementary regressions on CLR and percent, combined and by genotype group
models <- list()
for (group in c("ALL", groups)) {
  ii <- if (group == "ALL") seq_len(nrow(metadata)) else which(metadata$plot_category == group)
  for (predictor in names(predictors)) {
    for (scale in names(outcomes)) {
      models[[group]][[predictor]][[scale]] <- setNames(lapply(taxa, function(taxon) {
        d <- metadata[ii, , drop = FALSE]
        d$outcome <- outcomes[[scale]][taxon, ii]
        d$predictor <- d[[predictor]]
        lm(outcome ~ predictor + sex + age + geno_PC1 + geno_PC2, data = d)
      }), taxa)
    }
  }
}
saveRDS(models, "dietary_models.rds")

# ===== all bacteria ~ sugar/dairy  correlation scatter plot
for (predictor in names(predictors)) {
  png(paste0("dietary_", predictor, ".png"), width = 2240, height = 1680, res = 130)
  layout(matrix(seq_along(taxa), nrow = 3, byrow = TRUE))
  par(mar = c(5, 7, 5, 2), mgp = c(3.5, 1, 0))
  for (taxon in taxa) {
    plot(metadata[[predictor]], outcomes$raw[taxon, ],
         col = scales::alpha(colors[as.character(metadata$plot_category)], 0.75),
         cex = 2, pch = 19, las = 1, cex.lab = 2.2, cex.axis = 2,
         xlab = predictors[[predictor]], ylab = "Relative abundance (%)")
    label <- sub("s__(\\w)(\\S+) ", "\\1. ", idmap[taxon, "TAXNAME"])
    mtext(bquote(italic(.(label))), side = 3, line = 1, cex = 1.48)
    p <- sapply(c("SINP", "SIP_LNP", "SIP_LP"), function(group) {
      raw <- models[[group]][[predictor]]$raw[[taxon]]
      abline(a = coef(raw)[1], b = coef(raw)[2], col = colors[[group]], lwd = 3)
      c(raw = coef(summary(raw))["predictor", 4],
        clr = coef(summary(models[[group]][[predictor]]$clr[[taxon]]))["predictor", 4])
    })
    legend("topright", legend = paste0(c("SI", "LCT", "Ref"), " P=", signif(p["raw", ], 2),
                                       " (CLR P=", signif(p["clr", ], 2), ")"),
           col = colors[colnames(p)], pch = 15, bty = "n")
  }
  dev.off()
}

# ===== Original unadjusted signed partial R² analysis across all selected taxa
metadata_GR_SIM <- metadata
metadata_gwas.GR_SIM <- metadata
krak_prof.projGR_SIM.S.filt <- abundance
krak_prof.projGR_SIM.S.filt.clr <- clr
krak_idmap.projALL.all <- idmap
colpal <- rev(c("#b2182b", "#ef8a62", "#fddbc7", "#d1e5f0", "#67a9cf", "#2166ac"))
geno_genogrp_names <- c(ALL = "ALL", Ref_grp = expression(Ref[grp]), SI_grp = expression(SI[grp]), LCT_grp = expression(LCT[grp]))
pairwise_lm <- function(dfA, dfB, cov_df=NULL, cov_name=c(), direction=FALSE, ...) {
  lm_formula <- "outcome~predictor"
  do_cov <- FALSE
  if(!is.null(cov_df)){
    if(length(cov_name)==0){cov_name <- colnames(cov_df)}
    if(any(!cov_name %in% colnames(cov_df))){stop(paste0("missing covariate in the covariate dataframe: ", cov_name[!cov_name %in% colnames(cov_df)]))}
    lm_formula <- paste(lm_formula, paste(cov_name, sep="", collapse="+"), sep="+")
    do_cov <- TRUE
  }
  rsp_matrix <- matrix(NA, nrow = ncol(dfA), ncol = ncol(dfB),
                      dimnames = list(names(dfA), names(dfB)))
  p_matrix <- matrix(NA, nrow = ncol(dfA), ncol = ncol(dfB),
                    dimnames = list(names(dfA), names(dfB)))  
  beta_matrix <- matrix(NA, nrow = ncol(dfA), ncol = ncol(dfB),
                    dimnames = list(names(dfA), names(dfB)))  
  intercept_matrix <- matrix(NA, nrow = ncol(dfA), ncol = ncol(dfB),
                    dimnames = list(names(dfA), names(dfB)))  
  se_matrix <- matrix(NA, nrow = ncol(dfA), ncol = ncol(dfB),
                    dimnames = list(names(dfA), names(dfB)))  
  
  for (i in seq_len(ncol(dfA))) {
    for (j in seq_len(ncol(dfB))) {
      if(do_cov){
        lm_model <- lm(lm_formula, data=cbind(data.frame(outcome=dfA[[i]], predictor=dfB[[j]]), cov_df[, cov_name]), ...)
        lm_model_null <- lm(as.formula(sub("predictor+", "", lm_formula)), data=cbind(data.frame(outcome=dfA[[i]], predictor=dfB[[j]]), cov_df[, cov_name]), ...)
      } else {
        lm_model <- lm(lm_formula, data=data.frame(outcome=dfA[[i]], predictor=dfB[[j]]), ...)
        lm_model_null <- lm("outcome~1", data=data.frame(outcome=dfA[[i]], predictor=dfB[[j]]), ...)
      }
      if(direction){
        rsp_matrix[i, j] <- (deviance(lm_model_null) - deviance(lm_model))/deviance(lm_model_null) * summary(lm_model)$coefficients[2,1]/abs(summary(lm_model)$coefficients[2,1])
      } else{
        rsp_matrix[i, j] <- (deviance(lm_model_null) - deviance(lm_model))/deviance(lm_model_null)
      }
      p_matrix[i, j] <- summary(lm_model)$coefficients[2,4]
      beta_matrix[i, j] <- summary(lm_model)$coefficients[2,1]
      intercept_matrix[i, j] <- summary(lm_model)$coefficients[1,1]
      se_matrix[i, j] <- summary(lm_model)$coefficients[2,2]
    }
  }  
  list(rsp_estimate = as.data.frame(rsp_matrix), p_value = as.data.frame(p_matrix), beta_estimate = as.data.frame(beta_matrix), intercept_estimate = as.data.frame(intercept_matrix), se_estimate = as.data.frame(se_matrix))
}
taxon_list <- rownames(krak_prof.projGR_SIM.S.filt.clr)

pair_rsp_ALL <- pairwise_lm(as.data.frame(t(krak_prof.projGR_SIM.S.filt.clr[taxon_list, metadata_GR_SIM$fastqID])), metadata_GR_SIM[, c("addedsugar_epct", "Dairy_products")], direction=TRUE)
pair_rsp_SIP_LP <- pairwise_lm(as.data.frame(t(krak_prof.projGR_SIM.S.filt.clr[taxon_list, metadata_GR_SIM$fastqID[metadata_GR_SIM$plot_category=="SIP_LP"]])), metadata_GR_SIM[metadata_GR_SIM$plot_category=="SIP_LP", c("addedsugar_epct", "Dairy_products")], direction=TRUE)
pair_rsp_SINP <- pairwise_lm(as.data.frame(t(krak_prof.projGR_SIM.S.filt.clr[taxon_list, metadata_GR_SIM$fastqID[metadata_GR_SIM$plot_category=="SINP"]])), metadata_GR_SIM[metadata_GR_SIM$plot_category=="SINP", c("addedsugar_epct", "Dairy_products")], direction=TRUE)
pair_rsp_SIP_LNP <- pairwise_lm(as.data.frame(t(krak_prof.projGR_SIM.S.filt.clr[taxon_list, metadata_GR_SIM$fastqID[metadata_GR_SIM$plot_category=="SIP_LNP"]])), metadata_GR_SIM[metadata_GR_SIM$plot_category=="SIP_LNP", c("addedsugar_epct", "Dairy_products")], direction=TRUE)



sugar_rsp <- data.frame(ALL=pair_rsp_ALL$rsp_estimate$addedsugar_epct, Ref_grp=pair_rsp_SIP_LP$rsp_estimate$addedsugar_epct, SI_grp=pair_rsp_SINP$rsp_estimate$addedsugar_epct, LCT_grp=pair_rsp_SIP_LNP$rsp_estimate$addedsugar_epct, row.names=taxon_list)
dairy_rsp <- data.frame(ALL=pair_rsp_ALL$rsp_estimate$Dairy_products, Ref_grp=pair_rsp_SIP_LP$rsp_estimate$Dairy_products, SI_grp=pair_rsp_SINP$rsp_estimate$Dairy_products, LCT_grp=pair_rsp_SIP_LNP$rsp_estimate$Dairy_products, row.names=taxon_list)

sugar_rsp_p <- data.frame(ALL=pair_rsp_ALL$p_value$addedsugar_epct, Ref_grp=pair_rsp_SIP_LP$p_value$addedsugar_epct, SI_grp=pair_rsp_SINP$p_value$addedsugar_epct, LCT_grp=pair_rsp_SIP_LNP$p_value$addedsugar_epct, row.names=taxon_list)
dairy_rsp_p <- data.frame(ALL=pair_rsp_ALL$p_value$Dairy_products, Ref_grp=pair_rsp_SIP_LP$p_value$Dairy_products, SI_grp=pair_rsp_SINP$p_value$Dairy_products, LCT_grp=pair_rsp_SIP_LNP$p_value$Dairy_products, row.names=taxon_list)
spe_abun <- setNames(as.data.frame(cbind(rowMeans(krak_prof.projGR_SIM.S.filt[rownames(sugar_rsp), metadata_gwas.GR_SIM$fastqID]),
    rowMeans(krak_prof.projGR_SIM.S.filt[rownames(sugar_rsp), metadata_GR_SIM$fastqID[metadata_GR_SIM$plot_category=="SIP_LP"]]),
    rowMeans(krak_prof.projGR_SIM.S.filt[rownames(sugar_rsp), metadata_GR_SIM$fastqID[metadata_GR_SIM$plot_category=="SINP"]]),
    rowMeans(krak_prof.projGR_SIM.S.filt[rownames(sugar_rsp), metadata_GR_SIM$fastqID[metadata_GR_SIM$plot_category=="SIP_LNP"]]))), c("ALL", "Ref_grp", "SI_grp", "LCT_grp")
)
spe_abun <- cbind(spe_abun, spe_abun)


rsp_breaks <- c(-0.2, -0.1, -0.05, 0, 0.05, 0.1, 0.2)
range_breaks <- range(rsp_breaks)
N_break <- 21
colors_list <- colorRampPalette(c(colpal[1:3], "white", colpal[4:6]))(N_break)
group_gap <- 0.5

indf <- cbind(sugar_rsp, dairy_rsp[rownames(sugar_rsp), ])
rowname_list <- sub("^[dkcofgst]__", "", krak_idmap.projALL.all[rownames(indf), "TAXNAME"])
indfp <- cbind(sugar_rsp_p[rownames(sugar_rsp), ], dairy_rsp_p[rownames(sugar_rsp), ])
groups <- c(rep("Added sugar", ncol(sugar_rsp)), rep("Dairy product", ncol(dairy_rsp)))
group_col <- c("#fa9da8", "#fed499")
create_group_indices_vec <- function(groups, group_gap = 0) {
  group_sizes <- table(groups)
  n_groups <- length(group_sizes)
  starts <- cumsum(c(1, group_sizes[-n_groups] + group_gap))  
  c(unlist(mapply(function(s, l) s:(s+l-1), starts, group_sizes, USE.NAMES = FALSE), use.names = FALSE))
}
x_scale <- 1.2
y_scale <- 0.8
mat_x <- rep(create_group_indices_vec(groups, group_gap=0.5), nrow(indf)) #rep(1:ncol(indf), nrow(indf))
mat_y <- rep(1:nrow(indf), each=ncol(indf))
indf_color <- colors_list[findInterval(unlist(t(indf)), seq(range_breaks[1], range_breaks[2], diff(range_breaks)/N_break), all.inside = TRUE)]
indf_raw <- log10(spe_abun)-min(log10(spe_abun))

indf_size <- (abs(c(t(indf_raw)))/max(abs(indf_raw)))^(1/1.5)
circle_scale <- 0.4 # default 0.5
size_lgd_N <- 4
size_values <- ((log10(c(0.001, 0.01, 0.05, 0.1))-min(log10(spe_abun)))/max(abs(indf_raw)))^(1/1.5)
size_labels <- c("0.1%", "1%", "5%", "10%")

png("dietary_signed_partial_r2.png", width=1440, height=720)
par(mar=c(5, 10, 5, 6))
plot(1,1, col="transparent", xlim=c(0, ncol(indf_raw))*x_scale, ylim=c(0, nrow(indf_raw)+1)*y_scale, xaxs="i", yaxs="i", xlab="", ylab="", xaxt="n", yaxt="n", bty="n", asp=1)
symbols((mat_x-0.5)*x_scale, (mat_y-0.5)*y_scale, circles=indf_size*circle_scale*min(x_scale, y_scale), inches = FALSE, add=TRUE, bg=indf_color, fg = "transparent", xpd=TRUE)
rect(((mat_x-1)[cumsum(c(1, table(groups)[-length(table(groups))]))])*x_scale, (nrow(indf_raw)+0.25)*y_scale, ((mat_x-1)[cumsum(c(1, table(groups)[-length(table(groups))]))+table(groups)-1]+1)*x_scale, (nrow(indf_raw)+0.75)*y_scale, col=group_col,xpd=TRUE)
text(x=((mat_x-1)[cumsum(c(1, table(groups)[-length(table(groups))]))+table(groups)-1]+(mat_x-1)[cumsum(c(1, table(groups)[-length(table(groups))]))]+1)/2*x_scale, y=rep((nrow(indf_raw)+0.5), length(table(groups)))*y_scale, labels=names(table(groups)), cex=2, xpd=TRUE, adj=c(0.5, 0.5))
text((mat_x[1:ncol(indf_raw)]-0.5)*x_scale, -0.25*y_scale, adj=c(0.5, 0.5), labels=geno_genogrp_names[colnames(indf_raw)], srt=15, cex=2, xpd=TRUE)
text(-0.05*x_scale, (1:nrow(indf_raw)-0.5)*y_scale, adj=c(1, 0.5), labels=rowname_list, srt=0, cex=2, xpd=TRUE, font=3)
text((mat_x-0.5+0.15)*x_scale, (mat_y-0.5+0.27)*y_scale, labels=c("***", "**", "*", "")[as.numeric(cut(t(as.matrix(indfp)), breaks=c(0, 0.001, 0.01, 0.05, 1)))], cex=3, adj=0.5, xpd=TRUE)
symbols((mat_x-0.5)*x_scale, (mat_y-0.5)*y_scale, circles=indf_size*circle_scale*min(x_scale, y_scale), inches = FALSE, add=TRUE, bg="transparent", fg = ifelse(c(t(indfp))<0.05, "Black", "transparent"), xpd=TRUE, lwd = 2, lty = 1)
symbols((mat_x-0.5)*x_scale, (mat_y-0.5)*y_scale, circles=indf_size*circle_scale*min(x_scale, y_scale), inches = FALSE, add=TRUE, bg="transparent", fg = ifelse(c(t(indfp))>0.05, "Black", "transparent"), xpd=TRUE, lwd = 1, lty = 3)


bar_offset <- 0.25
bar_width <- 0.3
bar_ratio <- 0.8
text_offset <- 0.2
rect(rep((mat_x[ncol(indf_raw)]+bar_offset)*x_scale, N_break), (1:N_break)*nrow(indf_raw)/N_break*bar_ratio*y_scale, rep((mat_x[ncol(indf_raw)]+bar_offset+bar_width)*x_scale, N_break), (1:N_break + 1)*nrow(indf_raw)/N_break*bar_ratio*y_scale, xpd=TRUE, col=colors_list, lwd=0.1, border=NULL)
color_lbl_y <- (findInterval(rsp_breaks, seq(range_breaks[1], range_breaks[2], diff(range_breaks)/N_break), all.inside = TRUE)+0.5)*nrow(indf_raw)/N_break*bar_ratio*y_scale
segments(rep((mat_x[ncol(indf_raw)]+bar_offset+bar_width)*x_scale, length(rsp_breaks)), color_lbl_y, rep((mat_x[ncol(indf_raw)]+bar_offset+bar_width+text_offset/2)*x_scale, length(rsp_breaks)), color_lbl_y, lwd=0.3, xpd=TRUE)
text((mat_x[ncol(indf_raw)]+bar_offset+bar_width+text_offset)*x_scale, color_lbl_y, labels=c(paste0(abs(min(rsp_breaks)), "\n(neg)"), abs(rsp_breaks[2:(length(rsp_breaks)-1)]), paste0("(pos)\n", abs(max(rsp_breaks)))), xpd=TRUE, cex=1.7, adj=c(0, 0.5))
text((mat_x[ncol(indf_raw)]+bar_offset+bar_width)*x_scale, (N_break+2)*nrow(indf_raw)/N_break*bar_ratio*y_scale, labels=expression(atop("Partial", R^2)), cex=2, adj=c(0.5, 0), xpd=TRUE)

size_lgd_offset <- 1.4
size_lgd_ratio <- 0.5
symbols(rep((mat_x[ncol(indf_raw)]+bar_offset+bar_width+text_offset+size_lgd_offset)*x_scale, size_lgd_N), seq(nrow(indf_raw)*min(1-size_lgd_ratio, 0.75), nrow(indf_raw)*max(1-size_lgd_ratio, 0.85), length.out=size_lgd_N)*y_scale, circles=size_values*circle_scale*min(x_scale, y_scale), inches = FALSE, add=TRUE, fg="black", lwd=2, bg="white", xpd=TRUE)
text(rep((mat_x[ncol(indf_raw)]+bar_offset+bar_width+text_offset+size_lgd_offset+0.5)*x_scale, size_lgd_N), seq(nrow(indf_raw)*min(1-size_lgd_ratio, 0.75), nrow(indf_raw)*max(1-size_lgd_ratio, 0.85), length.out=size_lgd_N)*y_scale, labels=size_labels, xpd=TRUE, cex=2, adj=c(0, 0.5))
text((mat_x[ncol(indf_raw)]+bar_offset+bar_width+text_offset+size_lgd_offset+0.5)*x_scale, (nrow(indf_raw)*max(1-size_lgd_ratio, 0.85)+1)*y_scale, labels="Abundance", xpd=TRUE, cex=2, adj=c(0.5, 1))

text(rep((mat_x[ncol(indf_raw)]+bar_offset+bar_width+text_offset+size_lgd_offset)*x_scale, 4), seq(0, (nrow(indf_raw)*min(size_lgd_ratio, 0.4)-1), length.out=4)*y_scale, labels=c("", "***", "**", "*"), xpd=TRUE, cex=3, c(1, 0.5))
text(rep((mat_x[ncol(indf_raw)]+bar_offset+bar_width+text_offset+size_lgd_offset+0.1)*x_scale, 3), seq(0, (nrow(indf_raw)*min(size_lgd_ratio, 0.4)-1), length.out=4)*y_scale, labels=c("", "<0.0001", "<0.01", "<0.05"), xpd=TRUE, cex=2, adj=c(0, 0.5))
text((mat_x[ncol(indf_raw)]+bar_offset+bar_width+text_offset+size_lgd_offset+0.5)*x_scale, (nrow(indf_raw)*min(size_lgd_ratio, 0.4)-0.3)*y_scale, labels="P-value", xpd=TRUE, cex=2, adj=c(0.5, 0.5))
dev.off()
