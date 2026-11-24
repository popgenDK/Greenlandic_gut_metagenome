#!/usr/bin/env Rscript

# ===== Inputs
source("utils/abundance_transforms.R")
metadata <- readRDS("metadata.rds")
abundance <- as.matrix(readRDS("abundance.rds"))
idmap <- readRDS("kraken_taxon_idmap.rds")
# Original Olink feature, as well as the three-level factor genotype_grp (Tol_grp, SI_grp, LCT_grp).
proteomics <- readRDS("random_forest_proteomics.rds")

# ===== Full, non-Bifidobacterium, normalized and CLR panels
stopifnot(!anyDuplicated(metadata$fastqID), all(metadata$fastqID %in% colnames(abundance)))
abundance <- abundance[, metadata$fastqID, drop = FALSE]
labels <- as.character(idmap[rownames(abundance), "TAXNAME"])
stopifnot(!anyNA(labels))
non_bifido <- abundance[!grepl("Bifidobac", labels), , drop = FALSE]
stopifnot(all(colSums(non_bifido) > 0))
normalized <- sweep(non_bifido, 2, colSums(non_bifido), "/")
clr <- function(x) CLRnorm(x, adds = if (any(x == 0)) min(x[x > 0]) / 10 else 0)
panels <- list(raw = abundance, clr = clr(abundance), no_bifido = non_bifido,
               no_bifido_norm = normalized, no_bifido_norm_clr = clr(normalized))

# ===== OOB probability forest, using the parameters documented in SI_manuscript_plot.R
run_random_forest_genotype <- function(input_df, outcome_col, predictor_cols, seed = 999) {
  set.seed(seed)
  d <- na.omit(input_df[, c(outcome_col, predictor_cols), drop = FALSE])
  d[[outcome_col]] <- droplevels(d[[outcome_col]])
  fit <- ranger::ranger(formula = reformulate(".", outcome_col), data = d, num.trees = 500,
                        mtry = floor(sqrt(length(predictor_cols))), min.node.size = 1,
                        replace = TRUE, sample.fraction = 1, importance = "permutation",
                        probability = TRUE, seed = seed, num.threads = 8)
  classes <- colnames(fit$predictions)
  scores <- setNames(lapply(classes, function(level) {
    prob <- fit$predictions[, level]
    keep <- is.finite(prob)
    pred <- ROCR::prediction(prob[keep], d[[outcome_col]][keep] == level)
    list(auc = ROCR::performance(pred, "auc"), roc = ROCR::performance(pred, "tpr", "fpr"))
  }), classes)
  list(scores = scores, importance = fit$variable.importance)
}
results <- lapply(panels, function(x) {
  d <- as.data.frame(t(x))
  d$SI <- factor(metadata$SI)
  d$LCT <- factor(metadata$LCT)
  list(SI = run_random_forest_genotype(d, "SI", rownames(x)),
       LCT = run_random_forest_genotype(d, "LCT", rownames(x)))
})
proteomics$genotype_grp <- factor(proteomics$genotype_grp, levels = c("Tol_grp", "SI_grp", "LCT_grp"))
protein <- run_random_forest_genotype(proteomics, "genotype_grp", grep("^OLINK_", names(proteomics), value = TRUE))
saveRDS(list(microbes = results, proteomics = protein), "random_forest_oob.rds")

# ===== Fig5E and abundance-scale comparisons
draw_roc <- function(series, colors, styles, path) {
  png(path, width = 1280, height = 1280, res = 160)
  plot(0:1, 0:1, type = "n", main = "Prediction ROC curve", las = 1,
       xlab = "False positive rate", ylab = "True positive rate")
  abline(0, 1, lty = 2, col = "#363636")
  auc <- vapply(seq_along(series), function(i) {
    roc <- series[[i]]$roc
    lines(roc@x.values[[1]], roc@y.values[[1]], col = colors[i], lty = styles[i], lwd = 3)
    series[[i]]$auc@y.values[[1]]
  }, numeric(1))
  legend("bottomright", legend = paste0(names(series), " (AUC ", sprintf("%.3f", auc), ")"),
         col = colors, lty = styles, lwd = 3, bty = "n")
  dev.off()
}
draw_roc(list("SI / bacteria" = results$raw$SI$scores[["2"]],
              "LCT / bacteria" = results$raw$LCT$scores[["2"]],
              "SI / proteomics" = protein$scores$SI_grp, "LCT / proteomics" = protein$scores$LCT_grp),
         c("#b40b0e", "#114680", "#f59178", "#6bc7df"), c(1, 1, 4, 4), "random_forest_ROC.png")
for (variant in c("SI", "LCT")) {
  series <- lapply(results, function(panel) panel[[variant]]$scores[["2"]])
  draw_roc(series, c("#b40b0e", "#114680", "#f59178", "#6bc7df", "#555555"),
           c(1, 1, 4, 4, 2), paste0("random_forest_", variant, "_abundance_panels.png"))
}

# ===== Leave-one-out sensitivity analysis and manuscript ROC comparisons
run_random_forest_genotype_loo <- function(input_df, outcome_col, predictor_cols, seed=999, n_cores=NULL, def=FALSE){
    if(!(outcome_col %in% colnames(input_df))){
        stop(paste0(outcome_col, " doesn't exist in input_df"))
        return(NULL)
    }
    if(!is.factor(input_df[, outcome_col])){
        stop(paste0(outcome_col, " in input_df should be as factor."))
        return(NULL)
    }
    if(!all(predictor_cols %in% colnames(input_df))) {
        stop(paste0("Predictors:", paste0(predictor_cols[1:3], collapse = ", "), ", ...  doesn't exist in input_df."))
        return(NULL)
    }
    
    require(ranger)
    require(ROCR)
    require(parallel)
    
    if(is.null(n_cores)) n_cores <- detectCores() - 1
    
    n_samples <- nrow(input_df)
    outcome_geno <- names(table(input_df[[outcome_col]]))
    
    cat("Running LOO with", n_cores, "cores for", n_samples, "samples...\n")
    
    loo_one <- function(i){
        train_data <- input_df[-i, c(outcome_col, predictor_cols)]
        test_data <- input_df[i, c(outcome_col, predictor_cols), drop = FALSE]

        if(def){
        rf_model <- ranger::ranger(
            formula = as.formula(paste(outcome_col, "~.")),
            data = train_data,
            probability = TRUE,
            seed = seed + i,
            num.threads = 1
        )

        } else {
        rf_model <- ranger::ranger(
            formula = as.formula(paste(outcome_col, "~.")),
            data = train_data,
            num.trees = 500,
            mtry = floor(sqrt(length(predictor_cols))),
            min.node.size = 1,
            replace = TRUE,
            sample.fraction = 1,
            probability = TRUE,
            seed = seed + i,
            num.threads = 1,
            verbose = FALSE
        )
        }
        
        return(predict(rf_model, test_data)$predictions[1, ])
    }
    
    loo_pred_list <- mclapply(1:n_samples, loo_one, mc.cores = n_cores)
    geno_rf_vote <- do.call(rbind, loo_pred_list)
    colnames(geno_rf_vote) <- outcome_geno
    
    cat("LOO completed.\n")
    
    outcome_list <- list()
    for (i in 1:length(outcome_geno)){
        geno_predict <- ROCR::prediction(geno_rf_vote[, outcome_geno[i]], 
                                         input_df[[outcome_col]] == outcome_geno[i])
        geno_predict_auc <- ROCR::performance(geno_predict, "auc")
        geno_predict_roc <- ROCR::performance(geno_predict, "tpr", "fpr")
        outcome_list[[outcome_geno[i]]] <- list(auc = geno_predict_auc, roc = geno_predict_roc)
    }
    
    return(outcome_list)
}

# Use the recorded cohort and both original ranger parameterizations.
# RF_LOO_CORES changes worker count only.
n_cores <- as.integer(Sys.getenv("RF_LOO_CORES", "96"))
run_microbe_loo <- function(x, i, def = FALSE) {
  setNames(lapply(c("SI", "LCT"), function(variant) {
    data <- as.data.frame(t(x[, i, drop = FALSE]))
    data[[variant]] <- factor(metadata[[variant]][i])
    run_random_forest_genotype_loo(na.omit(data), variant, rownames(x), seed = 999,
                                   n_cores = n_cores, def = def)
  }), c("SI", "LCT"))
}
all_samples <- seq_len(nrow(metadata))
gr <- which(metadata$Project == "GR")
stopifnot(length(gr) > 0L)
loo <- list(full = run_microbe_loo(panels$clr, all_samples),
            full_defaults = run_microbe_loo(panels$clr, all_samples, def = TRUE),
            GR = run_microbe_loo(panels$clr, gr),
            non_bifido = run_microbe_loo(panels$no_bifido_norm_clr, all_samples),
            non_bifido_GR = run_microbe_loo(panels$no_bifido_norm_clr, gr))
loo_protein <- run_random_forest_genotype_loo(na.omit(proteomics), "genotype_grp",
                                              grep("^OLINK_", names(proteomics), value = TRUE),
                                              seed = 999, n_cores = n_cores)
saveRDS(list(microbes = loo, proteomics = loo_protein), "random_forest_loo.rds")
draw_roc(list("SI / GR bacteria" = loo$GR$SI[["2"]], "LCT / GR bacteria" = loo$GR$LCT[["2"]],
              "SI / proteomics" = loo_protein$SI_grp, "LCT / proteomics" = loo_protein$LCT_grp),
         c("#b40b0e", "#114680", "#f59178", "#6bc7df"), c(1, 1, 4, 4), "random_forest_loo_ROC.png")
