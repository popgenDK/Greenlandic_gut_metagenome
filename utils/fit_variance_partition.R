lm_da_wrap_variance_partition <- function(lm_otudf, lm_metadf, formula_text, abun_df=NULL, df_TAXNAME=NULL, abun_tool="abun_tool", transform="trans", output_dir = NULL, output_fname="lm_da.all_results.tsv", force_redo = FALSE, padj.method="BH", padj.N=NA, write.file = TRUE, abun_stats=FALSE, make_dir = FALSE, ...){

  lm_fit_result <- NULL
  outfile <- paste0(output_dir, "/", output_fname)
  if(!force_redo){
    if(file.exists(outfile)){
      lm_fit_result <- read.table(outfile, header=TRUE, sep="\t", stringsAsFactors = FALSE, quote="")
    }
  }
  if(is.null(lm_fit_result)){
    run_in_para <- FALSE
    var_par_fit <- variancePartition::fitVarPartModel(lm_otudf, as.formula(formula_text), lm_metadf)
    var_par_partial <- as.data.frame(variancePartition::extractVarPart(var_par_fit, parallel = run_in_para))
    var_par_partial$Residuals <- NULL

    lm_fit_result <- as.data.frame(do.call("rbind", lapply(rownames(lm_otudf), function(rn){
        lmout <- setNames(as.data.frame(cbind(coef(summary(var_par_fit[[rn]]))[-1, , drop=FALSE], unlist(var_par_partial[rn, ]))), c("effect", "se", "t.value", "p.value", "variance_partition"))
        lmout$covariate <- rownames(lmout)
        lmout$taxon <- rn
        return(lmout)
    })))
    
    adjn <- ifelse(is.na(padj.N), nrow(lm_fit_result), padj.N)
    lm_fit_result$fdr <- p.adjust(lm_fit_result$p.value, method=padj.method, n=adjn)
    col_names <- c("covariate", "p.value", "fdr", "variance_partition", "effect", "se", "t.value", "taxon" )

    if(abun_stats){
      if(is.null(abun_df)){abun_df <- lm_otudf}
      if(! all(rownames(lm_otudf) %in% rownames(abun_df))){print("lm_otudf and abun_df don't have matched rownames"); return(NULL)}
      if(! all(colnames(lm_otudf) %in% colnames(abun_df))){print("lm_otudf and abun_df don't have matched colnames"); return(NULL)}
    }

    if(abun_stats){
        lm_fit_result$mean_abun <- rowMeans(abun_df[lm_fit_result$taxon, colnames(lm_otudf)])
        lm_fit_result$median_abun <- rowmedian(abun_df[lm_fit_result$taxon, colnames(lm_otudf)])
        lm_fit_result$missingness <- rowmissingness(abun_df[lm_fit_result$taxon, colnames(lm_otudf)])
        lm_fit_result$abun_tool <- abun_tool
        lm_fit_result$transform <- transform
        col_names <- c("covariate", "p.value", "fdr", "variance_partition", "effect", "mean_abun", "median_abun", "missingness", "abun_tool", "transform", "se", "t.value", "taxon")
    }
    if(!is.null(df_TAXNAME)){
      lm_fit_result$TAXNAME <- unlist(df_TAXNAME[lm_fit_result$taxon, "TAXNAME"])
    } else {
      lm_fit_result$TAXNAME <- lm_fit_result$taxon
    }
    col_names <- c("TAXNAME", col_names)
    lm_fit_result <- lm_fit_result[, col_names]

    if(write.file){
      if(!dir.exists(output_dir)){
        if(make_dir){
          dir.create(output_dir, recursive = TRUE, mode="0744")
        }
      }
      if(dir.exists(output_dir)){
        write.table(lm_fit_result[order(lm_fit_result$fdr, decreasing = FALSE), ], file=outfile, quote=FALSE, sep="\t", row.names=FALSE, col.names = TRUE)
      } else {
        warning(paste0("Output dir doesn't exist: ", output_dir, " .\nPlease create the folder manually, or use `make_dir=TRUE` ."))
      }
    }
  }
  return(lm_fit_result[order(lm_fit_result$fdr, decreasing = FALSE), ])
}

