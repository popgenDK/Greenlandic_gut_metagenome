write_plain <- function(x, path) {
  write.table(x, path, row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")
}

# Match the GEMMA branch of prep_pheno.R. PLINK subsets preserve input FAM order.
prepare_gemma_inputs <- function(phenotype, metadata, fam, covariates, transform, prefix) {
  d <- unique(data.frame(IID = metadata$GL_person_id, outcome = phenotype,
                         metadata[, covariates, drop = FALSE]))
  d <- d[complete.cases(d) & d$IID %in% fam[[2]], , drop = FALSE]
  stopifnot(nrow(d) > 0, !anyDuplicated(d$IID))
  keep <- fam[fam[[2]] %in% d$IID, 1:2, drop = FALSE]
  d <- d[match(keep[[2]], d$IID), , drop = FALSE]
  if (transform == "QT") {
    stopifnot(all(d$sex %in% 1:2))
    d$outcome <- qtrans_grp(d$outcome, d$sex)
  }
  stopifnot(all(vapply(d[, covariates, drop = FALSE], is.numeric, logical(1))))
  write_plain(keep, paste0(prefix, ".indvs"))
  write_plain(d$outcome, paste0(prefix, ".pheno"))
  write_plain(data.frame(intercept = 1, d[, covariates, drop = FALSE]), paste0(prefix, ".covar"))
}
