#!/usr/bin/env Rscript

# ===== Inputs
source("utils/abundance_transforms.R")
source("utils/gemma_inputs.R")
out <- Sys.getenv("GWAS_OUT", "mgwas_output") # use the same folder as `out` in 07_gwas.02_GEMMA.sh
bfile <- Sys.getenv("GWAS_BFILE", "plink_file") # the PLINK genotypes, as `bfile` in 07_gwas.02_GEMMA.sh
fam <- data.table::fread(paste0(bfile, ".fam"), data.table = FALSE, colClasses = "character")
stopifnot(!anyDuplicated(fam[[2]]))
metadata <- readRDS("metadata.rds")
abundance <- as.matrix(readRDS("kraken_profile.all_sample.species.fraction.rds"))

# 161 species selected
x_species <- abundance[, metadata$fastqID, drop = FALSE]
species <- rownames(x_species)[rowMeans(x_species == 0) <= 0.30 & rowMeans(x_species) >= 0.0005]

# List of the selected Kraken2 genus/family/phylum abundance matrices (G, F, P).
# The abundance matrices have the similar structure as species matrix. Only genus/family/phylum of selected species were selected
higher_ranks <- readRDS("mgwas_higher_rank_abundance.rds")

# ===== Separate CLR per rank, followed by QT or UT within each GWAS subset
profiles <- c(list(S = abundance[species, , drop = FALSE]), higher_ranks[c("G", "F", "P")])
dir.create(out, showWarnings = FALSE, recursive = TRUE)
jobs <- character()
plot_profiles <- list()
for (rank in names(profiles)) {
  x <- profiles[[rank]]
  stopifnot(is.matrix(x) || is.data.frame(x))
  x <- as.matrix(x)
  stopifnot(!is.null(rownames(x)), all(grepl("^taxid_[0-9]+$", rownames(x))),
            all(metadata$fastqID %in% colnames(x)), all(is.finite(x)), any(x > 0))
  x <- x[, metadata$fastqID, drop = FALSE]
  clr <- CLRnorm(x, adds = if (any(x == 0)) min(x[x > 0]) / 10 else 0)
  plot_profiles[[rank]] <- list(raw = x, clr = clr)
  for (taxon in rownames(clr)) {
    for (transformation in c("QT", "UT")) {
      job <- paste(taxon, transformation, sep = "_")
      stopifnot(!job %in% jobs)
      dir.create(file.path(out, job), showWarnings = FALSE)
      prepare_gemma_inputs(clr[taxon, metadata$fastqID], metadata, fam, c("age", "sex"),
                           transformation, file.path(out, job, job))
      jobs <- c(jobs, job)
    }
  }
}
writeLines(jobs, file.path(out, "jobs.txt"))
