#!/usr/bin/env Rscript

# ===== Prepare reciprocal SI/LCT PheWAS inputs for 08_circular_tree.02_GEMMA.sh
out <- Sys.getenv("TREE_OUT", "association_output_for_circular_tree")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
source("utils/abundance_transforms.R")
metadata <- readRDS("metadata.rds")
abundance <- as.matrix(readRDS("abundance.rds"))
# Selected Kraken2 genus, family and phylum matrices, normalized within rank.
profiles <- c(list(Species = abundance), readRDS("tree_higher_rank_abundance.rds")[c("Genus", "Family", "Phylum")])
variants <- c(SI = "chr3:165069176:CCT:C", LCT = "chr2:135851076:G:A.FLIP")

source("utils/gemma_inputs.R")
bfile <- Sys.getenv("TREE_BFILE", "plink_file_LCT_flipped")
fam <- data.table::fread(paste0(bfile, ".fam"), data.table = FALSE, colClasses = "character")
stopifnot(!anyDuplicated(fam[[2]]))

jobs <- list()
for (x in profiles) {
  stopifnot(is.matrix(x) || is.data.frame(x))
  x <- as.matrix(x)
  stopifnot(all(grepl("^taxid_[0-9]+$", rownames(x))),
            all(metadata$fastqID %in% colnames(x)), all(is.finite(x)), any(x > 0))
  x <- x[, metadata$fastqID, drop = FALSE]
  clr <- CLRnorm(x, adds = if (any(x == 0)) min(x[x > 0]) / 10 else 0)
  for (taxon in rownames(clr)) {
    for (term in names(variants)) {
      job <- paste(term, taxon, sep = "_")
      dir.create(file.path(out, job), showWarnings = FALSE)
      other <- setdiff(names(variants), term)
      prepare_gemma_inputs(clr[taxon, metadata$fastqID], metadata, fam, c("age", "sex", other),
                           "QT", file.path(out, job, job))
      jobs[[job]] <- data.frame(job, variant = unname(variants[term]))
    }
  }
}
write_plain(do.call(rbind, jobs), file.path(out, "jobs.tsv"))
