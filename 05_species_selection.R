#!/usr/bin/env Rscript

# The script only helps generate plots' drafts, the actual fonts, layouts and sizes of figures in manuscript were manually adjusted without changing the results.

# ====================================
# ===== Step: Inputs and settings
# ====================================
metadata <- readRDS("metadata.rds") # This is the sample metadata file, including sex, age, bmi, etc.

# The following tow inputs are merged bacterial relative abundance (fraction nunber, 0 to 1) from Kraken2+Bracken or MetaPhlAn. Rows are taxonomy ID, columns are sample ID.
kraken <- as.matrix(readRDS("kraken_profile.all_sample.species.fraction.rds"))
metaphlan <- as.matrix(readRDS("metaphlan_profile.all_sample.species.fraction.rds"))
groups <- c("SIP_LP", "SINP", "SIP_LNP") # Ref, SI and LCT genotype groups (metadata$plot_category)

# ====================================
# ===== Step: Calculate prevalence and mean abundance in matched libraries
# ====================================
ids <- metadata$fastqID
stopifnot(!anyDuplicated(ids), all(ids %in% colnames(kraken)), all(ids %in% colnames(metaphlan)))
select <- function(x, samples, prevalence, abundance) {
  stopifnot(length(samples) > 0)
  y <- x[, samples, drop = FALSE]
  rownames(y)[rowMeans(y > 0) > prevalence & rowMeans(y) > abundance]
}
# Strict inequalities follow Methods; archived scripts used inclusive boundaries.

# ====================================
# ===== Step: Select the mGWAS species (reported n = 161)
# ====================================
gwas <- select(kraken, ids, 0.70, 0.0005)

# ====================================
# ===== Step: Apply overall or genotype-specific criteria (Kraken2 n = 178)
# ====================================
downstream <- function(x) {
  selected <- select(x, ids, 0.50, 0.0005)
  for (group in groups) {
    selected <- union(selected, select(x, ids[which(metadata$plot_category == group)], 0.70, 0.001)) # plot category was created according to SI and LCT genotypes
  }
  selected
}
bacteria <- downstream(kraken)

# ====================================
# ===== Step: Include Kraken2 matches in the broader MetaPhlAn reference (n = 215)
# ====================================
support <- union(downstream(metaphlan), intersect(bacteria, rownames(metaphlan)))
saveRDS(list(gwas = gwas, kraken = bacteria, metaphlan = support), "selected_species.rds")
print(lengths(list(gwas = gwas, kraken = bacteria, metaphlan = support)))
