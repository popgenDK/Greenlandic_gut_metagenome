#!/usr/bin/env Rscript

# ====================================
# ===== Step: Inputs and settings
# ====================================
metadata <- readRDS("metadata.rds")
# The sample information including sex, age, bmi, as well as genomic ancestry proportion (Inuit admixture)
abundance <- as.matrix(readRDS("abundance.rds"))
# The Kraken2 abundance matrix/dataframe of selected species

SQLFILE <- "taxonomizr/accessionTaxa.sql"
# The SQL database required by taxonomizr (used for Unifrac distance estimation)

# ====================================
# ===== Step: Calculate Shannon diversity from all species
# ====================================
shannon <- vegan::diversity(t(abundance[, metadata$fastqID, drop = FALSE]), index = "shannon")

# ====================================
# ===== Step: Prepare selected species and their NCBI taxonomy tree
# ====================================
stopifnot(!anyDuplicated(metadata$fastqID), all(metadata$fastqID %in% colnames(abundance)))
abundance <- abundance[, metadata$fastqID, drop = FALSE]
rownames(abundance) <- sub("^taxid_", "", rownames(abundance))
taxonomy <- taxonomizr::getTaxonomy(rownames(abundance), sqlFile = SQLFILE, getNames = FALSE)
taxonomy <- taxonomy[!is.na(taxonomy[, "species"]), , drop = FALSE]
tree <- ape::read.tree(text = taxonomizr::makeNewick(taxonomy))
tree <- ape::keep.tip(tree, intersect(tree$tip.label, rownames(abundance)))
tree$edge.length <- rep(0.1, nrow(tree$edge))
abundance <- abundance[tree$tip.label, , drop = FALSE]

# ====================================
# ===== Step: Calculate weighted UniFrac distances and principal coordinates
# ====================================
distances <- rbiom::beta.div(abundance, tree = tree, method = "unifrac", weighted = TRUE)
# pcoa: all 684 samples (Fig. 3C); pcoa_survey: the 655 population-survey samples only (Fig. 1D, Fig. S10)
survey <- metadata$fastqID[metadata$Project == "GR"]
saveRDS(list(shannon = shannon, distances = distances, pcoa = ape::pcoa(as.matrix(distances)),
             pcoa_survey = ape::pcoa(as.matrix(distances)[survey, survey])),
        "diversity.rds")
