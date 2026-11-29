#!/usr/bin/env Rscript

# ===== Plot the results from 08_circular_tree.sh
# Use "replot" for tree_plotdata.rds or "example" for the bundled example.
mode <- commandArgs(trailingOnly = TRUE)
if (!length(mode)) mode <- "plot"
stopifnot(length(mode) == 1L, mode %in% c("plot", "replot", "example"))
out <- Sys.getenv("TREE_OUT", "association_output_for_circular_tree")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

if (mode == "plot") {
  metadata <- readRDS("metadata.rds")
  abundance <- as.matrix(readRDS("abundance.rds"))
  # Selected Kraken2 genus, family and phylum matrices, normalized within rank.
  profiles <- c(list(Species = abundance), readRDS("tree_higher_rank_abundance.rds")[c("Genus", "Family", "Phylum")])
  variants <- c(SI = "chr3:165069176:CCT:C", LCT = "chr2:135851076:G:A.FLIP") # as in 08_circular_tree.01_prepare.R (LCT recoded in the flipped PLINK file)

  # Retained ranks from the Kraken2 NCBI lineage, with label prefixes p__/f__/g__/s__.
  # Columns: node, parent (0 for phyla), rank, label.
  taxonomy <- readRDS("tree_taxonomy.rds")
  taxon_ids <- lapply(profiles, rownames)
  nodes <- sub("^taxid_", "", unlist(taxon_ids, use.names = FALSE))
  stopifnot(!anyDuplicated(nodes), all(nodes %in% taxonomy$node))
  rank <- rep(names(profiles), lengths(taxon_ids))
  taxa <- taxonomy[match(nodes, taxonomy$node), ]
  stopifnot(all(taxa$rank == rank))
  means <- unlist(lapply(profiles, function(x) rowMeans(as.matrix(x)[, metadata$fastqID, drop = FALSE])), use.names = FALSE)
  treenodes <- rbind(data.frame(node = taxa$node, parent = taxa$parent, rank, mean_abun = means),
                     data.frame(node = "0", parent = "0", rank = "root", mean_abun = 1))
  treestats <- do.call(rbind, lapply(names(variants), function(term) {
    values <- lapply(nodes, function(node) {
      job <- paste0(term, "_taxid_", node)
      result <- read.delim(file.path(out, job, paste0(job, ".gemma.rec.assoc.txt")))
      stopifnot(nrow(result) == 1L, result$rs == variants[[term]])
      result
    })
    estimates <- vapply(values, function(x) x$beta, numeric(1))
    se <- vapply(values, function(x) x$se, numeric(1))
    if (term == "LCT") estimates <- -estimates
    pve <- estimates^2 / (estimates^2 + nrow(metadata) * se^2)
    p <- vapply(values, function(x) x$p_score, numeric(1))
    rbind(data.frame(node = nodes, term, label = taxa$label, estimate = estimates, p.value = p,
                     fdr = p.adjust(p, "BH"), pve = pve),
          data.frame(node = "0", term, label = "root", estimate = 0, p.value = 1, fdr = 1, pve = 0))
  }))
  plotdata <- list(treenodes = treenodes, treestats = treestats)
  saveRDS(plotdata, file.path(out, "plotdata.rds"))
}

if (mode == "example") plotdata <- readRDS("08_circular_tree.example.rds")
if (mode == "replot") {
  plotdata <- readRDS("tree_plotdata.rds")
  if (is.null(plotdata$treenodes)) plotdata <- list(treenodes = plotdata[[2]], treestats = plotdata[[3]])
}

source("utils/lightning_base.R")
plot_rank <- c("Phylum", "Family", "Genus", "Species")
breaks <- c(-Inf, -15, -10, -5, -abs(log10(0.05)), abs(log10(0.05)), 5, 10, 15, Inf)
ticks <- c("<1e-15", "<1e-10", "<1e-5", "<5e-2", ">5e-2", "<5e-2", "<1e-5", "<1e-10", "<1e-15")
edge_colors <- c("#133a61", "#2166ac", "#67a9cf", "#d1e5f0", "#fddbc7", "#ef8a62", "#b2182b", "#680f19")
for (term in c("SI", "LCT")) {
  stats <- plotdata$treestats
  si <- term == "SI"
  if (!si) stats$estimate <- -stats$estimate
  tree_df <- form_tree_dataframe(stats, plotdata$treenodes, term)
  if (si) {
    tree_df$label <- sub("s__Limosilactobacillus", "s__L.", tree_df$label)
    tree_df$label <- sub("s__Megasphaera", "s__M.", tree_df$label)
  }
  labels <- tree_df$label[which((tree_df$rank == "Species" & tree_df$fdr < 5e-7) |
                                grepl("^s__Bifidobacterium", tree_df$label))]
  if (si) labels <- c(labels, "g__Bifidobacterium", "p__Bacillota", "p__Actinomycetota")
  tree_df_lightning_plot(
    tree_df, p_term_threshold = 1, plot_rank = plot_rank, label_rank = plot_rank,
    assoc_lgd_title = paste(term, "association"), plot_label = labels, p_term = "fdr",
    logp_lgd_break = breaks, logp_lgd_ticks = ticks,
    figpath = file.path(out, paste0("circular_tree_", term, ".png")),
    fig_width = if (si) 3600 else 2400, fig_height = 1660, fig_res = 150,
    label_innode_cex = 2.2, label_innode_inward = TRUE, label_tip_cex = 3.2,
    lgd_cex = 1.7, lgd_txt_srt = -120, lgd_txt_yoffset = -0.5,
    tip_offset_x = if (si) 0.8 else 2, tip_offset_y = if (si) -0.1 else -0.2,
    innode_offset_y = 0.1, radius_scale = 0.6, rotate_degree = if (si) 0 else 8,
    lgd_height_ratio = 0.1, edge_color_vec = edge_colors, no_sig_col = "#f1f1f1a8",
    par_bg = "transparent", mark_fdr_significant = FALSE,
    node_pos_file = file.path(out, "tree_node_positions.tsv"), save_node_pos = si, load_node_pos = !si)
}
