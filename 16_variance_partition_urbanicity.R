#!/usr/bin/env Rscript

# Four-table vegan analysis from Fig5.diet_varpar/analysis_vegan.R.


suppressPackageStartupMessages({
  library(vegan)
  library(ggplot2)
})

set.seed(1234)
NPERM       <- 999
out_dir     <- "vegan_results"
dir.create(out_dir, showWarnings = FALSE)

## ---- 1. data (produced by demo.R) -----------------------------------------
vp_metadf <- readRDS("variance_metadata.rds")      # samples x covariates
Y         <- readRDS("variance_abundance.rds")     # samples x taxa, CLR + quantile transformed
Y         <- Y[rownames(vp_metadf), ]
stopifnot(identical(rownames(Y), rownames(vp_metadf)))

## food groups (same definition as demo.R / analysis.R)
pheno_meat <- c("fjerkræ", "kødpålæg", "svinekød", "lam", "oksekød", "fiskepålæg")
pheno_traditional_meat <- c("ammassat", "sæl", "ørred", "hval", "spæk", "andenfisk", "fuglevildt", "rensdyr_moskus", "tørret_fisk_og_kød", "torsk", "mattak", "hellefisk")
pheno_fruit <- c("æbler_pærer_bananer", "blandedegrøntsager", "kartofler", "gulerødder", "appelsiner_grapefrugt", "tomat", "frugtjuice", "andenfriskfrugt", "kål", "bær")
pheno_other_food <- c("Coffee_cups_daily", "pizza_burger", "sukkerikaffeogte", "sodavand", "chips", "pasta", "franskbrød", "pommesfrites", "saftevand", "ost", "Dairy_products", "rugbrød", "slik", "morgenmadsprodukter", "ris", "havregrød", "kage", "færdigretter")
foods <- c(pheno_meat, pheno_traditional_meat, pheno_fruit, pheno_other_food)
loc_vars <- setdiff(grep("^location_cat", colnames(vp_metadf), value = TRUE), "location_cat")

## ---- 2. the four explanatory tables ---------------------------------------
X_diet <- vp_metadf[, foods, drop = FALSE]
X_anc  <- vp_metadf[, "INUadmix", drop = FALSE]
X_urbani  <- vp_metadf[, loc_vars, drop = FALSE]
X_host <- vp_metadf[, c("LCT", "age", "bmi", "sex", "SI"), drop = FALSE]
tab_lab <- c(X1 = "Diet", X2 = "Ancestry", X3 = "urbanicity", X4 = "Host")

## ---- 3. Colors (from demo.R) -----------------------------------------------
col_diet     <- "#a3a380"
col_diet_anc <- "#bb8588"
col_diet_urbani <- "#d4a373"
col_full     <- "#6d597a"
col_anc      <- "#3283a8"
col_anc_urbani  <- "#8ecae6"
col_urbani      <- "#e76f51"
lighten <- function(x, f = 0.45) {
  rgb(t(255 - (255 - col2rgb(x)) * (1 - f)), maxColorValue = 255)
}

## ---- 4. Fraction extraction ------------------------------------------------
## Fraction labels in varpart4 (see the fract row names in the varpart output)
##   X1 = a e g h k l n o ; X2 = b e f i k l m o
##   X3 = c f g j l m n o ; X4 = d h i j k m n o
## The exclusive pairwise shared fractions are
##   [e] = Diet & Ancestry, [g] = Diet & urbanicity, [f] = Ancestry & urbanicity
frac_letters <- c(letters[1:15], "p")

get_fractions <- function(vpart) {
  fr <- vpart$part$fract$Adj.R.square      # Single tables and combinations. The first four rows are the individual table totals.
  ind <- setNames(vpart$part$indfract$Adj.R.square, frac_letters)
  c("Diet total"              = fr[1],
    "Diet only"               = unname(ind["a"]),
    "Ancestry total"          = fr[2],
    "Ancestry only"           = unname(ind["b"]),
    "urbanicity total"         = fr[3],
    "urbanicity only"          = unname(ind["c"]),
    "Diet & ancestry\nshared" = unname(ind["e"]),
    "Diet & urbanicity\nshared" = unname(ind["g"]),
    "Host covariates\nonly"   = unname(ind["d"]),
    "All four\n(full model)"  = vpart$part$fract$Adj.R.square[nrow(vpart$part$fract)])
}

## ---- 5. Whole-community varpart --------------------------------------------
cat("## varpart on the whole community (", ncol(Y), "taxa )\n")
vp_all <- varpart(Y, X_diet, X_anc, X_urbani, X_host)
print(vp_all)

community_tab <- data.frame(fraction = names(get_fractions(vp_all)),
                            adj_R2 = as.numeric(get_fractions(vp_all)))
community_tab$adj_R2_pct <- round(community_tab$adj_R2 * 100, 4)
write.table(community_tab, file.path(out_dir, "varpart_whole_community.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## All 15 fractions plus the residual
indfract_tab <- data.frame(fraction = rownames(vp_all$part$indfract),
                           Df = vp_all$part$indfract$Df,
                           adj_R2 = vp_all$part$indfract$Adj.R.square,
                           testable = vp_all$part$indfract$Testable)
write.table(indfract_tab, file.path(out_dir, "varpart_whole_community.indfract.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## Venn diagram using vegan's built-in plotting method
png(file.path(out_dir, "varpart_whole_community_venn.png"), width = 1600, height = 1400, res = 160)
plot(vp_all, digits = 2, Xnames = unname(tab_lab), bg = c(col_diet, col_anc, col_urbani, col_full),
     cutoff = 0.005)
title(main = paste0("vegan::varpart, whole community (n = ", nrow(Y), ", ",
                    ncol(Y), " bacteria)\nadjusted R2, fractions < 0.5% not shown"), cex.main = 0.9)
dev.off()

## ---- 6. Permutation tests of the unique fractions (partial RDA) -------------
cat("\n## permutation tests of the unique fractions (partial RDA,", NPERM, "permutations )\n")
unique_sets <- list(
  "Diet | Ancestry+urbanicity+Host"      = list(X = X_diet, Z = cbind(X_anc, X_urbani, X_host)),
  "Ancestry | Diet+urbanicity+Host"      = list(X = X_anc,  Z = cbind(X_diet, X_urbani, X_host)),
  "urbanicity | Diet+Ancestry+Host"      = list(X = X_urbani,  Z = cbind(X_diet, X_anc, X_host)),
  "Host | Diet+Ancestry+urbanicity"      = list(X = X_host, Z = cbind(X_diet, X_anc, X_urbani)))

perm_tab <- do.call(rbind, lapply(names(unique_sets), function(nm) {
  s <- unique_sets[[nm]]
  m <- rda(Y, s$X, s$Z)
  a <- anova(m, permutations = how(nperm = NPERM))
  data.frame(fraction = nm, Df = a$Df[1], Variance = a$Variance[1],
             F = a$F[1], p.value = a$`Pr(>F)`[1])
}))
perm_tab$fdr <- p.adjust(perm_tab$p.value, method = "BH")
print(perm_tab)
write.table(perm_tab, file.path(out_dir, "varpart_permutation_tests.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Shared fractions cannot be tested by permutation.\n")

## ---- 7. Run varpart for each bacterium -------------------------------------
cat("\n## varpart per bacterium (", ncol(Y), "models )\n")
per_bact <- t(sapply(colnames(Y), function(tx) {
  get_fractions(varpart(Y[, tx, drop = FALSE], X_diet, X_anc, X_urbani, X_host))
}))
per_bact <- as.data.frame(per_bact, check.names = FALSE)
write.table(data.frame(taxon = rownames(per_bact), round(per_bact * 100, 6), check.names = FALSE),
            file.path(out_dir, "varpart_per_bacterium.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## ---- 8. Distribution of per-bacterium adjusted R2 (as in vegan_example.png) -
plot_cols <- c("Diet total"               = col_diet,
               "Diet only"                = lighten(col_diet),
               "Ancestry total"           = col_anc,
               "Ancestry only"            = col_anc_urbani,
               "urbanicity total"          = col_urbani,
               "urbanicity only"           = lighten(col_urbani),
               "Diet & ancestry\nshared"  = col_diet_anc,
               "Diet & urbanicity\nshared" = col_diet_urbani,
               "Host covariates\nonly"    = "#B8B8B8")

plot_df <- do.call(rbind, lapply(names(plot_cols), function(v)
  data.frame(fraction = v, adjR2 = per_bact[[v]] * 100)))
plot_df$fraction <- factor(plot_df$fraction, levels = names(plot_cols))

comm_means <- data.frame(fraction = factor(names(plot_cols), levels = names(plot_cols)),
                         value = as.numeric(get_fractions(vp_all)[names(plot_cols)]) * 100)

p <- ggplot(plot_df, aes(x = fraction, y = adjR2, fill = fraction)) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_violin(scale = "width", width = 0.85, colour = "black", linewidth = 0.3) +
  geom_jitter(width = 0.16, size = 0.45, alpha = 0.55, colour = "black") +
  stat_summary(fun = mean, geom = "crossbar", width = 0.6, colour = "red",
               linewidth = 0.4) +
  geom_point(data = comm_means, aes(x = fraction, y = value), inherit.aes = FALSE,
             shape = 23, size = 2.4, fill = "white", colour = "black", stroke = 0.7) +
  scale_fill_manual(values = plot_cols, guide = "none") +
  labs(x = NULL, y = "Adjusted R2 (%)",
       title = paste0("vegan::varpart per bacterium (n = ", nrow(Y), ", ", ncol(Y),
                      " bacteria); red = mean, white diamond = whole community")) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        panel.grid.major.x = element_blank(),
        plot.title = element_text(size = 10))
ggsave(file.path(out_dir, "varpart_vegan_per_bacterium.png"), p, width = 11, height = 5.5, dpi = 200)

## ---- 9. Console summary -----------------------------------------------------
summ <- data.frame(fraction = colnames(per_bact),
                   mean_pct = round(colMeans(per_bact) * 100, 3),
                   median_pct = round(apply(per_bact, 2, median) * 100, 3),
                   max_pct = round(apply(per_bact, 2, max) * 100, 3),
                   whole_community_pct = round(as.numeric(get_fractions(vp_all)) * 100, 3),
                   row.names = NULL)
print(summ)
write.table(summ, file.path(out_dir, "varpart_per_bacterium.summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWrote: varpart_vegan_per_bacterium.png and tables in", out_dir, "\n")

# Original per-species model comparison, with and without Qasigiannguit.
for (exclude in c("", "Qasigiannguit")) {
  model_env <- new.env()
  model_env$exclude_locations <- if (nzchar(exclude)) exclude else character()
  model_env$out_suffix <- if (nzchar(exclude)) ".nofoodfest" else ""
  sys.source("16_variance_partition_models.R", envir = model_env)
}
