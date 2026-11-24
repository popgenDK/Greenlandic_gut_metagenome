############################################################################
## analysis.R
##
## Variance-partition comparison of 7 models, built on the data objects that
## demo.R saved (metadata.rds / abundance.rds).  The calculation pattern, the
## helper `run_varpart()`, the colour scheme and the violin figure follow
## demo.R as closely as possible; only the data entry point (rds instead of
## the in-memory objects) and the output paths (current working directory)
## were changed.
##
##   base_f             = LCT + age + bmi + sex + SI
##   diet_model         = base_f + diet
##   ancestry_model     = base_f + ancestry (INUadmix)
##   location_model     = base_f + location
##   diet_anc_model     = base_f + diet + ancestry
##   diet_loc_model     = base_f + diet + location
##   ancestry_loc_model = base_f + ancestry + location
##   full_model_loc     = base_f + diet + ancestry + location
##
## Two figures are produced:
##   (1) variance_partition_model_comparison.png
##       all 8 food groups + ancestry + geography (summed over the location
##       dummies) + the remaining covariates of the full model
##   (2) variance_partition_location_detail.png
##       traditional diet + fruit/vegetables + ancestry + every single
##       location_catXXX dummy shown separately
##
## analysis_nofoodfest.R reuses this script through two settings.
##   exclude_locations lists the GR_location values to exclude (default is none).
##   out_suffix is appended to output filenames (empty by default).
############################################################################

## ---- 0. locale (the food variable names contain Danish characters) --------
if (!isTRUE(l10n_info()$`UTF-8`)) {
  for (lc in c("en_US.UTF-8", "C.UTF-8", "en_DK.UTF-8", "da_DK.UTF-8")) {
    if (suppressWarnings(Sys.setlocale("LC_ALL", lc)) != "") break
  }
}
if (!isTRUE(l10n_info()$`UTF-8`))
  stop("A UTF-8 locale is required (food variable names are non-ASCII).")

suppressPackageStartupMessages(library(variancePartition))
source("fit_variance_partition.R", local = TRUE)

if (!exists("exclude_locations")) exclude_locations <- character(0)
if (!exists("out_suffix"))        out_suffix        <- ""

## ---- 1. data -----------------------------
vp_metadf               <- readRDS("variance_metadata.rds")           # samples x covariates
tool_prof.S.filt.clr_qt <- t(readRDS("variance_abundance.rds"))       # taxa x samples
tool_abbr               <- "krak"

## Optional location exclusion, as in the commented line in demo.R
if (length(exclude_locations)) {
  keep <- !(as.character(vp_metadf$location_cat) %in% exclude_locations)
  cat("Excluding", paste(exclude_locations, collapse = ", "), ":",
      sum(!keep), "samples removed,", sum(keep), "kept\n")
  vp_metadf <- vp_metadf[keep, ]
  vp_metadf$location_cat <- droplevels(vp_metadf$location_cat)
}
tool_prof.S.filt.clr_qt <- tool_prof.S.filt.clr_qt[, rownames(vp_metadf)]

## ---- food groups (verbatim from demo.R) -----------------------------------
pheno_meat <- c("fjerkræ", "kødpålæg", "svinekød", "lam", "oksekød", "fiskepålæg")
pheno_traditional_meat <- c("ammassat", "sæl", "ørred", "hval", "spæk", "andenfisk", "fuglevildt", "rensdyr_moskus", "tørret_fisk_og_kød", "torsk", "mattak", "hellefisk")
pheno_fruit <- c("æbler_pærer_bananer", "blandedegrøntsager", "kartofler", "gulerødder", "appelsiner_grapefrugt", "tomat", "frugtjuice", "andenfriskfrugt", "kål", "bær")
pheno_other_food <- c("Coffee_cups_daily", "pizza_burger", "sukkerikaffeogte", "sodavand", "chips", "pasta", "franskbrød", "pommesfrites", "saftevand", "ost", "Dairy_products", "rugbrød", "slik", "morgenmadsprodukter", "ris", "havregrød", "kage", "færdigretter")

pheno_other_food_grain <- c("pasta", "franskbrød", "rugbrød", "morgenmadsprodukter", "ris", "havregrød")
pheno_other_food_fastfood <- c("pizza_burger", "færdigretter", "chips", "pommesfrites")
pheno_other_food_sugar <- c("sukkerikaffeogte", "kage", "saftevand", "sodavand", "slik")
pheno_other_food_dairy <- c("ost", "Dairy_products")
pheno_other_food_caf <- c("Coffee_cups_daily")
foods <- c(pheno_meat, pheno_traditional_meat, pheno_fruit, pheno_other_food)

stopifnot(all(foods %in% colnames(vp_metadf)))

## ---- colours (verbatim from demo.R) ---------------------------------------
col_diet     <- "#a3a380"  # Diet only (without ancestry or geography)
col_diet_anc <- "#bb8588"  # Diet + Ancestry
col_diet_geo <- "#d4a373"  # Diet + geo
col_full     <- "#6d597a"  # Diet + Ancestry + geo (full model)
col_anc      <- "#3283a8"  # Ancestry only
col_anc_geo  <- "#8ecae6"  # Ancestry + geo
col_geo      <- "#e76f51"  # Geography only

lm_out_dir   <- paste0("varpart_results", gsub("\\.", "_", out_suffix))
plot_out_fn  <- paste0("variance_partition_model_comparison", out_suffix, ".png")
plot_out_fn2 <- paste0("variance_partition_location_detail", out_suffix, ".png")

## Location indicator columns. Exclude location_cat and indicators that are always zero after filtering.
loc_vars <- setdiff(grep("^location_cat", colnames(vp_metadf), value = TRUE), "location_cat")
loc_vars <- loc_vars[sapply(vp_metadf[, loc_vars, drop = FALSE], function(x) length(unique(x)) > 1)]

## Fixed food groups named after the corresponding sum columns
diet_groups <- list(
  sum_other_meat       = pheno_meat,
  sum_traditional_meat = pheno_traditional_meat,
  sum_fruit            = pheno_fruit,
  sum_other_grain      = pheno_other_food_grain,
  sum_other_fastfood   = pheno_other_food_fastfood,
  sum_other_sugar      = pheno_other_food_sugar,
  sum_other_dairy      = pheno_other_food_dairy,
  sum_other_caf        = pheno_other_food_caf,
  sum_location         = loc_vars
)

## ---- 1. Fit one model and summarize variance by group ----------------------
run_varpart <- function(formula_text, output_fname,
                        metadf = vp_metadf,
                        otudf = tool_prof.S.filt.clr_qt,
                        output_dir = lm_out_dir,
                        groups = diet_groups,
                        force_redo = TRUE) {
  vars <- unlist(strsplit(gsub("^~\\s*", "", formula_text), "\\s*\\+\\s*"))
  lm_metadf <- metadf[, vars, drop = FALSE]
  lm_otudf <- otudf[, rownames(lm_metadf)]
  res <- lm_da_wrap_variance_partition(
    lm_otudf, lm_metadf, formula_text,
    abun_tool = tool_abbr, transform = "CLR_QT",
    output_dir = output_dir, output_fname = output_fname,
    make_dir = TRUE, write.file = TRUE, abun_stats = FALSE, force_redo = force_redo)
  vp <- reshape(res[, c("TAXNAME", "covariate", "variance_partition")],
                idvar = "TAXNAME", timevar = "covariate",
                direction = "wide", v.names = "variance_partition")
  colnames(vp) <- sub("variance_partition.", "", colnames(vp), fixed = TRUE)
  rownames(vp) <- vp$TAXNAME
  vp$TAXNAME <- NULL
  vp$Unexplained <- 1 - rowSums(vp)

  # Sum each group's columns when the model includes them all.
  for (g in names(groups)) {
    cols <- groups[[g]]
    if (all(cols %in% colnames(vp))) vp[[g]] <- rowSums(vp[, cols, drop = FALSE])
  }
  vp
}

## ---- 2. Define and fit the models ------------------------------------------
base_f <- "~LCT+age+bmi+sex+SI"
diet_f <- paste(foods, collapse = "+")
loc_f  <- paste(loc_vars, collapse = "+")

lm_da_all_diet_model_varpart_krak         <- run_varpart(paste0(base_f, "+", diet_f),                      "lm_da.diet_model.krak.tsv")
lm_da_all_ancestry_model_varpart_krak     <- run_varpart(paste0(base_f, "+INUadmix"),                      "lm_da.ancestry_model.krak.tsv")
lm_da_all_location_model_varpart_krak     <- run_varpart(paste0(base_f, "+", loc_f),                       "lm_da.location_model.krak.tsv")
lm_da_all_diet_anc_model_varpart_krak     <- run_varpart(paste0(base_f, "+INUadmix+", diet_f),             "lm_da.diet_anc_model.krak.tsv")
lm_da_all_diet_loc_model_varpart_krak     <- run_varpart(paste0(base_f, "+", diet_f, "+", loc_f),          "lm_da.diet_loc_model.krak.tsv")
lm_da_all_ancestry_loc_model_varpart_krak <- run_varpart(paste0(base_f, "+INUadmix+", loc_f),              "lm_da.ancestry_loc_model.krak.tsv")
lm_da_all_full_model_loc_varpart_krak     <- run_varpart(paste0(base_f, "+INUadmix+", diet_f, "+", loc_f), "lm_da.full_model_loc.krak.tsv")

## ---- 3. Combine results into a wide table ----------------------------------
## Food groups follow the order of the labels in the plot.
food_src <- c("Traditional diet\n(meat&fish)" = "sum_traditional_meat",
              "Other\nmeat&fish"              = "sum_other_meat",
              "Dairy"                         = "sum_other_dairy",
              "Fast food"                     = "sum_other_fastfood",
              "Grains"                        = "sum_other_grain",
              "Fruits and\nVegetables"        = "sum_fruit",
              "Sweets"                        = "sum_other_sugar",
              "Coffee"                        = "sum_other_caf")

ids <- Reduce(intersect, lapply(list(
  lm_da_all_diet_model_varpart_krak, lm_da_all_ancestry_model_varpart_krak,
  lm_da_all_location_model_varpart_krak, lm_da_all_diet_anc_model_varpart_krak,
  lm_da_all_diet_loc_model_varpart_krak, lm_da_all_ancestry_loc_model_varpart_krak,
  lm_da_all_full_model_loc_varpart_krak), rownames))

violin_df <- data.frame(row.names = ids)
## Diet models (Diet only / Diet + Ancestry / Diet + Geography / Full model)
for (v in names(food_src)) {
  violin_df[[paste0("diet.", v)]]     <- lm_da_all_diet_model_varpart_krak[ids, food_src[v]]
  violin_df[[paste0("diet_anc.", v)]] <- lm_da_all_diet_anc_model_varpart_krak[ids, food_src[v]]
  violin_df[[paste0("diet_geo.", v)]] <- lm_da_all_diet_loc_model_varpart_krak[ids, food_src[v]]
  violin_df[[paste0("full.", v)]]     <- lm_da_all_full_model_loc_varpart_krak[ids, food_src[v]]
}
## Ancestry models (Ancestry only / Diet + Ancestry / Ancestry + Geography / Full model)
violin_df$anc_only.INUadmix <- lm_da_all_ancestry_model_varpart_krak[ids, "INUadmix"]
violin_df$diet_anc.INUadmix <- lm_da_all_diet_anc_model_varpart_krak[ids, "INUadmix"]
violin_df$anc_geo.INUadmix  <- lm_da_all_ancestry_loc_model_varpart_krak[ids, "INUadmix"]
violin_df$full.INUadmix     <- lm_da_all_full_model_loc_varpart_krak[ids, "INUadmix"]
## Geography models (Geography only / Full model)
violin_df$geo_only.location <- lm_da_all_location_model_varpart_krak[ids, "sum_location"]
violin_df$full.location     <- lm_da_all_full_model_loc_varpart_krak[ids, "sum_location"]
## Other covariates in the full model
violin_df[, c("full.LCT", "full.SI", "full.sex", "full.age", "full.bmi")] <-
  lm_da_all_full_model_loc_varpart_krak[ids, c("LCT", "SI", "sex", "age", "bmi")]

box_cols <- c(rep(c(col_diet, col_diet_anc, col_diet_geo, col_full), length(food_src)), # diet
              c(col_anc, col_diet_anc, col_anc_geo, col_full),                          # ancestry
              c(col_geo, col_full),                                                     # geography
              rep(col_full, 5))                                                         # other covariates

## ---- 4. Violin plot function (base R) ---------------------------------------
violin_plot_df <- function(df, draw_points = FALSE, box_col = "grey80",
                           point_col = adjustcolor("black", 0.4), point_cex = 0.5,
                           point_pch = 16, draw_mean = FALSE, border_lwd = 1,
                           mean_col = "Red", ylim = NULL, cex.axis = 1, cex.lab = 1,
                           cex.main = 1, las = 1, main = "", ylab = "", width = 0.42,
                           jitter_width = 0.14, ylim_expand = 0, ...) {
  df <- as.data.frame(df)
  n <- ncol(df)
  box_col <- rep_len(box_col, n)
  dens <- lapply(seq_len(n), function(i) density(df[[i]][is.finite(df[[i]])]))
  if (is.null(ylim)) ylim <- range(unlist(lapply(dens, `[[`, "x")), na.rm = TRUE)
  ylim[2] <- ylim[2] + ylim_expand * diff(ylim)   # Leave space for the legend above the plot.
  plot(NA, xlim = c(0.4, n + 0.6), ylim = ylim, axes = FALSE, xlab = "", ylab = "")
  axis(2, las = las, cex.axis = cex.axis, lwd = border_lwd)
  title(ylab = ylab, cex.lab = cex.lab, main = main, cex.main = cex.main)
  stats <- lapply(seq_len(n), function(i) {
    y <- df[[i]][is.finite(df[[i]])]
    d <- dens[[i]]
    xs <- d$y / max(d$y) * width
    polygon(c(i - xs, rev(i + xs)), c(d$x, rev(d$x)),
            col = box_col[i], border = "black", lwd = border_lwd)
    qs <- quantile(y, c(0.25, 0.5, 0.75))
    rect(i - 0.055, qs[1], i + 0.055, qs[3], col = "black", border = NA)
    points(i, qs[2], pch = 21, col = "black", bg = "white", cex = point_cex * 2, lwd = border_lwd)
    if (draw_points)
      points(jitter(rep(i, length(y)), amount = jitter_width), y,
             col = point_col, pch = point_pch, cex = point_cex)
    if (draw_mean)
      segments(i - width * 0.8, mean(y), i + width * 0.8, mean(y),
               col = mean_col, lwd = max(2, border_lwd * 3))
    c(mean = mean(y), median = qs[2], q25 = qs[1], q75 = qs[3])
  })
  invisible(setNames(as.data.frame(do.call(rbind, stats)), c("mean", "median", "q25", "q75")))
}

## Gray group bands and labels
draw_group_bands <- function(grp_start, grp_end, grp_lab, cex = 2.6, srt = 20) {
  usr <- par("usr"); yr <- diff(usr[3:4])
  y_rect_top <- usr[3] - 0.04 * yr   # Top edge of the gray band, relative to the plot border
  y_rect_bot <- usr[3] - 0.07 * yr   # Bottom edge of the gray band
  y_lab      <- usr[3] - 0.10 * yr   # Label position
  rect(grp_start - 0.4, y_rect_bot, grp_end + 0.4, y_rect_top,
       col = rep(c("#E1E1E1", "#B9B9B9"), length.out = length(grp_start)),
       xpd = TRUE, border = "transparent")
  text((grp_start + grp_end) / 2, y_lab, grp_lab, adj = c(0.5, 1),
       cex = cex, col = "Black", srt = srt, xpd = TRUE)
  invisible(y_lab)
}

## ---- 5. Figure 1 (all food groups, ancestry and combined geography) ---------
png(plot_out_fn, width = 3400, height = 1300)
par(mar = c(16, 18, 10, 8), mgp = c(5, 1, 0))
viol <- violin_plot_df(violin_df * 100, draw_points = TRUE, box_col = box_cols, cex.axis = 4,
                       ylab = "Variance partition (%)", cex.lab = 4,
                       main = "Summed variance partition", cex.main = 5,
                       point_col = adjustcolor("Black", 0.4), point_cex = 0.5, point_pch = 16,
                       las = 1, draw_mean = TRUE, border_lwd = 2, ylim_expand = 0.12)

n_food    <- length(food_src)
grp_start <- c(seq(1, 4 * n_food - 3, by = 4), 4 * n_food + 1, 4 * n_food + 5)
grp_end   <- c(seq(4, 4 * n_food,     by = 4), 4 * n_food + 4, 4 * n_food + 6)
grp_lab   <- c(names(food_src), "Ancestry", "Geography")
y_lab <- draw_group_bands(grp_start, grp_end, grp_lab,
                          cex = c(2.3, rep(2.6, length(grp_lab) - 1)))
text(4 * n_food + 7:11, y_lab, c("LCT", "SI", "Sex", "Age", "BMI"), adj = c(0.5, 1),
     cex = 2.6, col = "Black", srt = 20, xpd = TRUE)

y_top <- par("usr")[4]
legend(4.5, y_top * 0.64, legend = c("mean"), bty = "n", col = "Red", lty = 1, lwd = 9,
       pch = NA, cex = 3, x.intersp = 0.4)
legend(4.7, y_top,
       legend = c("Diet only", "Diet + Ancestry", "Diet + Geography",
                  "Full model (Diet + Ancestry + Geography)",
                  "Ancestry only", "Ancestry + Geography", "Geography only"),
       fill = c(col_diet, col_diet_anc, col_diet_geo, col_full, col_anc, col_anc_geo, col_geo),
       col = "transparent", cex = 3, bty = "n", xpd = TRUE, ncol = 2, x.intersp = 0.5)
dev.off()

## ---- 6. Figure 2 (traditional diet, fruit, ancestry and each location) --------
focus_food <- c("Traditional diet\n(meat&fish)" = "sum_traditional_meat",
                "Fruits and\nVegetables"        = "sum_fruit")

violin_df2 <- data.frame(row.names = ids)
for (v in names(focus_food)) {
  violin_df2[[paste0("diet.", v)]]     <- lm_da_all_diet_model_varpart_krak[ids, focus_food[v]]
  violin_df2[[paste0("diet_anc.", v)]] <- lm_da_all_diet_anc_model_varpart_krak[ids, focus_food[v]]
  violin_df2[[paste0("diet_geo.", v)]] <- lm_da_all_diet_loc_model_varpart_krak[ids, focus_food[v]]
  violin_df2[[paste0("full.", v)]]     <- lm_da_all_full_model_loc_varpart_krak[ids, focus_food[v]]
}
violin_df2$anc_only.INUadmix <- lm_da_all_ancestry_model_varpart_krak[ids, "INUadmix"]
violin_df2$diet_anc.INUadmix <- lm_da_all_diet_anc_model_varpart_krak[ids, "INUadmix"]
violin_df2$anc_geo.INUadmix  <- lm_da_all_ancestry_loc_model_varpart_krak[ids, "INUadmix"]
violin_df2$full.INUadmix     <- lm_da_all_full_model_loc_varpart_krak[ids, "INUadmix"]
## Each location indicator (Geography only / Full model)
for (lv in loc_vars) {
  violin_df2[[paste0("geo_only.", lv)]] <- lm_da_all_location_model_varpart_krak[ids, lv]
  violin_df2[[paste0("full.", lv)]]     <- lm_da_all_full_model_loc_varpart_krak[ids, lv]
}

box_cols2 <- c(rep(c(col_diet, col_diet_anc, col_diet_geo, col_full), length(focus_food)),
               c(col_anc, col_diet_anc, col_anc_geo, col_full),
               rep(c(col_geo, col_full), length(loc_vars)))

png(plot_out_fn2, width = 3400, height = 1300)
par(mar = c(18, 18, 10, 8), mgp = c(5, 1, 0))
viol2 <- violin_plot_df(violin_df2 * 100, draw_points = TRUE, box_col = box_cols2, cex.axis = 3.5,
                        ylab = "Variance partition (%)", cex.lab = 3.5,
                        main = "Variance partition: diet, ancestry and each location",
                        cex.main = 4, point_col = adjustcolor("Black", 0.4), point_cex = 0.5,
                        point_pch = 16, las = 1, draw_mean = TRUE, border_lwd = 2,
                        ylim_expand = 0.3)

n_head     <- length(focus_food) + 1                      # Two food groups and ancestry, with four violins each
grp_start2 <- c(seq(1, 4 * n_head - 3, by = 4), seq(4 * n_head + 1, by = 2, length.out = length(loc_vars)))
grp_end2   <- c(seq(4, 4 * n_head,     by = 4), seq(4 * n_head + 2, by = 2, length.out = length(loc_vars)))
grp_lab2   <- c(names(focus_food), "Ancestry", sub("^location_cat", "", loc_vars))
draw_group_bands(grp_start2, grp_end2, grp_lab2,
                 cex = c(rep(2.2, n_head), rep(2.0, length(loc_vars))), srt = 30)

y_top <- par("usr")[4]
legend(23, y_top, legend = c("mean"), bty = "n", col = "Red", lty = 1, lwd = 9,
       pch = NA, cex = 2.6, x.intersp = 0.4)
legend(1, y_top,
       legend = c("Diet only", "Diet + Ancestry", "Diet + Geography",
                  "Full model (Diet + Ancestry + Geography)",
                  "Ancestry only", "Ancestry + Geography", "Geography only"),
       fill = c(col_diet, col_diet_anc, col_diet_geo, col_full, col_anc, col_anc_geo, col_geo),
       col = "transparent", cex = 2.6, bty = "n", xpd = TRUE, ncol = 2, x.intersp = 0.5)
dev.off()

## ---- 7. Numerical summary ---------------------------------------------------
write_summary <- function(viol_stats, df, fname) {
  ## violin_plot_df(df * 100) returns statistics already expressed as percentages.
  tab <- data.frame(column = gsub("\n", " ", colnames(df)), round(viol_stats, 4), row.names = NULL)
  colnames(tab) <- c("column", "mean_pct", "median_pct", "q25_pct", "q75_pct")
  write.table(tab, file = file.path(lm_out_dir, fname), sep = "\t", quote = FALSE, row.names = FALSE)
  tab
}
write_summary(viol,  violin_df,  "varpart_model_comparison.summary.tsv")
write_summary(viol2, violin_df2, "varpart_location_detail.summary.tsv")

## Total variance explained by each model (1 - Unexplained)
model_list <- list(diet_model         = lm_da_all_diet_model_varpart_krak,
                   ancestry_model     = lm_da_all_ancestry_model_varpart_krak,
                   location_model     = lm_da_all_location_model_varpart_krak,
                   diet_anc_model     = lm_da_all_diet_anc_model_varpart_krak,
                   diet_loc_model     = lm_da_all_diet_loc_model_varpart_krak,
                   ancestry_loc_model = lm_da_all_ancestry_loc_model_varpart_krak,
                   full_model_loc     = lm_da_all_full_model_loc_varpart_krak)
explained <- data.frame(
  model          = names(model_list),
  n_predictors   = sapply(model_list, function(x) sum(!colnames(x) %in% c("Unexplained", names(diet_groups)))),
  mean_explained_pct = round(sapply(model_list, function(x) mean(1 - x[ids, "Unexplained"])) * 100, 3),
  median_explained_pct = round(sapply(model_list, function(x) median(1 - x[ids, "Unexplained"])) * 100, 3),
  row.names = NULL)
write.table(explained, file = file.path(lm_out_dir, "varpart_model_explained_variance.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nn samples =", nrow(vp_metadf), " n taxa =", length(ids),
    " n locations =", length(loc_vars) + 1, "\n")
print(explained)
cat("\nWrote:", plot_out_fn, ",", plot_out_fn2, "and tables in", lm_out_dir, "\n")
