#!/usr/bin/env Rscript

# Robustness of Figure 6C: refit the five-group model (diet + ancestry + urbanicity + SI + sex/age/BMI)
# leaving out one sampling location at a time (every location except the capital, Nuuk), and report
# for each of the 31 fractions the estimate with all samples and the range over the leave-one-out fits.
#
# Rscript 16_variance_partition.04_leave_one_out.R

source("utils/variance_partition.R")

out <- "variance_partition_results"
dir.create(out, showWarnings = FALSE)

d <- read_variance_inputs()
meta <- d$meta
fractions <- function(keep) {
  f <- all_fractions(d$abund[keep, ], full_model_groups(meta[keep, ], d$foods))
  setNames(f$adjR2_percent, f$fraction)
}

# ====================================
# ===== Step: All samples and leave one location out
# ====================================
all <- all_fractions(d$abund, full_model_groups(meta, d$foods))
towns <- setdiff(levels(droplevels(factor(meta$location_cat))), "Nuuk")
loo <- sapply(towns, function(t) fractions(meta$location_cat != t))
cat("left out one at a time:", length(towns), "locations;", paste(towns, collapse = ", "), "\n")
stopifnot(identical(rownames(loo), all$fraction))

res <- data.frame(fraction = all$fraction, n_groups = all$n_groups, all = round(all$adjR2_percent, 4),
                  loo_min = round(apply(loo, 1, min), 4), loo_max = round(apply(loo, 1, max), 4),
                  min_without = towns[apply(loo, 1, which.min)], max_without = towns[apply(loo, 1, which.max)])
res <- res[order(res$n_groups, -res$all), ]
print(res, row.names = FALSE)
write.table(res, file.path(out, "unique_shared_leave_one_out.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
