#!/usr/bin/env Rscript

# Figure 1A: map of the 17 sampling locations with the number of samples per location; markers by
# location type (capital, town, rural settlement). The key and "N=655" are separate images at the
# same scale as the map, so they can be placed freely.
#
# Rscript figure1.01_sampling_map.R
# R packages: maps, mapdata, sf

source("utils/figure1_common.R")

out <- "figure1_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: Inputs
# ====================================
metadata <- readRDS("metadata.rds")
# The sample information; GR_location = sampling location of the 655 population-survey participants
# (NA for the intervention study)
metadata <- metadata[!is.na(metadata$GR_location), ]
stopifnot(all(metadata$GR_location %in% loc$name))

# ====================================
# ===== Step: Samples per location and per type
# ====================================
n <- table(factor(metadata$GR_location, levels = loc$name))
nType <- table(factor(loc$type[match(metadata$GR_location, loc$name)], levels = names(typePch)))
print(n)
print(nType)
keyLabels <- paste0(c("Capital", "Town", "Settlement"), " (N=", nType, ")")

# ====================================
# ===== Step: Map, key and N
# ====================================
savePlot(file.path(out, "fig1A_map"), 7, 8, function() drawMap(n))
savePlot(file.path(out, "fig1A_key"), 3.6, 1.3, function() {
  par(mar = c(0, 0, 0, 0)); plot.new()
  typeKey("center", labels = keyLabels)
})
savePlot(file.path(out, "fig1A_N"), 1.7, 0.6, function() {
  par(mar = c(0, 0, 0, 0)); plot.new()
  text(0.5, 0.5, paste0("N=", nrow(metadata)), cex = 1.5 * 1.95)
})
