#!/usr/bin/env Rscript

# Figure 1E: mean relative abundance (± SEM) of the 12 top species in the capital, towns and rural
# settlements, as group means on faint species-coloured bands. The group key (Capital / Town /
# Settlement) is a separate image.
#
# Rscript figure1.05_species_urbanicity.R
# R packages: ggplot2

source("utils/figure1_urbanicity.R")

out <- "figure1_results"
dir.create(out, showWarnings = FALSE)

# ====================================
# ===== Step: Mean ± SEM per species and urbanicity group
# ====================================
sem <- function(x) sd(x) / sqrt(length(x))
d <- do.call(rbind, lapply(names(sp), function(s) {
  x <- as.numeric(abundance[paste0("taxid_", sp[[s]]), ]) * 100
  rbind(data.frame(species = s, group = grp, mean = tapply(x, metadata$urb, mean), sem = tapply(x, metadata$urb, sem)),
        data.frame(species = s, group = "All", mean = mean(x), sem = sem(x)))
}))
print(d, row.names = FALSE, digits = 3)
write.table(transform(d, mean = round(mean, 3), sem = round(sem, 3)), file.path(out, "fig1E_species_urbanicity.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ====================================
# ===== Step: Dot plot and group key
# ====================================
d$species <- factor(d$species, levels = rev(names(sp)))   # first species at the top
d$y <- as.numeric(d$species)
off <- c(Capital = 0.25, Town = 0, Settlement = -0.25)    # capital on top within a species
d$yg <- d$y + ifelse(d$group %in% grp, off[d$group], 0)
g3 <- d[d$group %in% grp, ]
g3$group <- factor(g3$group, levels = grp)
all <- d[d$group == "All", ]
all$spcol <- spcol[as.character(all$species)]

th <- theme_classic(base_size = 22) +
  theme(axis.text = element_text(size = 18, colour = "black"),
        axis.text.y = element_text(size = 16, face = "italic"),
        axis.title.x = element_text(size = 18, margin = margin(t = 4)),
        axis.ticks.y = element_blank(),
        legend.position = "top", legend.direction = "horizontal",
        legend.margin = margin(0, 0, 0, 0), legend.title = element_blank(),
        legend.text = element_text(size = 15, margin = margin(l = 2, r = 8)),
        legend.key.size = unit(0.45, "cm"),
        plot.margin = margin(8, 22, 2, 2)) + transparent
p <- ggplot(g3) +
  geom_rect(data = all, aes(xmin = -Inf, xmax = Inf, ymin = y - 0.45, ymax = y + 0.45, fill = I(spcol)),
            alpha = 0.3, colour = NA, inherit.aes = FALSE, show.legend = FALSE) +
  geom_errorbarh(aes(y = yg, xmin = mean - sem, xmax = mean + sem), height = 0, linewidth = 0.7) +
  geom_point(aes(mean, yg, shape = group, fill = group), colour = "black", stroke = 0.4, size = 2.6) +
  scale_fill_manual(values = gcol, name = NULL) +
  scale_shape_manual(values = gshape, name = NULL) +
  guides(shape = guide_legend(override.aes = list(size = 4)), fill = guide_legend(override.aes = list(size = 4))) +
  scale_y_continuous(breaks = seq_along(sp), labels = rev(names(sp)), expand = c(0, 0.55)) +
  scale_x_continuous(breaks = 0:6, expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, max(d$mean + d$sem) * 1.05)) +
  labs(x = "Rel. mean abundance (%)", y = NULL) +
  th

save_plot(file.path(out, "fig1E_species_urbanicity"), p + nokey)
save_key(file.path(out, "fig1E_group_key"),
         p + theme(legend.text = element_text(size = 18, margin = margin(l = 3, r = 12)),
                   legend.key.size = unit(0.55, "cm")) +
           guides(shape = guide_legend(override.aes = list(size = 5)),
                  fill = guide_legend(override.aes = list(size = 5))),
         "guide-box-top", pad_w = 0.3)
