#!/usr/bin/env Rscript

# Figure S1B: the weighted UniFrac PCoA of Figure 1D (655 survey samples), coloured by the relative
# abundance (log10) of each of the 12 top species. 6 rows x 4 plots: each row is two species, each on
# PCo1/PCo2 then PCo3/PCo4. The axis titles give r2, the squared Pearson correlation between
# log10(% + 0.001) abundance and that PCo axis. Colour key below the plots.
#
# Rscript figureS1.01_pcoa_all_species.R
# R packages: ggplot2

source("utils/figure1_urbanicity.R")

out <- "figureS1_results"
dir.create(out, showWarnings = FALSE)
logab <- function(taxid) log10(as.numeric(abundance[paste0("taxid_", taxid), ]) * 100 + 1e-3)

# ====================================
# ===== Step: One PCoA per species and PCo pair
# ====================================
# 6 rows x 4 plots: each row is two species, each on PCo1/2 then PCo3/4; r2 in the axis titles
axis_lab <- function(taxid, k) bquote("PCo" * .(k) ~ (r^2 == .(sprintf("%.2f", cor(logab(taxid), pcoa$vectors[, k])^2))))
cell <- function(name, taxid, a, b) {
  xb <- if (a == 1) c(-0.4, 0, 0.4) else c(-0.4, -0.2, 0)
  pcoa_panel(taxid, a, b) + nokey + scale_x_continuous(breaks = xb) +
    labs(x = axis_lab(taxid, a), y = axis_lab(taxid, b)) +
    ggtitle(bquote(italic(.(name)) ~ "– PCo" * .(a) * "/" * .(b))) +
    theme(plot.title = element_text(size = 18, hjust = 0.5, margin = margin(b = 4)),
          axis.text = element_text(size = 16), axis.title = element_text(size = 19),
          plot.margin = margin(8, 10, 4, 4))
}
plots <- unlist(lapply(names(sp), function(n) list(cell(n, sp[[n]], 1, 2), cell(n, sp[[n]], 3, 4))), recursive = FALSE)
key <- {
  g <- ggplotGrob(pcoa_panel(sp[[1]], 1, 2) +
                    labs(colour = "Relative abundance (%), log10 scale") +
                    theme(legend.position = "bottom", legend.direction = "horizontal",
                          legend.title = element_text(size = 20, vjust = 0.8),
                          legend.key.width = unit(2.2, "cm"), legend.key.height = unit(0.6, "cm")))
  i <- which(g$layout$name == "guide-box-bottom")
  if (!length(i)) i <- which(g$layout$name == "guide-box")   # ggplot2 < 3.5
  g$grobs[[i]]
}
nr <- 6; nc <- 4; cw <- 3.6; keyh <- 1.0
draw <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(nr + 1, nc, heights = unit(c(rep(cw, nr), keyh), "in"))))
  for (i in seq_along(plots))
    print(plots[[i]], vp = viewport(layout.pos.row = (i - 1) %/% nc + 1, layout.pos.col = (i - 1) %% nc + 1))
  pushViewport(viewport(layout.pos.row = nr + 1, layout.pos.col = 1:nc)); grid.draw(key); popViewport()
}
png(file.path(out, "figS1B_pcoa_all_species.png"), width = nc * cw, height = nr * cw + keyh, units = "in", res = 200, bg = "transparent")
draw(); invisible(dev.off())
cairo_pdf(file.path(out, "figS1B_pcoa_all_species.pdf"), width = nc * cw, height = nr * cw + keyh, bg = "white")
draw(); invisible(dev.off())
