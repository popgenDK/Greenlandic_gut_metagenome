# Shared tables and plot functions for the Figure 1 scripts (figure1.*.R): the 17 sampling locations,
# the 12 most abundant species, colours, and the labelled map of Greenland.

# ====================================
# ===== Sampling locations
# ====================================
# Coordinates from OpenStreetMap Nominatim (by name within Greenland); the two Aappilattoq entries are
# the settlements near Upernavik (Upv) and near Nanortalik (Nan). Type: the capital (Nuuk), towns and
# rural settlements, as in data/location_type.tsv. Label positions (km, EPSG:3413) were set by hand.
loc <- data.frame(
  name = c("Kullorsuaq", "Innaarsuit", "Aappilattoq_Upv", "Upernavik", "Ilulissat",
           "Qasigiannguit", "Aasiaat", "Sisimiut", "Maniitsoq", "Nuuk", "Narsaq",
           "Qaqortoq", "Eqalugaarsuit", "Aappilattoq_Nan", "Nanortalik",
           "Narsarmijit", "Tasiilaq"),
  lat  = c(74.5791, 73.2003, 72.8833, 72.7847, 69.2197, 68.8203, 68.7096, 66.9372,
           65.4174, 64.1767, 60.9127, 60.7182, 60.6237, 60.1508, 60.1400, 60.0049,
           65.6141),
  lon  = c(-57.2198, -56.0095, -55.5980, -56.1470, -51.0986, -51.1919, -52.8513,
           -53.6665, -52.8968, -51.7361, -46.0453, -46.0385, -45.9100, -44.2851,
           -45.2429, -44.6646, -37.6392),
  labX = c(-230, -230, -230, -230, -120, -120, -450, -450, -450, -450, -250, -250, -250,
           150, -250, 150, 430),
  labY = c(-1500, -1680, -1860, -2040, -2230, -2410, -2380, -2550, -2710, -2870,
           -3050, -3220, -3390, -3230, -3560, -3450, -2659),
  stringsAsFactors = FALSE
)
loc_type <- read.delim("data/location_type.tsv", stringsAsFactors = FALSE)
loc$type <- loc_type$location_type[match(loc$name, loc_type$location_cat)]
stopifnot(!anyNA(loc$type))
loc$label <- gsub("_", " ", loc$name)

# Marker shape and colour per type: capital navy square, town orange circle, settlement sky-blue triangle
typePch <- c(Nuuk = 22, Town = 21, Rural = 24)
typeCol <- c(Nuuk = "#1B3A5C", Town = "#E69F00", Rural = "#56B4E9")
typeFont <- c(Nuuk = 2, Town = 1, Rural = 3)          # Nuuk bold, rural settlements italic

# ====================================
# ===== The 12 most abundant species (Kraken2), with NCBI taxid and colour
# ====================================
top12 <- data.frame(
  name  = c("Phocaeicola vulgatus", "Bacteroides uniformis", "Faecalibacterium prausnitzii",
            "Agathobacter rectalis", "Segatella copri", "Alistipes putredinis",
            "Collinsella aerofaciens", "Roseburia faecis", "Blautia wexlerae",
            "Bifidobacterium adolescentis", "Bifidobacterium longum", "Alistipes onderdonkii"),
  taxid = c(821, 820, 853, 39491, 165179, 28117, 74426, 301302, 418240, 1680, 216816, 328813),
  col   = c("#FFFFB3", "#BEBADA", "#8DD3C7", "#7922C2", "#80B1D3", "#979CFF",
            "#FB8072", "#F4C780", "#939176", "#FDB462", "#E41A1C", "#B3DE69"),
  stringsAsFactors = FALSE
)

# Inuit ancestry colours: red (0, European) through purple to blue (1, Inuit)
admixPal <- colorRampPalette(c("#C51B1B", "#7B3294", "#2166AC"))(101)

# ====================================
# ===== Helpers
# ====================================
# Save a plot as pdf and transparent png
savePlot <- function(file, width, height, fun) {
  pdf(paste0(file, ".pdf"), width = width, height = height)
  fun()
  dev.off()
  png(paste0(file, ".png"), width = width, height = height, units = "in", res = 250, bg = "transparent")
  fun()
  dev.off()
}

# Key for the location types
typeKey <- function(x, cex = 1.95, labels = names(typePch), ...)
  legend(x, legend = labels, pch = typePch, pt.bg = typeCol[names(typePch)], col = "grey20",
         pt.cex = 1.5 * cex, cex = cex, bty = "n", text.font = typeFont[names(typePch)], ...)

# Map of Greenland (polar stereographic, EPSG:3413) with the sampling locations, leader lines and
# labels "name (n)" on white boxes; n = samples per location (named vector in loc$name order)
drawMap <- function(n, cex = 1.95, xlim = c(-1250, 1380), ylim = c(-3620, -680)) {
  suppressPackageStartupMessages({ library(maps); library(mapdata); library(sf) })
  sf_use_s2(FALSE)
  gl <- st_transform(st_set_crs(st_as_sf(map("worldHires", "Greenland", fill = TRUE, plot = FALSE)), 4326), "EPSG:3413")
  xy <- st_coordinates(st_transform(st_as_sf(loc, coords = c("lon", "lat"), crs = 4326), "EPSG:3413")) / 1000
  par(oma = c(0, 0, 3, 0), mar = c(0.2, 0.2, 0.2, 0.2))
  plot(st_geometry(gl) / 1000, border = "grey20", lwd = 1, xlim = xlim, ylim = ylim)
  segments(xy[, "X"], xy[, "Y"], loc$labX, loc$labY, col = "grey45", lwd = 0.8)
  points(xy[, "X"], xy[, "Y"], pch = typePch[loc$type], bg = typeCol[loc$type], col = "grey20", cex = 2)
  txt <- paste0(loc$label, " (", n[loc$name], ")")
  left <- loc$labX < xy[, "X"]
  font <- typeFont[loc$type]
  off <- 0.25 * strwidth("M", cex = cex)
  w <- mapply(function(t, f) strwidth(t, cex = cex, font = f), txt, font)
  h <- mapply(function(t, f) strheight(t, cex = cex, font = f), txt, font)
  x0 <- ifelse(left, loc$labX - off - w, loc$labX + off)
  rect(x0 - 0.4 * off, loc$labY - 0.75 * h, x0 + w + 0.4 * off, loc$labY + 0.75 * h,
       col = adjustcolor("white", 0.85), border = NA)
  text(loc$labX, loc$labY, txt, pos = ifelse(left, 2, 4), offset = 0.25, cex = cex, font = font)
}
