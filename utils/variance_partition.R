# Shared functions for the variance partition (method 16, Figure 6 and Figure S10).
#
# All quantities are adjusted R2 (R2adj, in %) of linear fits, the same quantities vegan::varpart
# reports, but for any number of predictor groups (varpart takes at most four):
#   R2adj = 1 - (1 - R2) (n - 1) / (n - p - 1),  p = rank of the predictors.
# For a whole community (all responses jointly, i.e. RDA) R2 = explained / total sum of squares over
# all responses; per response, each response's own R2.

# ====================================
# ===== Inputs
# ====================================
# variance_abundance.rds : samples x 178 species, CLR + rank-based inverse normal transformed
# variance_metadata.rds  : samples x covariates (same row order), with INUadmix, SI, sex, age, bmi,
#                          location_cat and the 46 food items
# data/variance_predictors.tsv : food item -> food group (and ancestry / sex / age / BMI)
# data/location_type.tsv       : sampling location -> urbanicity (Nuuk / Town / Rural)

read_variance_inputs <- function() {
  abund <- readRDS("variance_abundance.rds")
  meta <- readRDS("variance_metadata.rds")
  abund <- abund[rownames(meta), , drop = FALSE]
  stopifnot(identical(rownames(abund), rownames(meta)))
  pred <- read.delim("data/variance_predictors.tsv", stringsAsFactors = FALSE, encoding = "UTF-8")
  loc <- read.delim("data/location_type.tsv", stringsAsFactors = FALSE)
  meta$location_type <- factor(loc$location_type[match(meta$location_cat, loc$location_cat)],
                               levels = c("Nuuk", "Town", "Rural"))
  stopifnot(!anyNA(meta$location_type))
  foods <- pred$variable[!pred$group %in% c("Ancestry", "Sex", "Age", "BMI", "unused")]
  list(abund = abund, meta = meta, pred = pred, foods = foods)
}

# The five predictor groups of the full model (urbanicity = Nuuk / town / rural settlement)
full_model_groups <- function(meta, foods) {
  list(Diet = meta[, foods],
       Ancestry = meta[, "INUadmix", drop = FALSE],
       Location = model.matrix(~ location_type, meta)[, -1],
       SI = meta[, "SI", drop = FALSE],
       "Sex/age/BMI" = meta[, c("sex", "age", "bmi")])
}

# ====================================
# ===== Optional responses: MetaCyc pathways and UniFrac
# ====================================
# HUMAnN3 pathway abundances joined over samples (humann_join_tables of the per-sample
# *_pathabundance.tsv files, method 4): community-level rows only (rows split by species, with "|",
# dropped), UNMAPPED and UNINTEGRATED removed; relative abundance per sample; pathways present in at
# least 10% of the samples; each pathway rank-normalised (Blom), like the species.
read_pathways <- function(meta, file = "pathabundance_joined.tsv") {
  pw <- read.delim(file, check.names = FALSE, row.names = 1)
  colnames(pw) <- sub("_Abundance$", "", colnames(pw))
  stopifnot(all(rownames(meta) %in% colnames(pw)))
  pw <- pw[!grepl("\\|", rownames(pw)) & !rownames(pw) %in% c("UNMAPPED", "UNINTEGRATED"), rownames(meta)]
  pw <- t(as.matrix(pw))
  pw <- pw / rowSums(pw)
  pw <- pw[, colMeans(pw > 0) >= 0.1]
  apply(pw, 2, function(v) qnorm((rank(v) - 3 / 8) / (length(v) + 1 / 4)))
}

# Weighted UniFrac as a response: the PCoA axes with positive eigenvalues of the 655 survey samples
# from diversity.rds (pcoa_survey, method 6), so the RDA is a distance-based RDA on the Euclidean part of UniFrac
# (negative eigenvalues ignored, as in vegan::capscale).
read_unifrac_axes <- function(meta, file = "diversity.rds") {
  pc <- readRDS(file)$pcoa_survey
  stopifnot(all(rownames(meta) %in% rownames(pc$vectors)))
  pc$vectors[rownames(meta), , drop = FALSE]
}

# ====================================
# ===== Adjusted R2
# ====================================
# per = TRUE: one value per response (column of Y); per = FALSE: whole community
adj_r2 <- function(Y, X, per = FALSE) {
  Y <- scale(as.matrix(Y), scale = FALSE)
  X <- scale(as.matrix(X), scale = FALSE)
  q <- qr(X)
  fitted <- qr.fitted(q, Y)
  r2 <- if (per) colSums(fitted^2) / colSums(Y^2) else sum(fitted^2) / sum(Y^2)
  n <- nrow(Y)
  100 * (1 - (1 - r2) * (n - 1) / (n - q$rank - 1))
}

bind_groups <- function(groups, s) do.call(cbind, lapply(unname(groups[s]), as.matrix))

# ====================================
# ===== All unique and shared fractions by inclusion-exclusion
# ====================================
# For k predictor groups, the 2^k - 1 fractions (31 for five groups) from the adjusted R2 of every
# subset of groups, as in vegan::varpart (Peres-Neto et al. 2006):
#   h(C) = R2(all) - R2(all except C),  fraction(S) = sum over C in S of (-1)^(|S| - |C|) h(C)
# Returns a data frame with one row per fraction (whole community).
all_fractions <- function(Y, groups) {
  nm <- names(groups)
  k <- length(nm)
  subsets <- unlist(lapply(seq_len(k), function(m) combn(nm, m, simplify = FALSE)), recursive = FALSE)
  key <- function(s) paste(nm[nm %in% s], collapse = " + ")
  r2 <- sapply(subsets, function(s) adj_r2(Y, bind_groups(groups, s)))
  names(r2) <- sapply(subsets, key)
  R2 <- function(s) if (length(s) == 0) 0 else r2[[key(s)]]
  h <- function(C) R2(nm) - R2(setdiff(nm, C))
  frac <- sapply(subsets, function(S) {
    sub <- unlist(lapply(0:length(S), function(m) combn(S, m, simplify = FALSE)), recursive = FALSE)
    sum(sapply(sub, function(C) (-1)^(length(S) - length(C)) * h(C)))
  })
  stopifnot(abs(sum(frac) - R2(nm)) < 1e-8)
  data.frame(fraction = sapply(subsets, key), n_groups = lengths(subsets), adjR2_percent = frac,
             stringsAsFactors = FALSE)
}

# Per predictor group: its unique part, the parts shared with exactly one other group, the part shared
# by diet + ancestry + urbanicity only, and all other overlaps of more than two groups.
# The column sums are the groups' total R2adj (each group alone).
group_parts <- function(fr, nm) {
  set <- strsplit(fr$fraction, " + ", fixed = TRUE)
  size <- lengths(set)
  isDAL <- sapply(set, function(S) setequal(S, c("Diet", "Ancestry", "Location")))
  rows <- c("Unique", paste("Shared with", nm), "Shared by diet + ancestry + urbanicity",
            "Shared by >2, other combinations")
  m <- matrix(0, length(rows), length(nm), dimnames = list(rows, nm))
  for (t in nm) {
    inT <- sapply(set, function(S) t %in% S)
    m["Unique", t] <- fr$adjR2_percent[inT & size == 1]
    for (o in setdiff(nm, t))
      m[paste("Shared with", o), t] <- fr$adjR2_percent[sapply(set, function(S) setequal(S, c(t, o)))]
    m["Shared by diet + ancestry + urbanicity", t] <- sum(fr$adjR2_percent[inT & isDAL])
    m["Shared by >2, other combinations", t] <- sum(fr$adjR2_percent[inT & size >= 3 & !isDAL])
  }
  m
}

# ====================================
# ===== Permutation tests of the unique fractions
# ====================================
# Partial RDA of each group given all other groups, 999 permutations (vegan)
unique_fraction_tests <- function(Y, groups, permutations = 999, seed = 1) {
  set.seed(seed)
  nm <- names(groups)
  sapply(nm, function(g) {
    fit <- vegan::rda(Y, bind_groups(groups, g), bind_groups(groups, setdiff(nm, g)))
    anova(fit, permutations = permutations)[1, "Pr(>F)"]
  })
}

# Display names: location (Nuuk / town / rural) is shown as urbanicity
show_name <- function(x) sub("Sex/age/BMI$", "Sex+age+BMI", sub("Location$", "Urbanicity", x))
