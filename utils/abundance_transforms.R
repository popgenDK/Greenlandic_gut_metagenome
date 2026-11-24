# CLR adapted from the MaAsLin2 utility script, as in profile_data_manipulation.R.
# Features are rows and samples are columns.
CLRnorm <- function(features, adds = 1, sf = 1) {
  X <- as.matrix(t(features)) * sf + adds
  Xgeom <- exp(1)^apply(log(X), 1, mean)
  t(log(X / Xgeom))
}

# The archived RINT indexes normal quantiles by average ranks.
qtrans <- function(x) {
  keep <- !is.na(x)
  ranks <- rank(x[keep])
  quantiles <- qnorm((seq_len(sum(keep)) - 0.5) / sum(keep))
  x[keep] <- quantiles[ranks]
  x
}

qtrans_grp <- function(x, grp) {
  stopifnot(length(x) == length(grp), !anyNA(grp))
  for (index in split(seq_along(x), grp)) x[index] <- qtrans(x[index])
  x
}
