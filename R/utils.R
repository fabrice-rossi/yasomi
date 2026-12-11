#' Euclidean distances between two sets of points
#'
#' The differences are computed directly, not from the norms and the inner
#' products, as the two-argument form of `proxy::dist()` (used up to yasomi
#' 0.3) did.
#'
#' @param x,y numeric matrices (or objects coercible to matrices) with the
#'   same number of columns, one point per row.
#' @returns A matrix with one row per point of `x` and one column per point
#'   of `y`, holding the Euclidean distances between them.
#' @noRd
cross_distances <- function(x, y) {
  x <- as.matrix(x)
  y <- as.matrix(y)
  squared <- matrix(0, nrow(x), nrow(y))
  for (k in seq_len(ncol(x))) {
    squared <- squared + outer(x[, k], y[, k], "-")^2
  }
  sqrt(squared)
}
