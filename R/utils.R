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

#' Prototypes defined by an assignment
#'
#' The prototypes of the representation phase of the relational and kernel
#' SOMs: each prototype is the mean of the observations weighted by the
#' influence of their units on its unit (and by the weights of the
#' observations).
#'
#' @param nv the matrix of the influences between the units.
#' @param unit the unit of each observation.
#' @param weights optional weights of the observations.
#' @returns The matrix of the coefficients of the prototypes, one row per
#'   unit, each a convex combination of the observations.
#' @noRd
assignment_prototypes <- function(nv, unit, weights) {
  nvcl <- nv[, unit, drop = FALSE]
  if (!is.null(weights)) {
    nvcl <- sweep(nvcl, 2, weights, "*")
  }
  normed <- rowSums(nvcl)
  sweep(nvcl, 1, normed, "/")
}
