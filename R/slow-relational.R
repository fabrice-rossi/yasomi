#' Partial sums of a dissimilarity matrix over clusters (R version)
#'
#' R reference version of `partial_sums()`; `weighted_partial_sums_r()` weights
#' each observation.
#'
#' @param cluster the cluster of each observation, between 1 and `nclust`.
#' @param nclust the number of clusters.
#' @param diss a square matrix of (squared) dissimilarities.
#' @param weights the weights of the observations.
#' @returns A list with components `ps`, the matrix whose entry `(k, j)` is
#'   the (weighted) sum of `diss[i, j]` over the observations `i` of cluster
#'   `k`, and `bips`, the matrix whose entry `(k, l)` is the (weighted) sum of
#'   `ps[k, j]` over the observations `j` of cluster `l`.
#' @noRd
partial_sums_r <- function(cluster, nclust, diss) {
  fcluster <- factor(cluster, levels = 1:nclust)
  pre <- apply(diss, 2, tapply, fcluster, sum)
  pre[is.na(pre)] <- 0
  dimnames(pre) <- NULL
  bipre <- apply(pre, 1, tapply, fcluster, sum)
  bipre[is.na(bipre)] <- 0
  dimnames(bipre) <- NULL
  list(ps = pre, bips = bipre)
}

#' @rdname partial_sums_r
#' @noRd
weighted_partial_sums_r <- function(cluster, nclust, diss, weights) {
  fcluster <- factor(cluster, levels = 1:nclust)
  pre <- apply(diss, 2, function(x) {
    tapply(x * weights, fcluster, sum)
  })
  pre[is.na(pre)] <- 0
  dimnames(pre) <- NULL
  bipre <- apply(pre, 1, function(x) {
    tapply(x * weights, fcluster, sum)
  })
  bipre[is.na(bipre)] <- 0
  dimnames(bipre) <- NULL
  list(ps = pre, bips = bipre)
}


#' Relational SOM training loop (R version)
#'
#' R reference version of `relational_som_stepwise()`, which computes
#' the dissimilarities between the observations and the prototypes directly
#' rather than from partial sums, with an explicit representation phase.
#' The `"single"` assignment rule only. When no update is made (one radius
#' and `maxiter = 1`), the initial prototypes are kept even if they are not
#' convex combinations of the observations, unlike in
#' `relational_som_stepwise()`.
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param diss the square matrix of the squared dissimilarities.
#' @param prototypes the matrix of the coefficients of the initial
#'   prototypes.
#' @param assignment the assignment rule.
#' @param radii the radii of the annealing schedule.
#' @param weights optional weights of the observations.
#' @param maxiter the maximum number of epochs for one radius.
#' @param kernel the neighbourhood kernel function (see `kernel_gaussian()`).
#' @param normalised whether the influences are normalised.
#' @param cut the minimal influence taken into account.
#' @param extended whether the first assignment uses
#'   `extended_relational_bmu()` (needed when the initial prototypes are not
#'   convex combinations of the observations).
#' @param data_norms the norms used by `extended_relational_bmu()`.
#' @returns A list with components `prototypes`, `unit`, `trace` (see
#'   `fit.som_model()`) and `cache`, a list with `Dalpha`, the matrix `diss
#'   %*% t(prototypes)`, and `nf`, half the squared norms of the prototypes,
#'   `diag(prototypes %*% Dalpha) / 2`, both reused by the relational
#'   formula.
#' @noRd
relational_som_r <- function(somgrid, diss, prototypes,
                             assignment, radii, weights, maxiter, kernel,
                             normalised, cut, extended,
                             data_norms) {
  if (assignment != "single") {
    abort_assignment(assignment, "dissimilarity data")
  }
  classif <- rep(NA, nrow(diss))
  tr <- trace_recorder()
  old_classif <- rep(NA, nrow(diss))
  if (missing(weights) || is.null(weights)) {
    weights <- rep(1, nrow(diss))
  }
  nv <- neighborhood(somgrid, radii[1], kernel, normalised = normalised)
  for (i in seq_along(radii)) {
    for (j in seq_len(maxiter)) {
      ## assignment, with the extended formula in the first epoch only
      if (extended) {
        bmus <- extended_relational_bmu(prototypes, diss, data_norms, weights)
        extended <- FALSE
      } else {
        bmus <- relational_bmu(prototypes, diss, weights)
      }
      nclassif <- bmus$clusters
      no_change <- identical(classif, nclassif)
      has_loop <- identical(old_classif, nclassif)
      old_classif <- classif
      classif <- nclassif
      tr$add(i, radii[i], j, bmus$error, no_change, has_loop)
      ## next radius when the partition is stable or oscillates, or after
      ## maxiter epochs; as in the compiled code, no update after the last
      ## assignment
      if (no_change || has_loop || j == maxiter) {
        if (i == length(radii)) {
          break
        }
        nv <- neighborhood(somgrid, radii[i + 1], kernel,
          normalised = normalised
        )
      }
      ## representation
      nvcl <- sweep(nv[, classif], 2, weights, "*")
      normed <- rowSums(nvcl)
      prototypes <- sweep(nvcl, 1, normed, "/")
      if (no_change || has_loop) {
        break
      }
    }
  }
  if (!no_change) {
    ## final assignment
    bmus <- relational_bmu(prototypes, diss, weights)
    tr$add(
      length(radii), radii[length(radii)], NA, bmus$error,
      identical(classif, bmus$clusters)
    )
    classif <- bmus$clusters
  }
  d_alpha <- tcrossprod(diss, prototypes)
  nf <- 0.5 * diag(prototypes %*% d_alpha)
  list(
    prototypes = prototypes, unit = classif, trace = tr$get(),
    cache = list(Dalpha = d_alpha, nf = nf)
  )
}
