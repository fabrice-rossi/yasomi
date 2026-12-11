#' Kernel SOM training loop (R version)
#'
#' R reference version of `kernel_som_stepwise()`, which computes the
#' distances between the observations and the prototypes from the
#' prototypes rather than from partial sums, with an explicit
#' representation phase.
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param K the kernel matrix.
#' @param prototypes the matrix of the coefficients of the initial
#'   prototypes.
#' @param assignment the assignment rule (`"single"` only).
#' @param radii the radii of the annealing schedule.
#' @param weights optional weights of the observations.
#' @param maxiter the maximum number of epochs for one radius.
#' @param kernel the neighbourhood kernel function (see `kernel_gaussian()`).
#' @param normalised whether the influences are normalised.
#' @param cut the minimal influence taken into account.
#' @returns As `kernel_som_stepwise()`.
#' @noRd
kernel_som_r <- function(somgrid, K, prototypes,
                         assignment, radii, weights, maxiter,
                         kernel, normalised, cut) {
  if (assignment != "single") {
    abort_assignment(assignment, "kernel data")
  }
  tr <- trace_recorder()
  old_classif <- rep(NA, nrow(K))
  classif <- rep(NA, nrow(K))
  if (missing(weights) || is.null(weights)) {
    weights <- rep(1, nrow(K))
  }
  nv <- neighborhood(somgrid, radii[1], kernel, normalised = normalised)
  for (i in seq_along(radii)) {
    for (j in seq_len(maxiter)) {
      bmus <- kernel_bmu(prototypes, K, weights)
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
      ## a unit whose neighbourhood holds no observation keeps its prototype
      empty <- normed == 0
      updated <- sweep(nvcl, 1, normed, "/")
      updated[empty, ] <- prototypes[empty, ]
      prototypes <- updated
      if (no_change || has_loop) {
        break
      }
    }
  }
  if (!no_change) {
    ## final assignment
    bmus <- kernel_bmu(prototypes, K, weights)
    tr$add(
      length(radii), radii[length(radii)], NA, bmus$error,
      identical(classif, bmus$clusters)
    )
    classif <- bmus$clusters
  }
  list(
    prototypes = prototypes, unit = classif, trace = tr$get(),
    cache = list(Kp = bmus$Kp, pnorms = bmus$pnorms)
  )
}
