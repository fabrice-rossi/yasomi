#' Euclidean distances between two sets of points
#'
#' The differences are computed directly, not from the norms and the inner
#' products, as the two-argument form of `proxy::dist()` (used up to yasomi
#' 0.3) did. Missing differences are skipped (Cottrell and Letremy, 2005).
#' Computed by `cpp_cross_distances()` (`src/distances.cpp`), in parallel
#' with `yasomi_threads()` threads; the values and the names are those of
#' the R loop of `cross_distances_r()` (#169).
#'
#' @param x,y numeric matrices (or objects coercible to matrices) with the
#'   same number of columns, one point per row.
#' @returns A matrix with one row per point of `x` and one column per point
#'   of `y`, holding the Euclidean distances between them.
#' @noRd
cross_distances <- function(x, y) {
  x <- as.matrix(x)
  y <- as.matrix(y)
  distances <- cpp_cross_distances(
    matrix(as.double(x), nrow(x), ncol(x)),
    matrix(as.double(y), nrow(y), ncol(y)),
    yasomi_threads()
  )
  if (ncol(x) > 0L) {
    ## the names of the R loop, given by outer() to each of its terms
    names_x <- names(x[, 1L])
    names_y <- names(y[, 1L])
    if (!(is.null(names_x) && is.null(names_y))) {
      dimnames(distances) <- list(names_x, names_y)
    }
  }
  distances
}

#' Number of threads of the compiled code
#'
#' Reads the option `yasomi.threads` (see the section "Package options" of
#' `?yasomi`).
#'
#' @returns The number of threads, a positive integer (1 by default).
#' @noRd
yasomi_threads <- function() {
  threads <- getOption("yasomi.threads", 1L)
  valid <- is.numeric(threads) && length(threads) == 1L &&
    !is.na(threads) && threads >= 1 && threads == round(threads)
  if (!valid) {
    cli::cli_abort(
      c("The option {.code yasomi.threads} must be a positive integer",
        "x" = if (is.atomic(threads) && length(threads) == 1L) {
          "It is {.val {threads}}."
        } else {
          "It is {.obj_type_friendly {threads}}."
        },
        "i" = "Set it with {.code options(yasomi.threads = 2)}, for
               instance."
      ),
      call = NULL
    )
  }
  as.integer(threads)
}

#' Weighted numbers of observations of groups
#'
#' @param groups the group of each observation, an integer between 1 and
#'   `n`.
#' @param weights the weights of the observations.
#' @param n the number of groups.
#' @returns The sum of the weights of the observations of each group (0 for
#'   a group without observation).
#' @noRd
weighted_counts <- function(groups, weights, n) {
  counts <- double(n)
  sums <- rowsum(weights, groups)
  counts[as.integer(rownames(sums))] <- sums[, 1]
  counts
}

#' Weighted sums of the observations of each unit
#'
#' @param values a matrix, one row per observation.
#' @param unit the unit of each observation.
#' @param weights the weights of the observations.
#' @param units the number of units.
#' @returns A matrix with one row per unit, the sums of the rows of
#'   `values` assigned to the unit, multiplied by their weights.
#' @noRd
weighted_unit_sums <- function(values, unit, weights, units) {
  sums <- matrix(0, units, ncol(values))
  grouped <- rowsum(weights * values, unit)
  sums[as.integer(rownames(grouped)), ] <- grouped
  sums
}

#' Weighted mean
#'
#' @param x a numerical vector.
#' @param weights the weights of the values, or `NULL`.
#' @returns The mean of `x` weighted by `weights` (the plain mean without
#'   weights).
#' @noRd
weighted_average <- function(x, weights) {
  if (is.null(weights)) {
    mean(x)
  } else {
    sum(weights * x) / sum(weights)
  }
}

#' Prototypes defined by an assignment
#'
#' The prototypes of the representation phase of the relational and kernel
#' SOMs: each prototype is the mean of the observations weighted by the
#' influence of their units on its unit (and by the weights of the
#' observations).
#'
#' A unit whose neighbourhood holds no observation keeps its previous
#' prototype, as in the numerical SOM (#26). Its total influence is then
#' zero, with a neighbourhood kernel of compact support.
#'
#' @param nv the matrix of the influences between the units.
#' @param unit the unit of each observation.
#' @param weights optional weights of the observations.
#' @param previous the previous prototypes, one row of coefficients per
#'   unit.
#' @returns The matrix of the coefficients of the prototypes, one row per
#'   unit, each a convex combination of the observations (except kept
#'   initial prototypes, whose coefficients sum to one).
#' @noRd
assignment_prototypes <- function(nv, unit, weights, previous) {
  nvcl <- nv[, unit, drop = FALSE]
  if (!is.null(weights)) {
    nvcl <- sweep(nvcl, 2, weights, "*")
  }
  normed <- rowSums(nvcl)
  prototypes <- sweep(nvcl, 1, normed, "/")
  empty <- normed == 0
  prototypes[empty, ] <- previous[empty, ]
  prototypes
}

#' Weights of the next robust update of a relational or kernel map
#'
#' The robust weights of `som_batch()` computed by the compiled
#' `cpp_robust_weights()`, as in the batch loop of vector data, from the
#' squared distances between the observations and the prototypes of their
#' units. Negative values, given by the relational formula on
#' dissimilarities that are not Euclidean, count as zero.
#'
#' @param squared the squared distances of the observations to the
#'   prototypes of their units.
#' @param weights the weights of the observations, or `NULL`.
#' @param control the training parameters given by `model_control()`.
#' @returns `NULL` without robust updates, otherwise a list with components
#'   `rho`, the robust weights of the observations, and `update`, the
#'   weights of the next update: the products of `weights` and `rho`.
#' @noRd
robust_update <- function(squared, weights, control) {
  if (control$robust.int == 0) {
    return(NULL)
  }
  weights <- weights %||% rep(1, length(squared))
  rho <- cpp_robust_weights(
    pmax(squared, 0), as.double(weights), as.integer(control$robust.int),
    as.double(control$tuning)
  )
  list(rho = rho, update = weights * rho)
}

#' Whether the robust weights of a k-means are stable
#'
#' The partition of a robust k-means can be stable while the robust weights,
#' and hence the prototypes, still change. As in the compiled loop
#' (`robust_tolerance` in `src/som.cpp`), the weights are stable when the
#' sum of their absolute changes is at most a ten-thousandth of their sum.
#' The weights of a map are not considered, since its radii decide when the
#' training ends.
#'
#' @param previous,current the robust weights after the previous and the
#'   current assignment, results of `robust_update()` (`NULL` without robust
#'   updates).
#' @param control the training parameters given by `model_control()`.
#' @returns `TRUE` when the weights do not prevent the partition from being
#'   stable.
#' @noRd
robust_settled <- function(previous, current, control) {
  if (!control$kmeans || is.null(current)) {
    return(TRUE)
  }
  moved <- sum(abs(current$update - previous$update))
  moved <= 1e-4 * sum(current$update)
}

#' State of the training of a relational or kernel SOM
#'
#' The prototypes used by an assignment, with the quantities from which the
#' assignment computed the distances: `prototype_state()` builds it,
#' `keep_empty_prototypes()` gives their previous quantities to the units
#' whose neighbourhood holds no observation, which keep their previous
#' prototype (see `assignment_prototypes()`). These quantities are kept as
#' they are, not recomputed from the coefficients, so that a kept prototype
#' is at exactly the same distances from the observations as before, as in
#' the numerical SOM: this matters when units collapse and their distances
#' tie.
#'
#' @param prototypes the coefficients of the prototypes, one row per unit.
#' @param inner the products of the prototypes (rows) with the observations
#'   (columns): `alpha %*% D` for dissimilarities, `alpha %*% K` for a
#'   kernel.
#' @param norms the norms of the prototypes: half of `alpha %*% D %*% alpha`
#'   for dissimilarities, `alpha %*% K %*% alpha` for a kernel.
#' @param empty whether the neighbourhood of each unit is empty.
#' @param previous the previous state, a result of `prototype_state()`.
#' @returns `prototype_state()` returns a list with components `prototypes`,
#'   `inner` and `norms`; `keep_empty_prototypes()` returns a list with
#'   components `inner` and `norms`, corrected.
#' @noRd
prototype_state <- function(prototypes, inner, norms) {
  list(prototypes = prototypes, inner = inner, norms = norms)
}

#' @rdname prototype_state
#' @noRd
keep_empty_prototypes <- function(inner, norms, empty, previous) {
  inner[empty, ] <- previous$inner[empty, ]
  norms[empty] <- previous$norms[empty]
  list(inner = inner, norms = norms)
}

#' Names of the training observations of a map
#'
#' @param object a fitted map.
#' @returns The names of its units, or the row names of the data kept in
#'   the map, or the labels of the dissimilarities kept in the map, or
#'   `NULL` when none is available.
#' @noRd
map_observation_names <- function(object) {
  names <- names(object$unit)
  if (is.null(names) && !is.null(object$data)) {
    names <- if (inherits(object$data, "dist")) {
      attr(object$data, "Labels")
    } else {
      rownames(object$data)
    }
  }
  names
}

#' Units of the training observations
#'
#' @param object a fitted map or a k-means clustering.
#' @returns The index of the unit, or of the cluster, of each training
#'   observation.
#' @noRd
fitted_units <- function(object) {
  if (inherits(object, "kmeans_fit")) object$cluster else object$unit
}

#' Script of the pages of the package
#'
#' @param name the name of a file of `inst/js`, a JavaScript function
#'   attached to a figure by [htmlwidgets::onRender()].
#' @returns Its text, each line `// @include <file>` replaced by the text
#'   of that file of `inst/js` (a fragment shared by several scripts, such
#'   as `editor-core.js`), itself read by `read_script()`.
#' @noRd
read_script <- function(name) {
  file <- system.file("js", name, package = "yasomi")
  lines <- readLines(file, encoding = "UTF-8")
  pieces <- as.list(lines)
  pattern <- "^ *// @include "
  included <- grep(pattern, lines)
  pieces[included] <- lapply(sub(pattern, "", lines[included]), read_script)
  paste(unlist(pieces), collapse = "\n")
}
