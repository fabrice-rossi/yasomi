## The bootstrap of som_reliability() for a generative topographic mapping
## (#230): the observations are placed at their posterior means, and two of
## them are neighbours when these are close in the latent space.

#' Reliability of a GTM
#'
#' @param model a specification created by `gtm_model()`.
#' @param data,n_boot,weights,clusters,diagonals,verbose the arguments of
#'   `som_reliability()`.
#' @param radius,measures the arguments of `som_reliability()`, `NULL` when
#'   they are not given.
#' @param call the environment of the call, for the error messages.
#' @returns An object of class `"gtm_reliability"` (see
#'   `som_reliability()`).
#' @noRd
gtm_reliability <- function(model, data, n_boot, weights, radius, clusters,
                            measures, diagonals, verbose, call) {
  known <- c(
    "log_likelihood", "quantisation_error", "topographic_error",
    "kaski_lagus_error"
  )
  measures <- if (is.null(measures)) {
    known[1:2]
  } else {
    unique(
      rlang::arg_match(measures, known, multiple = TRUE, error_call = call)
    )
  }
  names <- observation_names(
    prepare_training_data(data, NULL, model, call = call)
  )
  ## the reference map warns as fit() does; the bootstrap maps do not
  reference <- fit(model, data, weights = weights)
  grid <- reference$model$grid
  if (is.null(radius)) {
    radius <- grid$diam / 10
  }
  n <- length(reference$unit)
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  reference_near <- latent_neighbours(reference, radius, call)
  reference_clusters <- NULL
  jaccard <- NULL
  if (!is.null(clusters)) {
    reference_clusters <- bootstrap_clusters(clusters, reference, call)
    jaccard <- matrix(0, n_boot, max(reference_clusters))
  }
  counts <- matrix(0L, n, n)
  chance <- double(n_boot)
  in_bag <- matrix(NA_real_, n_boot, length(measures))
  out_of_bag <- in_bag
  pairs <- outer(weights, weights) / sum(weights)^2
  if (verbose) {
    cli::cli_progress_bar("Fitting the maps", total = n_boot, .envir = call)
  }
  for (b in seq_len(n_boot)) {
    times <- tabulate(sample.int(n, n, replace = TRUE), n)
    map <- withCallingHandlers(
      fit(model, data, weights = weights * times),
      warning = function(cnd) rlang::cnd_muffle(cnd)
    )
    neighbours <- latent_neighbours(map, radius, call)
    counts <- counts + neighbours
    chance[b] <- sum(pairs * neighbours)
    out <- weights * (times == 0)
    for (m in seq_along(measures)) {
      error <- error_measure(measures[m], diagonals)
      in_bag[b, m] <- error(map)
      if (any(out > 0)) {
        out_of_bag[b, m] <- error(map, weights = out)
      }
    }
    if (!is.null(clusters)) {
      sample_clusters <- bootstrap_clusters(clusters, map, call)
      jaccard[b, ] <- best_jaccard(
        reference_clusters, sample_clusters, times > 0
      )
    }
    if (verbose) {
      cli::cli_progress_update(.envir = call)
    }
  }
  if (verbose) {
    cli::cli_progress_done(.envir = call)
  }
  reliability_result(
    reference, reference$unit, counts, chance, reference_near, measures,
    in_bag, out_of_bag, jaccard, radius, diagonals, names,
    "gtm_reliability"
  )
}

#' Observations of a GTM that are neighbours in its latent space
#'
#' @param map a fitted GTM, with its training data.
#' @param radius the largest distance between the posterior means of two
#'   neighbours, in spacings of the latent grid.
#' @param call the environment of the call, for the error messages.
#' @returns A logical matrix with one row and one column per training
#'   observation.
#' @noRd
latent_neighbours <- function(map, radius, call) {
  responsibilities <- gtm_responsibilities(map, NULL, call = call)$
    responsibilities
  distances <- posterior_distances(map$model$grid, responsibilities)
  unname(distances <= radius + 1e-8)
}

#' Distances between the posterior means of the observations of a GTM
#'
#' @param grid the prior structure.
#' @param responsibilities the responsibilities of the units for the
#'   observations (observations x units).
#' @returns The matrix of the distances between the posterior means, in
#'   spacings of the latent grid: Euclidean distances between the nearest
#'   copies along the directions that wrap, great-circle distances on a
#'   sphere.
#' @noRd
posterior_distances <- function(grid, responsibilities) {
  if (is_sphere(grid)) {
    directions <- sphere_means(grid, responsibilities)
    cosines <- pmin(pmax(tcrossprod(directions), -1), 1)
    return(acos(cosines) * grid$diam / pi)
  }
  means <- latent_means(grid, responsibilities)
  periods <- grid_periods(grid)
  squared <- periodic_differences(outer(means$x, means$x, "-"), periods[1])^2 +
    periodic_differences(outer(means$y, means$y, "-"), periods[2])^2
  sqrt(squared)
}

#' Mean log-likelihood of the observations of a GTM
#'
#' @param map a fitted GTM.
#' @param ... `weights`, the weights of the observations measured (those
#'   of the fit by default).
#' @returns The log-likelihood per unit of weight.
#' @noRd
mean_log_likelihood <- function(map, ...) {
  value <- stats::logLik(map, ...)
  as.numeric(value) / attr(value, "nobs")
}

#' Display of the stability of the observations of a GTM
#'
#' @param object an object of class `"gtm_reliability"`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`):
#'   the posterior means of the reference map, coloured by the stability
#'   of the observations.
#' @noRd
gtm_stability_display <- function(object, call) {
  defaults <- as.list(formals(autoplot.gtm_fit))
  defaults[c("object", "type", "...")] <- NULL
  options <- lapply(defaults, eval)
  options$colour <- object$observations$stability
  options$colour_label <- "stability"
  options$values_label <- "values"
  gtm_display(object$reference, "means", options, "colour", call = call)
}
