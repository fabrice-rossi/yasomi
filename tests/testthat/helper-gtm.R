# Helpers of the tests of the generative topographic mapping (#157).

#' Evaluate an expression without the warnings of coarse latent grids
#'
#' The tests fit GTMs on small grids, for speed: their latent points sample
#' the latent space coarsely, which `fit()` reports by a warning of class
#' `"yasomi_warning_coarse_grid"` (tested on its own).
#' @param expr an expression.
#' @returns The value of `expr`.
#' @noRd
without_coarse_warning <- function(expr) {
  withCallingHandlers(expr,
    yasomi_warning_coarse_grid = function(w) invokeRestart("muffleWarning")
  )
}

#' A GTM fitted on small data
#' @noRd
small_gtm <- function(grid, data, ..., weights = NULL) {
  without_coarse_warning(fit(gtm_model(grid, ...), data, weights = weights))
}

#' Standardised data of 50 iris flowers, without names
#' @noRd
gtm_data <- function() {
  withr::local_seed(157)
  x <- scale(as.matrix(iris[seq(1, 150, by = 3), 1:4]))
  attributes(x) <- list(dim = dim(x), dimnames = list(NULL, colnames(x)))
  x
}

#' A small grid of each structure
#' @noRd
gtm_grids <- function() {
  list(
    sheet = som_grid(5, 4),
    hexagonal = som_grid(5, 4, topology = "hexagonal"),
    cylinder = som_grid(6, 4, wrap = "horizontal"),
    torus = som_grid(6, 4, topology = "hexagonal", wrap = "both"),
    line = som_grid(8, 1),
    ring = som_grid(8, 1, wrap = "horizontal"),
    sphere = som_sphere(2)
  )
}

#' The prototype of the latent point x of a flat GTM, from the definition
#' of its basis functions (centres at their nearest copies)
#' @noRd
mapped_point <- function(model, mapping, x) {
  basis <- latent_basis(model)
  centres <- basis_positions(model$grid, model$basis)
  periods <- grid_periods(model$grid)
  offsets <- sweep(centres, 2, x)
  for (axis in 1:2) {
    if (is.finite(periods[axis])) {
      offsets[, axis] <- periods[axis] / pi *
        sin(pi * offsets[, axis] / periods[axis])
    }
  }
  values <- c(exp(-rowSums(offsets^2) / (2 * basis$sigma^2)), 1)
  drop(values %*% mapping)
}
