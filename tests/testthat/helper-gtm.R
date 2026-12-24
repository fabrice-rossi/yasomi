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

#' Evaluate an expression without the warnings of negative squared
#' distances
#' @noRd
without_negative_warning <- function(expr) {
  withCallingHandlers(expr,
    yasomi_warning_negative = function(w) invokeRestart("muffleWarning")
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

#' The values of the units of a GTM smoothed at points of its latent space,
#' point by point over all the units, on the distances of its basis
#' functions (chords along the axes that wrap, of the sphere)
#' @noRd
naive_smooth <- function(map, values, points, sd) {
  grid <- map$model$grid
  values <- as.matrix(values)
  rows <- lapply(seq_len(nrow(points)), function(i) {
    point <- points[i, ]
    if (is_sphere(grid)) {
      squared <- (grid$diam / pi)^2 * colSums((t(grid$sphere) - point)^2)
    } else {
      lattice <- lattice_positions(grid$xdim, grid$ydim, grid$topology)
      periods <- grid_periods(grid)
      squared <- 0
      for (axis in 1:2) {
        d <- lattice[, axis] - point[axis]
        if (is.finite(periods[axis])) {
          d <- periods[axis] / pi * sin(pi * d / periods[axis])
        }
        squared <- squared + d^2
      }
    }
    weights <- exp(-squared / (2 * sd^2))
    colSums(weights * values) / sum(weights)
  })
  do.call(rbind, rows)
}

#' A GTM of the data of 50 iris flowers, with named observations
#' @noRd
landscape_gtm <- function(grid = som_grid(8, 6, topology = "hexagonal"), ...) {
  data <- gtm_data()
  rownames(data) <- paste0("flower ", seq_len(nrow(data)))
  small_gtm(grid, data, ...)
}

#' The species of these flowers
#' @noRd
flower_groups <- function() {
  iris$Species[seq(1, 150, by = 3)]
}

#' The share of the variance of columns of a GTM explained together by the
#' reconstructions of the observations, column by column
#' @noRd
naive_pooled_r_squared <- function(map, columns) {
  rebuilt <- unname(responsibilities(map)) %*% map$prototypes
  w <- map$weights %||% rep(1, nrow(rebuilt))
  residual <- 0
  total <- 0
  for (j in columns) {
    observed <- !is.na(map$data[, j])
    x <- map$data[observed, j]
    centre <- stats::weighted.mean(x, w[observed])
    residual <- residual + sum(w[observed] * (x - rebuilt[observed, j])^2)
    total <- total + sum(w[observed] * (x - centre)^2)
  }
  1 - residual / total
}

#' The rows of the first vertex of each unit of a plane of cells, by unit
#' @noRd
unit_rows <- function(data, label) {
  piece <- data[data$variable == label, ]
  first <- piece[!duplicated(piece$unit), ]
  first[order(first$unit), ]
}
