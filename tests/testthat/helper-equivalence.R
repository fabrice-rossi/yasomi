#' Random data for the equivalence tests
#'
#' Uniform data with a random dimension and size, generated under the
#' current seed, as in the original consistency tests of yasomi.
#'
#' @returns A list with the data matrix `X`, its Gram matrix `K` (a
#'   `kernel_matrix`), its Euclidean distances `D` (a `dist`), a rectangular
#'   grid `grid`, annealing parameters `max_radius` and `steps`, and integer
#'   weights `weights`.
#' @noRd
equivalence_data <- function() {
  dim <- ceiling(4 + stats::runif(1, min = 1, max = 6))
  size <- dim * 20
  X <- matrix(stats::runif(size * dim), nrow = size, ncol = dim)
  grid <- som_grid(dim, ceiling(dim + stats::runif(1, min = -2, max = 4)),
    topology = "rectangular"
  )
  max_radius <- stats::runif(1, min = 1 / 3, max = 4 / 3) * grid$diam
  list(
    X = X,
    K = as_kernel_matrix(tcrossprod(X)),
    D = stats::dist(X),
    grid = grid,
    max_radius = max_radius,
    steps = ceiling(stats::runif(1, min = max_radius, max = 3 * max_radius)),
    weights = sample(5,
      size = size, replace = TRUE,
      prob = exp(-seq(0, 2, length.out = 5))
    )
  )
}

#' Expect two fitted maps to be equivalent
#'
#' Compares the errors and the stability of the training, the quality
#' measures, the assignments and the prototypes, the latter in input space
#' (`X` is used to map the coefficients of relational or kernel prototypes
#' back to input space).
#'
#' @param fit a fitted map.
#' @param ref a fitted numerical map.
#' @param X the data matrix.
#' @noRd
expect_equivalent_maps <- function(fit, ref, X) {
  prototypes <- if (inherits(fit, "som_numeric")) {
    fit$prototypes
  } else {
    fit$prototypes %*% X
  }
  expect_equal(quantisation_error(fit), quantisation_error(ref))
  expect_equal(kaski_lagus_error(fit), kaski_lagus_error(ref))
  expect_equal(topographic_error(fit), topographic_error(ref))
  expect_equal(som_energy(fit), som_energy(ref))
  expect_equal(fit$trace$error, ref$trace$error)
  expect_identical(fit$trace$stable, ref$trace$stable)
  expect_equal(fit$unit, ref$unit)
  expect_equal(prototypes, ref$prototypes, ignore_attr = TRUE)
}

#' Coefficient matrix selecting data points
#'
#' @param rows the selected data points.
#' @param n the number of data points.
#' @returns A matrix with one row per selected point, with a single 1 at
#'   the column of the point.
#' @noRd
selection_matrix <- function(rows, n) {
  coefs <- matrix(0, nrow = length(rows), ncol = n)
  coefs[cbind(seq_along(rows), rows)] <- 1
  coefs
}

#' Model of the equivalence tests
#'
#' @param d the result of `equivalence_data()`.
#' @param annealing the annealing mode.
#' @param init the initial prototypes.
#' @param cut the cut of the batch algorithm.
#' @param max_iter the maximum number of epochs for one radius (`NULL` for
#'   the default).
#' @returns A SOM specification with the annealing parameters of `d`.
#' @noRd
equivalence_model <- function(d, annealing, init, cut = 1e-7,
                              max_iter = NULL) {
  som_model(d$grid,
    max_radius = d$max_radius, steps = d$steps,
    algorithm = som_batch(annealing, max_iter = max_iter, cut = cut),
    init = init
  )
}

#' Replicate the rows of a matrix
#'
#' Integer weights act as replication counts: the tests of the weights
#' compare weighted computations with unweighted ones on replicated data.
#'
#' @param X a matrix.
#' @param weights integer weights, one per row.
#' @returns `X` with each row repeated as many times as its weight.
#' @noRd
replicate_rows <- function(X, weights) X[rep(seq_len(nrow(X)), times = weights), ]
