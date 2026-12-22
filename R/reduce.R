#' Reduce vector data to their principal coordinates
#'
#' `reduced_data()` reduces vector data with many variables, dense or
#' sparse, to their leading principal coordinates (the scores of a
#' principal component analysis), computed by a randomised algorithm.
#' [fit()] fits a map of vector data to these coordinates: its cost then
#' grows with their number, not with the number of variables. Sparse
#' matrices of the Matrix package, such as documents described by their
#' terms, are mapped this way, without ever being made dense.
#'
#' The principal axes are the leading eigenvectors of the covariance matrix
#' of the data, computed by the randomised subspace iteration of Halko,
#' Martinsson and Tropp (2011), as in [som_init_pca()]: `rank` plus ten
#' random directions, four power iterations, then a Rayleigh-Ritz step. The
#' covariance matrix is never formed: each iteration multiplies the data
#' twice by a matrix of `rank + 10` columns, and the data are centred
#' implicitly, through their column means, so that a sparse matrix stays
#' sparse. The cost grows linearly with the number of non-zero values. The
#' axes are exact with at most `rank + 10` variables. The random directions
#' are drawn from a fixed seed: the result does not depend on the random
#' numbers of the session, and leaves them unchanged.
#'
#' The coordinates are the projections of the centred observations on the
#' axes. The distances between the coordinates are those between the
#' projections of the observations on the subspace of the axes: they are
#' smaller than the distances between the observations, by the variance
#' that the axes leave out. `sdev^2 / variance` gives the share of the
#' variance of each axis. Axes whose variance is below
#' \eqn{10^{-10}}{1e-10} times the largest one are dropped, and each axis
#' is oriented so that the largest absolute coordinate along it is
#' positive.
#'
#' The data are not scaled: scale them beforehand when their variables
#' have different units. Documents described by their terms are usually
#' weighted (tf-idf) and their rows normalised to unit length, so that the
#' distance between two documents depends only on the cosine of their
#' angle; both keep the matrix sparse.
#'
#' A map fitted to the result has class `"som_reduced"`, before those of a
#' map of vector data, whose variables are the coordinates. [predict()] and
#' the quality measures take new data in the original variables, dense or
#' sparse, and reduce them on the same axes. A prototype \eqn{p} is
#' expressed in the original variables by \eqn{c + R p}, with \eqn{c} the
#' `centre` and \eqn{R} the `rotation` of the reduction: see the examples.
#'
#' @param data the data: a numeric matrix or data frame, or a matrix of the
#'   Matrix package, sparse (such as a `"dgCMatrix"`) or dense, with one
#'   row per observation and one column per variable. Missing values are
#'   not allowed.
#' @param rank the number of coordinates, 100 by default; at most the
#'   number of variables and the number of observations minus one.
#' @returns An object of class `"reduced_data"`, a list with components
#'
#'   - `coordinates`: a matrix with one row per observation and one column
#'     per principal axis, named `axis_1`, `axis_2`, ...;
#'   - `sdev`: the standard deviations of the coordinates;
#'   - `rotation`: the principal axes, a matrix with one row per variable
#'     and one column per axis, whose columns are orthonormal;
#'   - `centre`: the means of the variables;
#'   - `variance`: the total variance of the data, the sum of the variances
#'     of the variables.
#'
#'   The variances have the denominator \eqn{n - 1}, as [stats::prcomp()].
#' @references Halko, N., Martinsson, P. G. and Tropp, J. A. (2011)
#'   Finding structure with randomness: probabilistic algorithms for
#'   constructing approximate matrix decompositions, *SIAM Review* 53(2),
#'   217–288, \doi{10.1137/090771806}.
#' @family SOM fitting
#' @examples
#' X <- scale(iris[1:4])
#' reduction <- reduced_data(X, rank = 2)
#' reduction
#' map <- fit(som_model(som_grid(5, 4)), reduction)
#' map
#'
#' # new data are given in the original variables
#' predict(map, X[1:5, ])
#'
#' # the prototypes in the original variables
#' prototypes <- sweep(
#'   map$prototypes %*% t(reduction$rotation), 2, reduction$centre, "+"
#' )
#' head(prototypes)
#'
#' # a sparse matrix is never made dense
#' if (requireNamespace("Matrix", quietly = TRUE)) {
#'   set.seed(1)
#'   sparse <- Matrix::rsparsematrix(500, 2000, density = 0.01)
#'   reduced_data(sparse, rank = 20)
#' }
#' @export
reduced_data <- function(data, rank = 100) {
  call <- rlang::current_env()
  check_count(rank)
  source <- reduction_source(data, call)
  x <- source$data
  n <- nrow(x)
  p <- ncol(x)
  if (!(source$variance > 0)) {
    cli::cli_abort(
      c("{.arg data} must vary",
        "x" = "Its variables have no variance."
      ),
      call = call
    )
  }
  offset <- source$offset
  centred <- function(v) {
    sweep(source$product(x, v), 2, drop(offset %*% v))
  }
  covariance <- function(v) {
    products <- centred(v)
    (source$cross_product(x, products) - outer(offset, colSums(products))) /
      (n - 1)
  }
  decomposition <- randomised_eigen(covariance, p, min(rank, p, n - 1L))
  values <- decomposition$values
  kept <- values > 1e-10 * max(values)
  rotation <- decomposition$vectors[, kept, drop = FALSE]
  coordinates <- centred(rotation)
  rotation <- orient_axes(rotation, coordinates)
  coordinates <- orient_axes(coordinates, coordinates)
  axes <- paste0("axis_", seq_len(ncol(rotation)))
  dimnames(coordinates) <- list(rownames(x), axes)
  dimnames(rotation) <- list(colnames(x), axes)
  centre <- source$centre
  names(centre) <- colnames(x)
  structure(
    list(
      coordinates = coordinates, sdev = sqrt(values[kept]),
      rotation = rotation, centre = centre, variance = source$variance
    ),
    class = "reduced_data"
  )
}

#' The operations on the data of `reduced_data()`
#'
#' Dense data are a numeric matrix, centred. The matrices of the Matrix
#' package are kept as they are, so that a sparse matrix stays sparse: the
#' products of the centred data are those of the data minus those of the
#' means (`offset`), which lose precision when the means are large
#' compared to the spread. Their total variance is then the mean of the
#' squares minus the squares of the means, taken as zero when it is below
#' \eqn{10^{-10}}{1e-10} times the mean of the squares.
#'
#' @param data the argument of `reduced_data()`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with components `data` (a centred numeric matrix, or
#'   the Matrix object), `centre` (the means of the variables), `offset`
#'   (the means to subtract from the products: zero for dense data),
#'   `variance` (the total variance), and the functions `product(x, v)`
#'   (\eqn{X v}) and `cross_product(x, u)` (\eqn{X^T u}), which return
#'   base R matrices.
#' @noRd
reduction_source <- function(data, call) {
  if (inherits(data, "Matrix")) {
    load_matrix(call)
    if (anyNA(data)) {
      abort_reduction_missing(call)
    }
    centre <- Matrix::colMeans(data)
    squares <- sum(Matrix::colSums(data * data))
    variance <- squares - nrow(data) * sum(centre^2)
    source <- list(
      data = data, centre = centre, offset = centre,
      variance = if (variance > 1e-10 * squares) {
        variance / (nrow(data) - 1)
      } else {
        0
      },
      product = function(x, v) as.matrix(x %*% v),
      cross_product = function(x, u) as.matrix(Matrix::crossprod(x, u))
    )
  } else {
    if (inherits(data, c("dist", "kernel_matrix"))) {
      cli::cli_abort(
        c("{.fn reduced_data} reduces vector data",
          "x" = "The data are {type_description(data_type(data))}.",
          "i" = "Approximate dissimilarities and kernels with
            {.fn nystrom_data}."
        ),
        class = "yasomi_error_unsupported",
        call = call
      )
    }
    data <- prepare_data(data, arg = "data", call = call)
    centre <- colMeans(data)
    data <- sweep(data, 2, centre)
    source <- list(
      data = data, centre = centre, offset = numeric(ncol(data)),
      variance = sum(data^2) / (nrow(data) - 1),
      product = function(x, v) x %*% v,
      cross_product = function(x, u) crossprod(x, u)
    )
  }
  if (nrow(source$data) < 2L) {
    cli::cli_abort(
      c("{.arg data} must have at least two observations",
        "x" = "{.arg data} has {nrow(source$data)} observation."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  source
}

#' Load the Matrix package
#'
#' A matrix of the Matrix package read from a file does not load its
#' package, without which its methods, even `dim()`, do not work.
#'
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops when Matrix is not installed.
#' @noRd
load_matrix <- function(call) {
  rlang::check_installed("Matrix",
    reason = "to handle a matrix of the Matrix package.", call = call
  )
  requireNamespace("Matrix", quietly = TRUE)
  invisible(NULL)
}

#' Refuse missing values in the data of a reduction
#'
#' @param call the environment of the call, for the error messages.
#' @param arg the name of the argument, for the error messages.
#' @returns Nothing; stops.
#' @noRd
abort_reduction_missing <- function(call, arg = "data") {
  cli::cli_abort(
    c("{.arg {arg}} must not contain missing values",
      "i" = "The principal coordinates need every value."
    ),
    class = "yasomi_error_unsupported",
    call = call
  )
}

#' @export
format.reduced_data <- function(x, ...) {
  # nolint start: object_usage_linter. Used in a cli message.
  n <- nrow(x$coordinates)
  p <- nrow(x$rotation)
  r <- ncol(x$coordinates)
  share <- reduction_share(x)
  # nolint end
  cli::cli_format_method({
    cli::cli_h2("Principal coordinates of vector data")
    cli::cli_ul()
    cli::cli_li("{.val {n}} observation{?s}, {.val {p}} variable{?s}.")
    cli::cli_li("{.val {r}} coordinate{?s}, holding {share} of the
      variance.")
    cli::cli_end()
  })
}

#' @export
print.reduced_data <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Share of the variance held by principal coordinates
#'
#' @param reduction a `"reduced_data"` object, or the `reduction` component
#'   of a fitted map.
#' @returns A character string, the percentage with three significant
#'   digits.
#' @noRd
reduction_share <- function(reduction) {
  share <- sum(reduction$sdev^2) / reduction$variance
  paste0(signif(100 * min(share, 1), 3), "%")
}

#' Fit a self-organising map to principal coordinates
#'
#' The map of vector data fitted to the coordinates, with class
#' `"som_reduced"` and a component `reduction` that computes the
#' coordinates of new observations.
#'
#' @inheritParams fit_som
#' @returns A fitted map.
#' @noRd
#' @export
fit_som.reduced_data <- function(data, model, weights, keep_data,
                                 keep_history, verbose, call) {
  check_coordinates_model(model, data, call)
  map <- fit_som.default(data$coordinates, model, weights, keep_data,
    keep_history, verbose,
    call = call
  )
  map$reduction <- data[c("rotation", "centre", "sdev", "variance")]
  class(map) <- c("som_reduced", class(map))
  map
}

#' Refuse the algorithms that need the original data
#'
#' The median algorithm needs dissimilarities, and the adaptive weights
#' weigh variables: the coordinates of a Nyström approximation or of a
#' reduction are principal coordinates.
#'
#' @param model the specification of the map.
#' @param data the data, a `"nystrom_data"` or `"reduced_data"` object.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_coordinates_model <- function(model, data, call) {
  if (inherits(model$algorithm, "som_median")) {
    abort_median(data, call)
  }
  if (is_adaptive(model$algorithm$adaptive)) {
    # nolint next: object_usage_linter. Used in a cli message.
    what <- type_description(data_type(data))
    cli::cli_abort(
      c("The adaptive weights are not implemented for {what}",
        "i" = "Its coordinates are principal coordinates, not variables."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  invisible(NULL)
}

#' Coordinates of new observations of a map of principal coordinates
#'
#' @param reduction the `reduction` component of a fitted map.
#' @param new_data new observations in the original variables: a numeric
#'   matrix or data frame, or a matrix of the Matrix package.
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns The matrix of the coordinates of the new observations, one row
#'   per observation.
#' @noRd
reduced_new_data <- function(reduction, new_data, arg, call) {
  variables <- rownames(reduction$rotation)
  if (inherits(new_data, "Matrix")) {
    load_matrix(call)
  } else {
    new_data <- prepare_data(new_data,
      missing = TRUE, training = FALSE,
      arg = arg, call = call
    )
  }
  if (anyNA(new_data)) {
    abort_reduction_missing(call, arg)
  }
  if (select_by_name(variables, colnames(new_data))) {
    new_data <- new_data[, variables, drop = FALSE]
  }
  if (ncol(new_data) != nrow(reduction$rotation)) {
    cli::cli_abort(
      c("{.arg {arg}} must have the variables of the training data",
        "x" = "{.arg {arg}} has {ncol(new_data)} column{?s}, the training
          data had {nrow(reduction$rotation)}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  products <- as.matrix(new_data %*% unname(reduction$rotation))
  coordinates <- sweep(
    products, 2, drop(reduction$centre %*% reduction$rotation)
  )
  dimnames(coordinates) <- list(
    rownames(new_data), colnames(reduction$rotation)
  )
  coordinates
}

#' Describe the reduction of a map with cli
#'
#' @param reduction the `reduction` component of a fitted map, or `NULL`.
#' @returns Nothing; adds an item to the current cli list.
#' @noRd
reduction_cli_item <- function(reduction) {
  if (!is.null(reduction)) {
    # nolint start: object_usage_linter. Used in a cli message.
    p <- nrow(reduction$rotation)
    r <- ncol(reduction$rotation)
    share <- reduction_share(reduction)
    # nolint end
    cli::cli_li("Principal coordinates of {.val {p}} variable{?s}:
      {.val {r}} coordinate{?s}, holding {share} of the variance.")
  }
}
