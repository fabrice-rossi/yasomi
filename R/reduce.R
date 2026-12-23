#' Reduce vector data to their principal coordinates
#'
#' `reduced_data()` reduces vector data, dense or sparse, to their leading
#' principal coordinates (the scores of a principal component analysis).
#' [fit()] fits a map of vector data to these coordinates: its cost then
#' grows with their number, not with the number of variables. Sparse
#' matrices of the Matrix package, such as documents described by their
#' terms, are mapped this way, without ever being made dense. The map
#' still shows its prototypes in the original variables (see below).
#'
#' The principal axes are the leading eigenvectors of the covariance matrix
#' of the data. `method` chooses how they are computed:
#'
#' - `"exact"`: by [eigen()], on the covariance matrix when there are no
#'   more variables than observations, otherwise on the matrix of the
#'   scalar products of the centred observations, whose eigenvectors give
#'   the axes (the dual form of the analysis). The matrix is dense: its
#'   size is the square of the smaller dimension of the data.
#' - `"randomised"`: by the randomised subspace iteration of Halko,
#'   Martinsson and Tropp (2011), as in [som_init_pca()]: `rank` plus ten
#'   random directions, four power iterations, then a Rayleigh-Ritz step.
#'   The covariance matrix is never formed: each iteration multiplies the
#'   data twice by a matrix of `rank + 10` columns, and the data are
#'   centred implicitly, through their column means, so that a sparse
#'   matrix stays sparse. The cost grows linearly with the number of
#'   non-zero values. The axes are exact with at most `rank + 10`
#'   variables. The random directions are drawn from a fixed seed: the
#'   result does not depend on the random numbers of the session, and
#'   leaves them unchanged.
#' - `"auto"` (default): exact when the data have at most 2000 variables
#'   or at most 2000 observations, randomised otherwise.
#'
#' `share` keeps the smallest number of leading axes whose variances add
#' up to at least this share of the total variance, at most `rank` of
#' them: a warning says when `rank` axes hold less.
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
#' map of vector data. It is fitted to the coordinates, but its prototypes
#' are shown in the original variables: a prototype \eqn{p} is expressed
#' in the original variables by \eqn{c + R p}, with \eqn{c} the `centre`
#' and \eqn{R} the `rotation` of the reduction. The component planes and
#' the glyphs of the prototypes of [autoplot()], [som_plotly()] and
#' [som_girafe()], their `variables`, the training variables of `planes`,
#' the variables of [gradient_field()], [prototype_images()] and [tidy()]
#' use these original variables, as for a map fitted to the data
#' themselves: give `variables` when there are many of them. The
#' observations are known by their coordinates only, which the other
#' displays, [augment()] and the descriptions of the units use.
#' [predict()] and the quality measures take new data in the original
#' variables, dense or sparse, and reduce them on the same axes. A
#' generative topographic mapping is fitted to principal coordinates in
#' the same way (see the section "Principal coordinates" of
#' [fit.gtm_model()]).
#'
#' @param data the data: a numeric matrix or data frame, or a matrix of the
#'   Matrix package, sparse (such as a `"dgCMatrix"`) or dense, with one
#'   row per observation and one column per variable. Missing values are
#'   not allowed.
#' @param rank the number of coordinates, 100 by default; at most the
#'   number of variables and the number of observations minus one.
#' @param share `NULL` (default), or the share of the variance to keep,
#'   between 0 and 1: the smallest number of leading coordinates whose
#'   variances add up to it, at most `rank`.
#' @param method the computation of the principal axes: `"auto"`
#'   (default), `"exact"` or `"randomised"` (see Details).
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
#' reduction <- reduced_data(X, share = 0.95)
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
#' head(tidy(map))
#'
#' # a sparse matrix is never made dense
#' if (requireNamespace("Matrix", quietly = TRUE)) {
#'   set.seed(1)
#'   sparse <- Matrix::rsparsematrix(500, 2000, density = 0.01)
#'   reduced_data(sparse, rank = 20)
#' }
#' @export
reduced_data <- function(data, rank = 100, share = NULL,
                         method = c("auto", "exact", "randomised")) {
  call <- rlang::current_env()
  check_count(rank)
  if (!is.null(share)) {
    check_number(share, positive = TRUE)
    if (share > 1) {
      # nolint next: object_usage_linter. Used in a cli message.
      arg <- "share"
      value <- share
      cli::cli_abort(
        c("{.arg share} must be a share of the variance, at most 1",
          "x" = wrong_value_bullet(value)
        ),
        call = call
      )
    }
  }
  method <- rlang::arg_match(method)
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
  rank <- min(rank, p, n - 1L)
  exact <- method == "exact" || (method == "auto" && min(n, p) <= 2000L)
  decomposition <- if (exact) {
    exact_eigen(source, rank)
  } else {
    randomised_eigen(covariance, p, rank)
  }
  values <- decomposition$values
  kept <- which(values > 1e-10 * max(values))
  if (!is.null(share)) {
    kept <- kept[seq_len(share_axes(values[kept], source$variance, share))]
  }
  values <- values[kept]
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
      coordinates = coordinates, sdev = sqrt(values),
      rotation = rotation, centre = centre, variance = source$variance
    ),
    class = "reduced_data"
  )
}

#' Exact principal axes of the data of a reduction
#'
#' The leading eigenvalues and eigenvectors of the covariance matrix of the
#' data, by [eigen()]: on the covariance matrix when there are no more
#' variables than observations, otherwise on the matrix of the scalar
#' products of the centred observations, whose eigenvectors \eqn{u} give
#' the axes \eqn{X_c^T u / \sqrt{(n - 1) \lambda}}{t(Xc) u / sqrt((n - 1)
#' lambda)} (the dual form). The centring is implicit for the matrices of
#' the Matrix package, as in `reduced_data()`.
#'
#' @param source the operations on the data (see `reduction_source()`).
#' @param rank the number of axes.
#' @returns A list with `values`, the `rank` largest eigenvalues (those of
#'   the dual form that are positive), and `vectors`, the corresponding
#'   axes, one per column, as `randomised_eigen()`.
#' @noRd
exact_eigen <- function(source, rank) {
  x <- source$data
  n <- nrow(x)
  offset <- source$offset
  first <- seq_len(rank)
  if (ncol(x) <= n) {
    covariance <- (source$square(x) - n * outer(offset, offset)) / (n - 1)
    decomposition <- eigen(covariance, symmetric = TRUE)
    return(list(
      values = decomposition$values[first],
      vectors = decomposition$vectors[, first, drop = FALSE]
    ))
  }
  shifts <- drop(source$product(x, offset))
  scalar <- source$outer_square(x) - outer(shifts, rep(1, n)) -
    outer(rep(1, n), shifts) + sum(offset^2)
  decomposition <- eigen(scalar / (n - 1), symmetric = TRUE)
  values <- decomposition$values[first]
  positive <- which(values > 0)
  u <- decomposition$vectors[, positive, drop = FALSE]
  axes <- source$cross_product(x, u) - outer(offset, colSums(u))
  list(
    values = values[positive],
    vectors = sweep(axes, 2, sqrt((n - 1) * values[positive]), "/")
  )
}

#' Number of principal axes holding a share of the variance
#'
#' @param values the variances of the axes, in decreasing order.
#' @param variance the total variance of the data.
#' @param share the share of the variance to hold.
#' @param call the environment of the call, for the warning.
#' @returns The smallest number of leading axes whose variances add up to
#'   `share` of `variance`, or all of them with a warning when they hold
#'   less.
#' @noRd
share_axes <- function(values, variance, share,
                       call = rlang::caller_env()) {
  held <- cumsum(values) / variance
  ## the rounding of the sums must not ask for one more axis
  enough <- which(held >= share * (1 - 1e-10))
  if (length(enough) > 0L) {
    return(enough[1])
  }
  # nolint next: object_usage_linter. Used in a cli message.
  percent <- paste0(signif(100 * held[length(held)], 3), "%")
  cli::cli_warn(
    c("The coordinates hold less than {.arg share} of the variance",
      "x" = "The {length(values)} coordinate{?s} computed hold{?s/} {percent}
             of the variance.",
      "i" = "Raise {.arg rank} to keep more of them."
    ),
    class = "yasomi_warning_share", call = call
  )
  length(values)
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
#'   (\eqn{X v}), `cross_product(x, u)` (\eqn{X^T u}), `square(x)`
#'   (\eqn{X^T X}) and `outer_square(x)` (\eqn{X X^T}), which return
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
      cross_product = function(x, u) as.matrix(Matrix::crossprod(x, u)),
      square = function(x) as.matrix(Matrix::crossprod(x)),
      outer_square = function(x) as.matrix(Matrix::tcrossprod(x))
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
      cross_product = function(x, u) crossprod(x, u),
      square = function(x) crossprod(x),
      outer_square = function(x) tcrossprod(x)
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

#' Prototypes of a map in its original variables
#'
#' The prototypes of a map fitted to reduced data are expressed in the
#' original variables, \eqn{c + R p} (see `reduced_data()`); those of other
#' maps are returned as they are.
#'
#' @param object a fitted map of vector data.
#' @param columns `NULL` for all the variables, or the indices of the
#'   variables to compute, in their order: a map of documents has as many
#'   variables as words.
#' @returns A matrix with one row per unit and one column per variable,
#'   named after the variables (see `original_variable_names()`).
#' @noRd
original_prototypes <- function(object, columns = NULL) {
  prototypes <- original_values(object, object$prototypes, columns)
  if (!is.null(object$reduction)) {
    dimnames(prototypes) <- list(
      rownames(object$prototypes), original_variable_names(object)[
        columns %||% seq_len(nrow(object$reduction$rotation))
      ]
    )
  }
  prototypes
}

#' Rows of a map in its original variables
#'
#' For a map fitted to reduced data, the rows given in its principal
#' coordinates, such as its prototypes or the coordinates of the
#' observations, are expressed in the original variables, \eqn{c + R v}:
#' those of the observations are their projections on the principal axes.
#' The rows of other maps are returned as they are.
#'
#' @param object a fitted map of vector data.
#' @param values a matrix of rows in the variables of the map.
#' @param columns `NULL` for all the original variables, or the indices of
#'   the variables to compute, in their order.
#' @returns A matrix with one row per row of `values` and one column per
#'   variable, without names for a map of reduced data.
#' @noRd
original_values <- function(object, values, columns = NULL) {
  reduction <- object$reduction
  if (is.null(reduction)) {
    if (is.null(columns)) {
      return(values)
    }
    return(values[, columns, drop = FALSE])
  }
  rotation <- reduction$rotation
  centre <- reduction$centre
  if (!is.null(columns)) {
    rotation <- rotation[columns, , drop = FALSE]
    centre <- centre[columns]
  }
  sweep(unname(values) %*% t(unname(rotation)), 2, unname(centre), "+")
}

#' Names of the original variables of a map
#'
#' @param object a fitted map of vector data.
#' @returns The names of the original variables of a map fitted to reduced
#'   data, otherwise those of the columns of its prototypes (`V1`, `V2`,
#'   ... when they have none).
#' @noRd
original_variable_names <- function(object) {
  rotation <- object$reduction$rotation
  if (is.null(rotation)) {
    return(prototype_variable_names(object$prototypes))
  }
  rownames(rotation) %||% paste0("V", seq_len(nrow(rotation)))
}
