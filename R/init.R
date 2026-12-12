#' Initialisations of the prototypes of a self-organising map
#'
#' These functions give the method that initialises the prototypes of a
#' self-organising map, for the `init` argument of [som_model()]. The
#' prototypes are computed by [fit()], or by `initial_prototypes()` outside
#' a fit.
#'
#' `som_init_pca()` positions the prototypes regularly, according to the
#' prior structure, in the plane spanned by the first two principal axes of
#' the data. For vector data, they are given by a principal component
#' analysis; for dissimilarities, by a classical multidimensional scaling;
#' for a kernel, by a kernel principal component analysis. The three are
#' weighted by the weights of the observations: the mean, the variances and
#' the covariances are weighted, with the total weight as denominator, so
#' that unit weights give the same prototypes as no weights and integer
#' weights the same prototypes as replicated observations. They are
#' equivalent when the dissimilarities are the Euclidean distances between
#' the vectors and the kernel is their inner product. The first principal
#' axis goes along the longest side of the grid, within two standard
#' deviations of the centre of the data, and the second one along the other
#' side. The sign of a principal axis is arbitrary: each axis is oriented
#' so that the observation farthest from the centre along it has a positive
#' coordinate, which makes the initialisation independent of the platform
#' (of the linear algebra library). A grid with a
#' single row or column is centred on the second axis, and the grid of
#' data with a single principal axis (such as data of one variable) is laid
#' along this axis.
#'
#' A torus (see [som_grid()]) cannot be laid in a plane without tearing it
#' apart: its units are laid regularly on a flat torus, the product of two
#' ellipses, each within two standard deviations of the centre of the data
#' along its axes. The ellipse of the longest side of the grid is in the
#' plane of the first two principal axes, that of the other side in the
#' plane of the next two, and a ring is laid on the ellipse of the first two
#' axes. Data without enough principal axes of positive variance (four, two
#' for a ring) get the layout of the sheet.
#'
#' `som_init_random()` draws the prototypes at random, with one of three
#' methods:
#'
#' - `"observations"` (default): a random subset of the observations
#'   (drawn with replacement when the grid is larger than the data set).
#'   When there are weights, the probability of choosing an observation is
#'   proportional to its weight.
#' - `"partition"`: a random partition of the observations into balanced
#'   clusters, whose centres of mass are the prototypes. The weights balance
#'   the clusters: the clusters have approximately equal total weights.
#' - `"uniform"`: for vector data, points drawn uniformly in the hypercube
#'   spanned by the observations (the weights do not change this hypercube).
#'   For dissimilarities and kernels, random convex combinations of the
#'   observations, in which the weights give the prior importance of the
#'   observations: if the first observation has weight 2 and the second
#'   weight 1, the coefficient of the first observation is on average twice
#'   that of the second.
#'
#' `som_init_given()` uses given prototypes: a matrix with one row per unit
#' of the prior structure, or the prototypes of a fitted map (for instance to
#' resume a training). For vector data, the prototypes are vectors with one
#' value per variable; for dissimilarities and kernels, they are given by
#' their coefficients over the observations, one column per observation
#' (see [fit()]).
#'
#' @param method the random initialisation method, `"observations"`
#'   (default), `"partition"` or `"uniform"` (see Details).
#' @param prototypes a matrix of prototypes, one per row, or a fitted map,
#'   whose prototypes are used.
#' @returns `som_init_pca()`, `som_init_random()` and `som_init_given()`
#'   return an initialisation, an object of class `"som_init"`.
#' @family SOM fitting
#' @examples
#' X <- cbind(rnorm(500), rnorm(500))
#' grid <- som_grid(7, 7)
#' proto <- initial_prototypes(som_init_pca(), X, grid)
#' plot(X,
#'   pch = "+", col = "red", xlim = range(X[, 1], proto[, 1]),
#'   ylim = range(X[, 2], proto[, 2])
#' )
#' points(proto, pch = 20)
#'
#' # centres of mass of a random partition
#' proto <- initial_prototypes(som_init_random("partition"), X, grid)
#'
#' # a model initialised randomly
#' model <- som_model(grid, init = som_init_random())
#' @export
som_init_pca <- function() {
  structure(list(), class = c("som_init_pca", "som_init"))
}

#' @rdname som_init_pca
#' @export
som_init_random <- function(
  method = c("observations", "partition", "uniform")
) {
  method <- rlang::arg_match(method)
  structure(list(method = method),
    class = c("som_init_random", "som_init")
  )
}

#' @rdname som_init_pca
#' @export
som_init_given <- function(prototypes) {
  type <- NULL
  if (inherits(prototypes, "som_fit")) {
    type <- som_type(prototypes)
    prototypes <- prototypes$prototypes
  } else if (!(is.matrix(prototypes) && is.numeric(prototypes))) {
    cli::cli_abort(
      c("{.arg prototypes} must be a numeric matrix or a fitted map",
        "x" = "{.arg prototypes} is {.obj_type_friendly {prototypes}}."
      )
    )
  }
  if (anyNA(prototypes)) {
    cli::cli_abort(
      c("{.arg prototypes} must not contain missing values",
        "x" = "{.arg prototypes} contains {.val {sum(is.na(prototypes))}}
          missing value{?s}."
      ),
      class = "yasomi_error_missing_data"
    )
  }
  structure(list(prototypes = prototypes, type = type),
    class = c("som_init_given", "som_init")
  )
}

#' Turn a value into an initialisation
#'
#' @param init an initialisation, a matrix of prototypes or a fitted map.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns An object of class `"som_init"`.
#' @noRd
as_som_init <- function(init, arg = rlang::caller_arg(init),
                        call = rlang::caller_env()) {
  if (inherits(init, "som_init")) {
    init
  } else if (inherits(init, "som_fit") || is.matrix(init)) {
    som_init_given(init)
  } else {
    cli::cli_abort(
      c("{.arg {arg}} must be an initialisation of the prototypes",
        "x" = "{.arg {arg}} is {.obj_type_friendly {init}}.",
        "i" = "Use {.fn som_init_pca}, {.fn som_init_random} or
          {.fn som_init_given}, or give a matrix of prototypes."
      ),
      call = call
    )
  }
}

#' @rdname som_init_pca
#' @param init an initialisation, given by `som_init_pca()`,
#'   `som_init_random()` or `som_init_given()`.
#' @param data the data: a numeric matrix or data frame, a `"dist"` object or
#'   a kernel matrix (see [fit()]).
#' @param grid the prior structure of the map (see [som_grid()]).
#' @param weights optional weights of the observations.
#' @returns `initial_prototypes()` returns the initial prototypes, a matrix
#'   with one row per unit of `grid`: vectors for vector data, coefficients
#'   over the observations for dissimilarities and kernels.
#' @export
initial_prototypes <- function(init, data, grid, weights = NULL) {
  init <- as_som_init(init)
  check_som_grid(grid)
  data <- prepare_data(data, missing = TRUE)
  if (!is.null(weights)) {
    check_weights(weights, data_size(data))
  }
  compute_init(init, data, grid, weights)$prototypes
}

#' Compute the initial prototypes of a map
#'
#' @param init an initialisation, an object of class `"som_init"`.
#' @param data the data, prepared by `prepare_data()`.
#' @param grid the prior structure.
#' @param weights the weights of the observations, or `NULL`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with a component `prototypes`; the PCA initialisation of
#'   dissimilarities adds the squared dissimilarities `D`.
#' @noRd
compute_init <- function(init, data, grid, weights,
                         call = rlang::caller_env()) {
  data <- fill_missing_means(data, weights)
  if (inherits(init, "som_init_pca")) {
    init_pca(data, grid, weights, call = call)
  } else if (inherits(init, "som_init_random")) {
    method <- switch(init$method,
      observations = "prototypes",
      partition = "cluster",
      uniform = "random"
    )
    list(prototypes = init_random(data, grid, method, weights))
  } else {
    type <- data_type(data)
    if (!is.null(init$type) && init$type != type) {
      cli::cli_abort(
        c("The initial prototypes must come from a map fitted to the same
          type of data",
          "x" = "They come from a map fitted to {type_description(init$type)},
          but {.arg data} holds {type_description(type)}."
        ),
        class = "yasomi_error_unsupported",
        call = call
      )
    }
    columns <- if (type == "numerical") {
      "one column per variable of {.arg data}"
    } else {
      "one column per observation of {.arg data}"
    }
    n_columns <- if (type == "numerical") ncol(data) else data_size(data)
    check_prototypes(init$prototypes, grid, n_columns, columns, call = call)
    list(prototypes = init$prototypes)
  }
}

#' Describe an initialisation
#'
#' @param init an object of class `"som_init"`.
#' @returns A character string.
#' @noRd
init_description <- function(init) {
  if (inherits(init, "som_init_pca")) {
    "principal component analysis"
  } else if (inherits(init, "som_init_random")) {
    paste0("random (", init$method, ")")
  } else {
    "given prototypes"
  }
}

#' @export
format.som_init <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_text("Initialisation of the prototypes:
                   {init_description(x)}.")
  })
}

#' @export
print.som_init <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Initial prototypes for a type of data
#'
#' `init_pca()` positions the prototypes in the plane of the first two
#' principal axes, `init_random()` draws them at random (see
#' `som_init_pca()`).
#'
#' @param data the data, prepared by `prepare_data()`.
#' @param grid the prior structure.
#' @param weights the weights of the observations, or `NULL`.
#' @param method the random method, in the names of yasomi 0.3:
#'   `"prototypes"`, `"random"` or `"cluster"`.
#' @param call the environment of the call, for the error messages of
#'   `init_pca()`.
#' @returns `init_pca()` returns a list with a component `prototypes` (and,
#'   for dissimilarities, a component `D`, see `compute_init()`);
#'   `init_random()` returns the matrix of the prototypes.
#' @noRd
init_pca <- function(data, grid, weights, call = rlang::caller_env()) {
  UseMethod("init_pca")
}

#' @rdname init_pca
#' @noRd
init_random <- function(data, grid, method, weights) {
  UseMethod("init_random")
}

#' Replace the missing values of vector data by the means of their variables
#'
#' @param data the data, prepared by `prepare_data()`.
#' @param weights the weights of the observations, or `NULL`.
#' @returns `data`, whose missing values, for vector data, are replaced by
#'   the (weighted) means of the observed values of their variables.
#' @noRd
fill_missing_means <- function(data, weights) {
  if (data_type(data) == "numerical" && anyNA(data)) {
    means <- data_scaling(data, weights, "centre")$centre
    missing <- which(is.na(data), arr.ind = TRUE)
    data[missing] <- means[missing[, 2]]
  }
  data
}

#' Standard deviations along the principal axes of the data
#'
#' The principal axes are those of the PCA initialisation (see
#' `som_init_pca()`): a weighted principal component analysis for vector
#' data, a classical multidimensional scaling for dissimilarities and a
#' kernel principal component analysis for a kernel matrix.
#'
#' @param data the data, prepared by `prepare_data()`, without missing
#'   values.
#' @param weights the weights of the observations, or `NULL`.
#' @returns The standard deviations along the principal axes, in decreasing
#'   order.
#' @noRd
principal_sdev <- function(data, weights) {
  if (data_type(data) == "numerical") {
    return(weighted_pca(data, weights)$sdev)
  }
  centring <- if (is.null(weights)) rep(1, data_size(data)) else weights
  gram <- if (inherits(data, "dist")) {
    -0.5 * weighted_double_centering(as.matrix(data^2, diag = 0), centring)
  } else {
    weighted_double_centering(data, centring)
  }
  gram_pca(gram, weights)$sdev
}

#' Regular grid in a principal plane
#'
#' Lays the units of a grid regularly in the plane of two principal axes of
#' the data, within two standard deviations of the centre along each axis
#' (see `som_init_pca()`). The first principal axis goes along the longest
#' side of the grid. A grid with a single row or a single column is centred
#' along the corresponding axis, and a missing principal axis (data of one
#' variable) has a zero standard deviation, so that the grid is laid along
#' the only axis.
#'
#' @param sdev the standard deviations along the principal axes, in
#'   decreasing order (at least the first two when they exist).
#' @param grid a `"som_grid"` object.
#' @returns A list with components `coordinates`, a matrix with one row per
#'   unit and two columns, the coordinates of the units along the two axes,
#'   and `axes`, the indices of these two principal axes; for a torus laid
#'   on a flat torus, see `torus_grid_layout()`.
#' @noRd
pca_grid_layout <- function(sdev, grid) {
  if (isTRUE(grid$toroidal)) {
    ## a ring needs two principal axes, a torus four
    needed <- if (min(grid$xdim, grid$ydim) == 1) 2L else 4L
    padded <- c(sdev, numeric(4))
    if (grid$size > 1 && padded[needed] > 1e-8 * padded[1]) {
      return(torus_grid_layout(sdev, grid))
    }
  }
  sdev <- c(sdev, 0, 0)[1:2]
  ## the more detailled axis is assigned to the first principal axis
  axes <- if (grid$xdim >= grid$ydim) 1:2 else 2:1
  x_sd <- sdev[axes[1]]
  y_sd <- sdev[axes[2]]
  hexagonal <- grid$topology == "hexagonal" && grid$xdim > 1
  if (grid$xdim == 1) {
    x <- 0
  } else if (hexagonal) {
    xspan <- grid$xdim - 1
    if (grid$ydim > 1) {
      xspan <- xspan + 0.5
    }
    x <- seq(from = -2 * x_sd, by = 4 * x_sd / xspan, length.out = grid$xdim)
  } else {
    x <- seq(from = -2 * x_sd, to = 2 * x_sd, length.out = grid$xdim)
  }
  y <- if (grid$ydim == 1) {
    0
  } else {
    seq(from = 2 * y_sd, to = -2 * y_sd, length.out = grid$ydim)
  }
  coordinates <- as.matrix(expand.grid(x = x, y = y))
  ## correction for hexagonal grids
  if (hexagonal) {
    coordinates[, 1] <- coordinates[, 1] + rep(c(0, 2 * x_sd / xspan),
      each = grid$xdim, length.out = nrow(coordinates)
    )
  }
  list(coordinates = coordinates, axes = axes)
}

#' Flat torus in the principal axes
#'
#' A torus cannot be laid in a plane without tearing it: its units are laid
#' on a flat torus, the product of two ellipses, in the space of the first
#' four principal axes of the data. Each ellipse spans two standard
#' deviations from the centre along its two axes; the ellipse of the
#' longest side of the grid (the dimension with the most units) is in the
#' plane of the first two axes, the other one in the plane of the next
#' two. A ring (a torus with a single row or column) is laid on the ellipse
#' of the first two axes. `pca_grid_layout()` calls it only for data with
#' enough principal axes of positive variance (four, two for a ring).
#'
#' @inheritParams pca_grid_layout
#' @returns A list with components `coordinates`, a matrix with one row per
#'   unit and one column per principal axis (two for a ring, four
#'   otherwise), and `axes`, the indices of these axes.
#' @noRd
torus_grid_layout <- function(sdev, grid) {
  sdev <- c(sdev, numeric(4))[1:4]
  hexagonal <- grid$topology == "hexagonal" && grid$ydim > 1
  height <- if (hexagonal) sqrt(3) / 2 else 1
  ## the angles of the units along the rows and the columns of the torus
  along_rows <- 2 * pi * (grid$pts[, 1] - min(grid$pts[, 1])) / grid$xdim
  along_columns <- 2 * pi * (max(grid$pts[, 2]) - grid$pts[, 2]) /
    (grid$ydim * height)
  angles <- if (grid$xdim >= grid$ydim) {
    cbind(along_rows, along_columns)
  } else {
    cbind(along_columns, along_rows)
  }
  if (min(grid$xdim, grid$ydim) == 1) {
    coordinates <- 2 * cbind(
      sdev[1] * cos(angles[, 1]), sdev[2] * sin(angles[, 1])
    )
    return(list(coordinates = unname(coordinates), axes = 1:2))
  }
  coordinates <- 2 * cbind(
    sdev[1] * cos(angles[, 1]), sdev[2] * sin(angles[, 1]),
    sdev[3] * cos(angles[, 2]), sdev[4] * sin(angles[, 2])
  )
  list(coordinates = unname(coordinates), axes = 1:4)
}

#' Pad a matrix of principal axes with zero columns
#'
#' @param axes a matrix with one principal axis per column.
#' @param columns the number of columns needed.
#' @returns `axes`, with zero columns added when it has fewer than
#'   `columns`.
#' @noRd
pad_axes <- function(axes, columns = 2L) {
  if (ncol(axes) < columns) {
    axes <- cbind(axes, matrix(0, nrow(axes), columns - ncol(axes)))
  }
  axes
}

#' PCA initialisation of vector data
#'
#' The principal components are computed by `weighted_pca()`.
#'
#' @inheritParams init_pca
#' @returns A list with a component `prototypes`.
#' @noRd
#' @export
init_pca.default <- function(data, grid, weights,
                             call = rlang::caller_env()) {
  ## we don't scale the data
  data_pca <- weighted_pca(as.matrix(data), weights)
  layout <- pca_grid_layout(data_pca$sdev, grid)
  ## map back the grid to the original space
  mapped <- tcrossprod(
    layout$coordinates,
    pad_axes(data_pca$rotation, max(layout$axes))[, layout$axes, drop = FALSE]
  )
  ## decentering
  list(prototypes = sweep(mapped, 2, data_pca$center, "+"))
}

#' Weighted principal component analysis
#'
#' The principal components of the observations weighted by `weights`: the
#' eigendecomposition of their weighted covariance matrix, whose
#' denominator is the total weight (the number of observations without
#' weights), so that unit weights give the same result as no weights,
#' integer weights the same result as replicated observations, and the
#' weights act only through their proportions.
#'
#' The axes are oriented by `orient_axes()`, so that the initialisation
#' does not depend on the signs chosen by the linear algebra library.
#'
#' @param data a numerical matrix.
#' @param weights the weights of the observations, or `NULL`.
#' @returns A list with components `center`, the weighted mean, `sdev`, the
#'   standard deviations of the principal components (in decreasing
#'   order), and `rotation`, the principal axes (one per column).
#' @noRd
weighted_pca <- function(data, weights) {
  if (is.null(weights)) {
    weights <- rep(1, nrow(data))
  }
  total <- sum(weights)
  center <- colSums(data * weights) / total
  centred <- sweep(data, 2, center)
  decomposition <- eigen(crossprod(centred * sqrt(weights)) / total,
    symmetric = TRUE
  )
  scores <- centred[weights > 0, , drop = FALSE] %*% decomposition$vectors
  list(
    center = center,
    sdev = sqrt(pmax(decomposition$values, 0)),
    rotation = orient_axes(decomposition$vectors, scores)
  )
}

#' Orient principal axes
#'
#' The sign of an eigenvector is arbitrary: linear algebra libraries (the
#' reference LAPACK, OpenBLAS, Accelerate, MKL) can return either, so that
#' the PCA initialisation, and the whole training, would depend on the
#' platform. Each axis is oriented so that the score of largest absolute
#' value along it is positive (the first one, in the order of the
#' observations, among those equal up to rounding errors): the observation
#' farthest from the centre along the axis is on its positive side. The
#' scores are those of the observations of positive weight, not weighted,
#' so that integer weights orient the axes as replicated observations, and
#' the vector and the relational initialisations of the same data agree.
#'
#' @param axes a matrix with one axis per column.
#' @param scores the scores of the observations of positive weight along
#'   the axes, one column per axis.
#' @returns `axes`, with the sign of some columns changed.
#' @noRd
orient_axes <- function(axes, scores) {
  signs <- apply(scores, 2, function(score) {
    largest <- max(abs(score))
    first <- which(abs(score) >= largest * (1 - 1e-8))[1]
    if (score[first] < 0) -1 else 1
  })
  sweep(axes, 2, signs, "*")
}

#' Principal axes of a weighted Gram matrix
#'
#' The principal components of points known by their Gram matrix `gram`,
#' centred on the weighted centre of mass of the points: with \eqn{P} the
#' diagonal matrix of the weights divided by their total, the eigenvalues of
#' \eqn{P^{1/2} G P^{1/2}} are the variances of the principal components
#' (with the total weight as denominator, as in `weighted_pca()`), and its
#' eigenvectors \eqn{v} give the coefficients \eqn{P^{1/2} v /
#' \sqrt{\lambda}} of the principal axes over the centred points. The
#' axes are oriented by `orient_axes()`.
#'
#' @param gram the Gram matrix of the centred points.
#' @param weights the weights of the points, or `NULL`.
#' @returns A list with components `sdev`, the standard deviations of the
#'   principal components with a positive variance, `axes`, the
#'   coefficients of the corresponding axes over the centred points (one
#'   axis per column), and `smallest`, the smallest eigenvalue of
#'   \eqn{W^{1/2} G W^{1/2}}, with \eqn{W} the diagonal matrix of the
#'   weights (the smallest eigenvalue of `gram` without weights).
#' @noRd
gram_pca <- function(gram, weights) {
  if (is.null(weights)) {
    weights <- rep(1, nrow(gram))
  }
  total <- sum(weights)
  root <- sqrt(weights / total)
  decomposition <- eigen(gram * tcrossprod(root), symmetric = TRUE)
  positive <- decomposition$values > 0
  values <- decomposition$values[positive]
  ## the eigenvectors are the scores of the points multiplied by the
  ## square roots of their weights, up to a factor
  vectors <- decomposition$vectors[, positive, drop = FALSE]
  scores <- vectors[root > 0, , drop = FALSE] / root[root > 0]
  axes <- orient_axes(vectors, scores) * root
  list(
    sdev = sqrt(values),
    axes = sweep(axes, 2, sqrt(values), "/"),
    smallest = total * min(decomposition$values)
  )
}

#' @rdname init_pca.default
#' @noRd
#' @export
init_random.default <- function(data, grid, method, weights) {
  prototypes_random(data, grid$size, method, weights)
}

#' Classical MDS initialisation of dissimilarity data
#'
#' Computes the principal axes of the doubly centred matrix of the squared
#' dissimilarities (centred on the weighted centre of mass, see
#' `gram_pca()`), generates a regular grid in the plane spanned by the first
#' two axes, and returns the nodes of the grid as linear combinations of
#' the observations. When the dissimilarities are Euclidean distances
#' between vectors, this is equivalent to `init_pca.default()`.
#'
#' @inheritParams init_pca
#' @returns A list with components `prototypes`, the coefficients of the
#'   prototypes over the observations, which sum to one, and `D`, the matrix
#'   of the squared dissimilarities.
#' @noRd
#' @export
init_pca.dist <- function(data, grid, weights,
                          call = rlang::caller_env()) {
  D <- as.matrix(data^2, diag = 0)
  centring <- if (is.null(weights)) rep(1, nrow(D)) else weights
  ## classical MDS: the Gram matrix of the centred observations
  data_pca <- gram_pca(-0.5 * weighted_double_centering(D, centring), weights)
  layout <- pca_grid_layout(data_pca$sdev, grid)
  ## map back the grid to the dissimilarity space: coefficients over the
  ## observations centred on their (weighted) centre of mass, completed so
  ## that they sum to one
  prototypes <- complete_coefficients(
    tcrossprod(
      layout$coordinates,
      pad_axes(data_pca$axes, max(layout$axes))[, layout$axes, drop = FALSE]
    ),
    centring
  )
  list(prototypes = prototypes, D = D)
}

#' @rdname init_pca.dist
#' @noRd
#' @export
init_random.dist <- function(data, grid, method, weights) {
  convex_prototypes_random(data, grid$size, method, weights)
}

#' Kernel PCA initialisation of kernel data
#'
#' Computes the principal axes of the doubly centred kernel matrix (centred
#' on the weighted centre of mass, see `gram_pca()`), generates a regular
#' grid in the plane spanned by the first two axes, and returns the nodes
#' of the grid as linear combinations of the images of the observations.
#' When the kernel matrix holds the inner products of vectors, this is
#' equivalent to `init_pca.default()`.
#'
#' @inheritParams init_pca
#' @returns A list with a component `prototypes`, the coefficients of the
#'   prototypes over the observations, which sum to one.
#' @noRd
#' @export
init_pca.kernel_matrix <- function(data, grid, weights,
                                   call = rlang::caller_env()) {
  centring <- if (is.null(weights)) rep(1, nrow(data)) else weights
  data_pca <- gram_pca(weighted_double_centering(data, centring), weights)
  if (data_pca$smallest < -sqrt(.Machine$double.eps)) {
    # nolint next: object_usage_linter. Used in a cli message.
    smallest <- data_pca$smallest
    cli::cli_warn(
      c("The centred kernel matrix is not positive semi-definite",
        "i" = "Its smallest eigenvalue is {.val {smallest}}."
      ),
      class = "yasomi_warning_negative",
      call = call
    )
  }
  layout <- pca_grid_layout(data_pca$sdev, grid)
  ## map back the grid to the feature space: coefficients over the centred
  ## images of the observations, completed so that they sum to one
  prototypes <- complete_coefficients(
    tcrossprod(
      layout$coordinates,
      pad_axes(data_pca$axes, max(layout$axes))[, layout$axes, drop = FALSE]
    ),
    centring
  )
  list(prototypes = prototypes)
}

#' @rdname init_pca.kernel_matrix
#' @noRd
#' @export
init_random.kernel_matrix <- function(data, grid, method, weights) {
  convex_prototypes_random(data, grid$size, method, weights)
}

#' Random initial prototypes for vector data
#'
#' Implements the random initialisations (see `som_init_random()`) for vector
#' data, also used by the k-means.
#'
#' @param data a matrix or data frame of observations.
#' @param nb the number of prototypes.
#' @param method the initialisation method, `"prototypes"`, `"random"` or
#'   `"cluster"` (see `compute_init()`).
#' @param weights optional weights of the observations.
#' @returns A matrix of `nb` prototypes, one per row.
#' @noRd
prototypes_random <- function(data, nb,
                              method = c("prototypes", "random", "cluster"),
                              weights) {
  method <- match.arg(method)
  data <- as.matrix(data)
  nb_data <- nrow(data)
  if (method == "prototypes" || (method == "cluster" && nb >= nb_data)) {
    if (missing(weights) || is.null(weights)) {
      chosen <- sample(nb_data, size = nb, replace = nb > nb_data)
    } else {
      chosen <- sample(nb_data,
        size = nb, replace = nb > nb_data, prob = weights
      )
    }
    data[chosen, , drop = FALSE]
  } else if (method == "random") {
    ## weights do not need to be taken into account here
    result <- matrix(0, ncol = ncol(data), nrow = nb)
    for (i in seq_len(ncol(data))) {
      therange <- range(data[, i])
      result[, i] <- runif(nb, min = therange[1], max = therange[2])
    }
    result
  } else {
    result <- matrix(0, ncol = ncol(data), nrow = nb)
    if (missing(weights) || is.null(weights)) {
      clusters <- random_partition(nb_data, nb)
      for (i in seq_len(nb)) {
        result[i, ] <- colMeans(data[clusters == i, , drop = FALSE])
      }
    } else {
      total_weight <- sum(weights)
      subsets <- sample(nb_data)
      breaks <- seq(from = 0, to = total_weight, length.out = nb + 1)
      sums <- cumsum(weights[subsets])
      for (i in 1:nb) {
        the_subset <- subsets[sums > breaks[i] & sums <= breaks[i + 1]]
        subset_data <- matrix(data[the_subset, ], ncol = ncol(data))
        weighted <- sweep(subset_data, 1, weights[the_subset], "*")
        result[i, ] <- colSums(weighted) / sum(weights[the_subset])
      }
    }
    result
  }
}

#' Random partition of the observations into balanced clusters
#'
#' @param nb_data the number of observations.
#' @param nb the number of clusters, at most `nb_data`.
#' @returns The cluster of each observation, from 1 to `nb`, the clusters
#'   of a random permutation of the observations cut into `nb` intervals
#'   of (almost) equal lengths.
#' @noRd
random_partition <- function(nb_data, nb) {
  ## cut() needs at least two intervals
  if (nb == 1) {
    return(rep(1L, nb_data))
  }
  cut(sample(nb_data), nb, labels = FALSE, include.lowest = TRUE)
}

#' Random initial prototypes as convex combinations of the observations
#'
#' Implements the random initialisations (see `som_init_random()`) for
#' dissimilarity and kernel data, also used by the kernel k-means.
#'
#' @param data a dissimilarity or kernel matrix.
#' @inheritParams prototypes_random
#' @returns A matrix of `nb` rows, the coefficients of the prototypes over
#'   the observations (each row sums to one).
#' @noRd
convex_prototypes_random <- function(data, nb,
                                     method = c(
                                       "prototypes", "random", "cluster"
                                     ),
                                     weights) {
  method <- match.arg(method)
  nb_data <- data_size(data)
  if (method == "prototypes" || (method == "cluster" && nb >= nb_data)) {
    protos <- matrix(0, ncol = nb_data, nrow = nb)
    if (missing(weights) || is.null(weights)) {
      chosen <- sample(nb_data, size = nb, replace = nb > nb_data)
      protos[cbind(1:nb, chosen)] <- 1
    } else {
      chosen <- sample(nb_data,
        size = nb, replace = nb > nb_data, prob = weights
      )
      protos[cbind(1:nb, chosen)] <- 1
    }
  } else if (method == "random") {
    if (missing(weights) || is.null(weights)) {
      protos <- matrix(runif(nb_data * nb), ncol = nb_data, nrow = nb)
    } else {
      protos <- matrix(runif(nb_data * nb, max = rep(weights, each = nb)),
        ncol = nb_data, nrow = nb
      )
    }
    protos <- sweep(protos, 1, rowSums(protos), "/")
  } else {
    protos <- matrix(0, ncol = nb_data, nrow = nb)
    if (missing(weights) || is.null(weights)) {
      clusters <- random_partition(nb_data, nb)
      protos[cbind(clusters, 1:nb_data)] <- 1
      protos <- sweep(protos, 1, rowSums(protos), "/")
    } else {
      total_weight <- sum(weights)
      subsets <- sample(nb_data)
      breaks <- seq(from = 0, to = total_weight, length.out = nb + 1)
      sums <- cumsum(weights[subsets])
      for (i in 1:nb) {
        the_subset <- subsets[sums > breaks[i] & sums <= breaks[i + 1]]
        protos[i, the_subset] <- weights[the_subset]
      }
      protos <- sweep(protos, 1, rowSums(protos), "/")
    }
  }
  protos
}
