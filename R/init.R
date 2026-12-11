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
#' analysis ([stats::prcomp()] without weights, [stats::princomp()] on the
#' weighted covariance matrix with weights); for dissimilarities, by a
#' classical multidimensional scaling (the doubly centred squared
#' dissimilarities are weighted by the weights of the observations); for a
#' kernel, by a kernel principal component analysis (which ignores the
#' weights). These methods are equivalent when the dissimilarities are the
#' Euclidean distances between the vectors and the kernel is their inner
#' product, without weights, up to the direction of the axes and to the
#' size of the grid ([stats::prcomp()] divides the variances by \eqn{n - 1},
#' the other methods by \eqn{n}). The first principal axis goes along the
#' longest side of the grid, within two standard deviations of the centre
#' of the data, and the second one along the other side. A grid with a
#' single row or column is centred on the second axis, and the grid of
#' data with a single principal axis (such as data of one variable) is laid
#' along this axis.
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
  data <- prepare_data(data)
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
#'   dissimilarities adds the squared dissimilarities `D` and the norms of
#'   the centred observations `data_norms` used by the extended relational
#'   formula.
#' @noRd
compute_init <- function(init, data, grid, weights,
                         call = rlang::caller_env()) {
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
#'   for dissimilarities, components `D` and `data_norms`, see
#'   `compute_init()`); `init_random()` returns the matrix of the
#'   prototypes.
#' @noRd
init_pca <- function(data, grid, weights, call = rlang::caller_env()) {
  UseMethod("init_pca")
}

#' @rdname init_pca
#' @noRd
init_random <- function(data, grid, method, weights) {
  UseMethod("init_random")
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
#'   and `axes`, the indices of these two principal axes.
#' @noRd
pca_grid_layout <- function(sdev, grid) {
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

#' Pad a matrix of principal axes to two columns
#'
#' @param axes a matrix with one principal axis per column.
#' @returns `axes`, with zero columns added when it has fewer than two.
#' @noRd
pad_axes <- function(axes) {
  if (ncol(axes) < 2L) {
    axes <- cbind(axes, matrix(0, nrow(axes), 2L - ncol(axes)))
  }
  axes
}

#' PCA initialisation of vector data
#'
#' Without weights, the principal components are computed by
#' [stats::prcomp()]; with weights, [stats::princomp()] computes them from
#' the weighted covariance matrix given by [stats::cov.wt()].
#'
#' @inheritParams init_pca
#' @returns A list with components `prototypes` and `data_pca`, the result
#'   of [stats::prcomp()] or [stats::princomp()].
#' @noRd
#' @export
init_pca.default <- function(data, grid, weights,
                             call = rlang::caller_env()) {
  ## we don't scale the data
  if (is.null(weights)) {
    data_pca <- prcomp(data)
  } else {
    data_pca <- princomp(covmat = cov.wt(data, weights))
  }
  layout <- pca_grid_layout(data_pca$sdev, grid)
  ## map back the grid to the original space
  axes <- if (inherits(data_pca, "prcomp")) {
    data_pca$rotation
  } else {
    unclass(data_pca$loadings)
  }
  mapped <- tcrossprod(
    layout$coordinates, pad_axes(axes)[, layout$axes, drop = FALSE]
  )
  ## decentering
  prototypes <- sweep(mapped, 2, data_pca$center, "+")
  list(prototypes = prototypes, data_pca = data_pca)
}

#' @rdname init_pca.default
#' @noRd
#' @export
init_random.default <- function(data, grid, method, weights) {
  prototypes_random(data, grid$size, method, weights)
}

#' Classical MDS initialisation of dissimilarity data
#'
#' Computes the eigendecomposition of the doubly centred matrix of the
#' squared dissimilarities (weighted by the weights of the observations),
#' generates a regular grid in the plane spanned by the first two
#' eigenvectors, and returns the nodes of the grid as linear combinations of
#' the observations. When the dissimilarities are Euclidean distances
#' between vectors, this is equivalent to `init_pca.default()`.
#'
#' @inheritParams init_pca
#' @returns A list with components `prototypes`, the coefficients of the
#'   prototypes over the observations (they do not sum to one), `D`, the
#'   matrix of the squared dissimilarities, and `data_norms`, the diagonal of
#'   the doubly centred matrix, for the extended relational formula.
#' @noRd
#' @export
init_pca.dist <- function(data, grid, weights,
                          call = rlang::caller_env()) {
  D <- as.matrix(data^2, diag = 0)
  ## we do something very close to MDS and kernel PCA
  ## first double centering
  if (is.null(weights)) {
    d_centred <- -0.5 * double_centering(D)
  } else {
    d_centred <- -0.5 * weighted_double_centering(D, weights)
  }
  ## then eigenanalysis
  d_eigen <- eigen(d_centred, symmetric = TRUE)
  ## normalize (positive eigen values only)
  positive <- d_eigen$values > 0
  d_eigen$vectors[, positive] <- sweep(
    d_eigen$vectors[, positive], 2, sqrt(d_eigen$values[positive]), "/"
  )
  ## compute standard deviations
  sdev <- sqrt(d_eigen$values[positive] / nrow(D))

  layout <- pca_grid_layout(sdev, grid)
  ## map back the grid to the dissimilarity space
  prototypes <- tcrossprod(
    layout$coordinates, d_eigen$vectors[, layout$axes, drop = FALSE]
  )
  list(prototypes = prototypes, D = D, data_norms = diag(d_centred))
}

#' @rdname init_pca.dist
#' @noRd
#' @export
init_random.dist <- function(data, grid, method, weights) {
  convex_prototypes_random(data, grid$size, method, weights)
}

#' Kernel PCA initialisation of kernel data
#'
#' Computes the eigendecomposition of the doubly centred kernel matrix,
#' generates a regular grid in the plane spanned by the first two
#' eigenvectors, and returns the nodes of the grid as linear combinations of
#' the images of the observations. When the kernel matrix holds the inner
#' products of vectors, this is equivalent to `init_pca.default()`. The
#' weights are not used.
#'
#' @inheritParams init_pca
#' @returns A list with a component `prototypes`, the coefficients of the
#'   prototypes over the observations.
#' @noRd
#' @export
init_pca.kernel_matrix <- function(data, grid, weights,
                                   call = rlang::caller_env()) {
  ## we do something very close to MDS and kernel PCA
  ## first double centering
  d_centred <- double_centering(data)
  ## then eigenanalysis
  d_eigen <- eigen(d_centred, symmetric = TRUE)
  min.eigenvalue <- min(d_eigen$values)
  if (min.eigenvalue < -sqrt(.Machine$double.eps)) {
    cli::cli_warn(
      c("The centred kernel matrix is not positive semi-definite",
        "i" = "Its smallest eigenvalue is {.val {min.eigenvalue}}."
      ),
      class = "yasomi_warning_negative",
      call = call
    )
  }
  ## normalize (positive eigen values only)
  positive <- d_eigen$values > 0
  d_eigen$vectors[, positive] <- sweep(
    d_eigen$vectors[, positive], 2, sqrt(d_eigen$values[positive]), "/"
  )
  ## and center
  d_eigen$vectors <- scale(d_eigen$vectors, scale = FALSE)
  ## compute standard deviations
  sdev <- sqrt(d_eigen$values[positive] / nrow(data))

  layout <- pca_grid_layout(sdev, grid)
  ## map back the grid to the dissimilarity space
  ## and centers at the same time
  prototypes <- tcrossprod(
    layout$coordinates, d_eigen$vectors[, layout$axes, drop = FALSE]
  ) + 1 / nrow(data)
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
      data[sample(nb_data, size = nb, replace = nb > nb_data), ]
    } else {
      data[sample(nb_data, size = nb, replace = nb > nb_data, prob = weights), ]
    }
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
      clusters <- cut(sample(nb_data), nb,
        labels = FALSE, include.lowest = TRUE
      )
      for (i in 1:nb) {
        result[i, ] <- colMeans(
          as.matrix(data[clusters == i, ], ncol = ncol(data))
        )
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
      clusters <- cut(sample(nb_data), nb,
        labels = FALSE, include.lowest = TRUE
      )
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
