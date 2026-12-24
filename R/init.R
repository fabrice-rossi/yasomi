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
#' A cylinder or a torus (see [som_grid()]) cannot be laid in a plane
#' without tearing it apart. The units of a torus are laid regularly on a
#' flat torus, the product of two ellipses, each within two standard
#' deviations of the centre of the data along its axes: the ellipse of the
#' longest side of the grid is in the plane of the first two principal
#' axes, that of the other side in the plane of the next two. The units of
#' a cylinder are laid regularly on an elliptic cylinder, the product of an
#' ellipse (the side that wraps) and a segment (the other side), within two
#' standard deviations of the centre. Data that turn around a circle have
#' two principal axes of about the same standard deviation: the ellipse is
#' in the plane of the first two principal axes or of the second and third
#' ones, whichever have the closest standard deviations, and the segment
#' along the remaining one of the first three axes. A ring is laid on the
#' ellipse of the first two axes. Data without enough principal axes of
#' positive variance get the layout of the sheet: a torus needs four, a
#' cylinder three and a ring two. The units of a sphere (see
#' [som_sphere()]) are laid on the ellipsoid of the first three principal
#' axes, within two standard deviations of the centre along each of them,
#' its poles on the third axis; a missing axis (in data of one or two
#' variables) flattens the ellipsoid.
#'
#' The exact principal axes need the eigendecomposition of a matrix whose
#' size is the number of variables for vector data, and the number of
#' observations for dissimilarities and kernels: its cost grows as the cube
#' of that size, about 1 s for 2000 observations and half a minute for
#' 8000. `method = "randomised"` computes only the axes that the grid needs
#' (two
#' for a sheet or a ring, three for a cylinder or a sphere, four for a
#' torus) by the randomised subspace iteration of Halko, Martinsson and
#' Tropp (2011): the matrix is multiplied by random directions (ten more
#' than the axes needed), four more times by the result, and the axes are
#' those of the matrix restricted to the subspace found. Its cost grows as
#' the square of the size only (as the product of the numbers of
#' observations and of variables for vector data). Its axes are within
#' \eqn{10^{-4}}{1e-4} radian of the exact ones on the countries, whose
#' second and third principal axes have close variances (0.43 and 0.40
#' times the first one): such axes converge the most slowly. The random
#' directions are drawn from a fixed seed,
#' without changing the random numbers of the session: the initialisation
#' is deterministic. For a kernel, the randomised method does not check
#' that the matrix is positive semi-definite, which needs its whole
#' spectrum. By default, `method = "auto"` computes the exact axes when the
#' matrix has at most 2000 rows, and the randomised ones beyond.
#'
#' `som_init_random()` draws the prototypes at random, with one of four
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
#' - `"kmeans++"`: the seeding of k-means++ (Arthur and Vassilvitskii,
#'   2007), spread over the data. The first prototype is an observation
#'   drawn at random. Each next one is an observation drawn with a
#'   probability proportional to its squared distance to the closest
#'   prototype already drawn (times its weight, when there are weights).
#'   With `candidates` greater than 1, each step draws that many
#'   observations and keeps the one that lowers most the sum of the squared
#'   distances of the observations to their closest prototypes: the greedy
#'   variant of scikit-learn, whose default is \eqn{2 + \lfloor \log k
#'   \rfloor}{2 + floor(log(k))} candidates for \eqn{k} prototypes. It is
#'   the default initialisation of [kmeans_model()]. Its prototypes are
#'   observations placed on the grid in a random order: a map is better
#'   started by the PCA.
#'
#'   k-means++ draws the outliers, which are far from the other
#'   observations. With `cap`, the squared distances are capped at their
#'   quantile of order `1 - cap` at each step, so that the farthest
#'   observations are drawn no more often than the others: a simpler form
#'   of the thresholded seeding of Bhaskara, Vadgama and Xu (2019), which
#'   needs the number of outliers. `cap` should be at least the share of
#'   the outliers; with `cap = 0.2`, the seeding is as spread as k-means++
#'   on data without outliers. It is the default of a k-means with robust
#'   updates.
#'
#' `som_init_given()` uses given prototypes: a matrix with one row per unit
#' of the prior structure, or the prototypes of a fitted map (for instance to
#' resume a training). For vector data, the prototypes are vectors with one
#' value per variable; for dissimilarities and kernels, they are given by
#' their coefficients over the observations, one column per observation
#' (see [fit()]).
#'
#' `som_init_layout()` starts the map from a layout of the observations in
#' the plane computed beforehand, by UMAP, t-SNE, multidimensional scaling
#' or the positions of the observations on another map: a layout already
#' organised at the large scale, which the training then refines.
#' The layout is turned onto its principal axes (weighted by the weights of
#' the observations, and oriented as those of `som_init_pca()`), the first
#' one along the longest side of the grid, and each axis is stretched
#' linearly onto the extent of the grid, which changes the aspect ratio of
#' the layout. Each unit then starts from the weighted mean of the
#' `neighbours` observations closest to it in that plane, among those of
#' positive weight (ties broken by the order of the observations): a vector
#' for vector data, a convex combination of the observations for
#' dissimilarities and kernels. The units in the empty regions of the
#' layout, between its groups, get the means of the observations at their
#' edges, and form the ridges of the u-matrix. The layout has one row per
#' observation of the data given to [fit()], in the same order; for a
#' contingency table (see [fit()]), one row per row of the table, then one
#' per column. A planar layout suits a sheet: on a cylinder or a torus, it
#' is laid on the rectangle of the grid, whose edges are glued, and a
#' sphere is not supported. The map starts organised: train it from a
#' smaller radius than the default, for instance a tenth of the diameter of
#' the grid, with fewer steps (`max_radius` and `steps` of [som_model()]).
#'
#' @param method for `som_init_pca()`, the computation of the principal
#'   axes, `"auto"` (default), `"exact"` or `"randomised"`; for
#'   `som_init_random()`,
#'   the random initialisation method, `"observations"` (default),
#'   `"partition"`, `"uniform"` or `"kmeans++"` (see Details).
#' @param candidates for `"kmeans++"`, the number of observations drawn at
#'   each step: 1 (default) for the original algorithm, more for the greedy
#'   variant (see Details).
#' @param cap for `"kmeans++"`, the share of the largest squared distances
#'   that are capped, between 0 (default, none) and 1 (see Details).
#' @param prototypes a matrix of prototypes, one per row, or a fitted map
#'   or k-means clustering, whose prototypes are used.
#' @param layout the coordinates of the observations in the plane, a
#'   numeric matrix or data frame with two columns and one row per
#'   observation, without missing values.
#' @param neighbours the number of observations whose mean starts each unit
#'   (10 by default).
#' @returns `som_init_pca()`, `som_init_random()`, `som_init_given()` and
#'   `som_init_layout()` return an initialisation, an object of class
#'   `"som_init"`.
#' @references Arthur, D. and Vassilvitskii, S. (2007) k-means++: the
#'   advantages of careful seeding, in: *Proceedings of the 18th Annual
#'   ACM-SIAM Symposium on Discrete Algorithms (SODA 2007)*, pp. 1027--1035.
#'
#'   Bhaskara, A., Vadgama, S. and Xu, H. (2019) Greedy sampling for
#'   approximate clustering in the presence of outliers, in: *Advances in
#'   Neural Information Processing Systems 32 (NeurIPS 2019)*, pp.
#'   11148--11157.
#'
#'   Halko, N., Martinsson, P. G. and Tropp, J. A. (2011) Finding structure
#'   with randomness: probabilistic algorithms for constructing approximate
#'   matrix decompositions, *SIAM Review*, 53(2), 217--288.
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
#'
#' # the principal axes computed by the randomised method, for large
#' # dissimilarity or kernel data
#' model <- som_model(grid, init = som_init_pca("randomised"))
#'
#' # a map of the countries started from a layout of them in the plane,
#' # here by multidimensional scaling of their Manhattan distances, and
#' # trained from a smaller radius
#' X <- scale(na.omit(countries[, 8:26]))
#' layout <- cmdscale(dist(X, method = "manhattan"))
#' large <- som_grid(20, 12, topology = "hexagonal")
#' started <- som_model(large,
#'   init = som_init_layout(layout), max_radius = 3, min_radius = 1
#' )
#' fit(started, X)
#' @export
som_init_pca <- function(method = c("auto", "exact", "randomised")) {
  method <- rlang::arg_match(method)
  structure(list(method = method), class = c("som_init_pca", "som_init"))
}

#' @rdname som_init_pca
#' @export
som_init_random <- function(
  method = c("observations", "partition", "uniform", "kmeans++"),
  candidates = 1, cap = 0
) {
  method <- rlang::arg_match(method)
  check_count(candidates)
  check_number(cap)
  if (cap >= 1) {
    cli::cli_abort(
      c("{.arg cap} must be a share below 1",
        "x" = "{.arg cap} is {.val {cap}}."
      )
    )
  }
  # nolint next: object_usage_linter. Used in a cli message.
  unused <- c("candidates", "cap")[c(candidates != 1, cap > 0)]
  if (length(unused) > 0L && method != "kmeans++") {
    cli::cli_abort(
      c("{.arg {unused}} {?is/are} only used by the {.val kmeans++} method",
        "x" = "{.arg method} is {.val {method}}."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  structure(
    list(method = method, candidates = as.integer(candidates), cap = cap),
    class = c("som_init_random", "som_init")
  )
}

#' @rdname som_init_pca
#' @export
som_init_given <- function(prototypes) {
  type <- NULL
  if (inherits(prototypes, "kmeans_fit")) {
    prototypes <- kmeans_map(prototypes)
  }
  if (inherits(prototypes, "som_fit")) {
    type <- som_type(prototypes)
    prototypes <- prototypes$prototypes
  } else if (!(is.matrix(prototypes) && is.numeric(prototypes))) {
    cli::cli_abort(
      c("{.arg prototypes} must be a numeric matrix, a fitted map or a
         k-means clustering",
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

#' @rdname som_init_pca
#' @export
som_init_layout <- function(layout, neighbours = 10) {
  if (is.data.frame(layout) && all(vapply(layout, is.numeric, logical(1)))) {
    layout <- as.matrix(layout)
  }
  if (!(is.matrix(layout) && is.numeric(layout))) {
    cli::cli_abort(
      c("{.arg layout} must be a numeric matrix or data frame",
        "x" = "{.arg layout} is {.obj_type_friendly {layout}}."
      )
    )
  }
  check_dimension(layout, 2, "two columns, the coordinates in the plane",
    rows = FALSE
  )
  if (!all(is.finite(layout))) {
    cli::cli_abort(
      c("{.arg layout} must contain finite coordinates",
        "x" = "{.arg layout} contains {.val {sum(!is.finite(layout))}}
          missing or infinite value{?s}."
      ),
      class = "yasomi_error_missing_data"
    )
  }
  check_count(neighbours)
  structure(
    list(layout = unname(layout), neighbours = as.integer(neighbours)),
    class = c("som_init_layout", "som_init")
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
  } else if (inherits(init, c("som_fit", "kmeans_fit")) || is.matrix(init)) {
    som_init_given(init)
  } else {
    cli::cli_abort(
      c("{.arg {arg}} must be an initialisation of the prototypes",
        "x" = "{.arg {arg}} is {.obj_type_friendly {init}}.",
        "i" = "Use {.fn som_init_pca}, {.fn som_init_random},
          {.fn som_init_layout} or {.fn som_init_given}, or give a matrix
          of prototypes."
      ),
      call = call
    )
  }
}

#' @rdname som_init_pca
#' @param init an initialisation, given by `som_init_pca()`,
#'   `som_init_random()`, `som_init_given()` or `som_init_layout()`.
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
    init_pca(data, grid, weights,
      axes = pca_axes(init, data, grid),
      call = call
    )
  } else if (inherits(init, "som_init_random")) {
    list(prototypes = init_random(
      data, grid, random_method(init), weights, init$candidates %||% 1L,
      init$cap %||% 0
    ))
  } else if (inherits(init, "som_init_layout")) {
    list(prototypes = layout_prototypes(init, data, grid, weights, call))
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
    switch(init$method %||% "auto",
      auto = "principal component analysis",
      exact = "exact principal component analysis",
      randomised = "randomised principal component analysis"
    )
  } else if (inherits(init, "som_init_random")) {
    candidates <- init$candidates %||% 1L
    cap <- init$cap %||% 0
    paste0(
      "random (", init$method,
      if (candidates > 1L) paste0(", ", candidates, " candidates"),
      if (cap > 0) paste0(", capped at ", format(100 * cap), "%"),
      ")"
    )
  } else if (inherits(init, "som_init_layout")) {
    paste0(
      "layout of the observations in the plane (", init$neighbours,
      " neighbour", if (init$neighbours > 1) "s", ")"
    )
  } else {
    "given prototypes"
  }
}

#' Initial prototypes from a layout of the observations in the plane
#'
#' See `som_init_layout()`.
#'
#' @param init an object of class `"som_init_layout"`.
#' @param data the data, prepared by `prepare_data()`, with the missing
#'   values of vectors filled by `fill_missing_means()`.
#' @param grid the prior structure.
#' @param weights the weights of the observations, or `NULL`.
#' @param call the environment of the call, for the error messages.
#' @returns The initial prototypes: vectors for vector data, coefficients
#'   over the observations otherwise.
#' @noRd
layout_prototypes <- function(init, data, grid, weights, call) {
  if (is_sphere(grid)) {
    cli::cli_abort(
      c("A layout in the plane cannot start a map on a sphere",
        "i" = "Use {.fn som_init_pca}, or give the initial prototypes."
      ),
      class = "yasomi_error_unsupported", call = call
    )
  }
  n <- data_size(data)
  check_dimension(init$layout, n, "one row per observation of {.arg data}",
    arg = "layout", call = call
  )
  candidates <- if (is.null(weights)) seq_len(n) else which(weights > 0)
  if (init$neighbours > length(candidates)) {
    # nolint next: object_usage_linter. Used in a cli message.
    available <- length(candidates)
    cli::cli_abort(
      c("{.arg neighbours} must be at most the number of observations of
        positive weight",
        "x" = "{.arg neighbours} is {init$neighbours}, but {.arg data} has
          {available} observation{?s} of positive weight."
      ),
      class = "yasomi_error_dimension", call = call
    )
  }
  plane <- layout_plane(init$layout, grid, weights)
  nearest <- nearest_points(
    grid$pts, plane[candidates, , drop = FALSE],
    init$neighbours
  )
  nearest[] <- candidates[nearest]
  units <- rep(seq_len(grid$size), each = init$neighbours)
  members <- as.vector(t(nearest))
  mass <- if (is.null(weights)) rep(1, length(members)) else weights[members]
  totals <- rowsum(mass, units, reorder = FALSE)
  if (data_type(data) == "numerical") {
    prototypes <- rowsum(data[members, , drop = FALSE] * mass, units,
      reorder = FALSE
    ) / as.vector(totals)
    dimnames(prototypes) <- list(NULL, colnames(data))
  } else {
    prototypes <- matrix(0, grid$size, n)
    prototypes[cbind(units, members)] <- mass / totals[units]
  }
  prototypes
}

#' A layout in the plane laid on a grid
#'
#' @param layout a two-column matrix of coordinates.
#' @param grid the prior structure.
#' @param weights the weights of the points, or `NULL`.
#' @returns The coordinates of the points on the principal axes of the
#'   layout, the first one along the longest side of the grid, each
#'   stretched onto the extent of the positions of the units along it.
#' @noRd
layout_plane <- function(layout, grid, weights) {
  pca <- weighted_pca(layout, weights)
  plane <- sweep(layout, 2, pca$center) %*% pca$rotation
  extent <- apply(grid$pts, 2, range)
  if (diff(extent[, 2]) > diff(extent[, 1])) {
    plane <- plane[, 2:1, drop = FALSE]
  }
  for (j in 1:2) {
    span <- range(plane[, j])
    plane[, j] <- if (span[2] > span[1]) {
      extent[1, j] + diff(extent[, j]) * (plane[, j] - span[1]) / diff(span)
    } else {
      mean(extent[, j])
    }
  }
  plane
}

#' Nearest points in the plane
#'
#' @param targets a two-column matrix of positions.
#' @param points a two-column matrix of points.
#' @param k the number of points to find for each position.
#' @param block the number of positions handled at once.
#' @returns A matrix with one row per position, the indices of its `k`
#'   nearest points, the closest first (ties broken by the order of the
#'   points).
#' @noRd
nearest_points <- function(targets, points, k, block = 256L) {
  m <- nrow(targets)
  result <- matrix(0L, m, k)
  for (start in seq(1L, m, by = block)) {
    rows <- start:min(m, start + block - 1L)
    squared <- outer(targets[rows, 1], points[, 1], "-")^2 +
      outer(targets[rows, 2], points[, 2], "-")^2
    for (i in seq_along(rows)) {
      result[rows[i], ] <- order(squared[i, ])[seq_len(k)]
    }
  }
  result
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
#'   `"prototypes"`, `"random"` or `"cluster"`, or `"plus"` for k-means++
#'   (see `random_method()`).
#' @param candidates the number of candidates of each step of k-means++.
#' @param cap the share of the squared distances capped by k-means++.
#' @param axes `NULL` for the exact principal axes, otherwise the number of
#'   leading axes computed by the randomised method (see
#'   `randomised_eigen()`).
#' @param call the environment of the call, for the error messages of
#'   `init_pca()`.
#' @returns `init_pca()` returns a list with a component `prototypes` (and,
#'   for dissimilarities, a component `D`, see `compute_init()`);
#'   `init_random()` returns the matrix of the prototypes.
#' @noRd
init_pca <- function(data, grid, weights, axes = NULL,
                     call = rlang::caller_env()) {
  UseMethod("init_pca")
}

#' @rdname init_pca
#' @noRd
init_random <- function(data, grid, method, weights, candidates = 1L,
                        cap = 0) {
  UseMethod("init_random")
}

#' Internal name of a random initialisation
#'
#' @param init an object created by `som_init_random()`.
#' @returns The name of its method in the internal functions, those of
#'   yasomi 0.3: `"prototypes"`, `"cluster"` or `"random"`, or `"plus"`
#'   for k-means++.
#' @noRd
random_method <- function(init) {
  switch(init$method,
    observations = "prototypes",
    partition = "cluster",
    uniform = "random",
    "kmeans++" = "plus"
  )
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
#'   and `axes`, the indices of these two principal axes; for a cylinder or
#'   a torus laid in more dimensions, see `wrapped_grid_layout()`.
#' @noRd
pca_grid_layout <- function(sdev, grid) {
  if (is_sphere(grid)) {
    return(sphere_grid_layout(sdev, grid))
  }
  ## a ring needs two principal axes, a cylinder three, a torus four
  needed <- switch(wrap_shape(grid),
    sheet = 0L,
    ring = 2L,
    cylinder = 3L,
    torus = 4L
  )
  padded <- c(sdev, numeric(4))
  if (needed > 0L && padded[needed] > 1e-8 * padded[1]) {
    return(wrapped_grid_layout(sdev, grid))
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

#' Cylinder or flat torus in the principal axes
#'
#' A cylinder or a torus cannot be laid in a plane without tearing it. The
#' units of a torus are laid on a flat torus, the product of two ellipses,
#' in the space of the first four principal axes of the data. Each ellipse
#' spans two standard deviations from the centre along its two axes; the
#' ellipse of the longest side of the grid (the dimension with the most
#' units) is in the plane of the first two axes, the other one in the plane
#' of the next two. The units of a cylinder are laid on an elliptic
#' cylinder, the product of the ellipse of the side that wraps and of the
#' segment of the other side, within two standard deviations from the
#' centre, in the space of the first three principal axes (see
#' `cylinder_grid_layout()`). A ring (a single row that wraps) is laid
#' on the ellipse of the first two axes. `pca_grid_layout()` calls it only
#' for data with enough principal axes of positive variance (four for a
#' torus, three for a cylinder, two for a ring).
#'
#' @inheritParams pca_grid_layout
#' @returns A list with components `coordinates`, a matrix with one row per
#'   unit and one column per principal axis (two for a ring, three for a
#'   cylinder, four for a torus), and `axes`, the indices of these axes.
#' @noRd
wrapped_grid_layout <- function(sdev, grid) {
  sdev <- c(sdev, numeric(4))[1:4]
  hexagonal <- grid$topology == "hexagonal" && grid$ydim > 1
  height <- if (hexagonal) sqrt(3) / 2 else 1
  ## the angles of the units along the rows and the columns of the grid
  along_rows <- 2 * pi * (grid$pts[, 1] - min(grid$pts[, 1])) / grid$xdim
  along_columns <- 2 * pi * (max(grid$pts[, 2]) - grid$pts[, 2]) /
    (grid$ydim * height)
  shape <- wrap_shape(grid)
  if (shape == "ring") {
    coordinates <- 2 * cbind(
      sdev[1] * cos(along_rows), sdev[2] * sin(along_rows)
    )
    return(list(coordinates = unname(coordinates), axes = 1:2))
  }
  if (shape == "cylinder") {
    return(cylinder_grid_layout(sdev, grid, along_rows, along_columns))
  }
  angles <- if (grid$xdim >= grid$ydim) {
    cbind(along_rows, along_columns)
  } else {
    cbind(along_columns, along_rows)
  }
  coordinates <- 2 * cbind(
    sdev[1] * cos(angles[, 1]), sdev[2] * sin(angles[, 1]),
    sdev[3] * cos(angles[, 2]), sdev[4] * sin(angles[, 2])
  )
  list(coordinates = unname(coordinates), axes = 1:4)
}

#' Elliptic cylinder in the principal axes
#'
#' See `wrapped_grid_layout()`. The units are laid at their angle around
#' the cylinder on the ellipse, and at their position along it (from one
#' end of the side that does not wrap to the other, as in the layout of the
#' sheet) on the segment. Data that turn around a circle have two principal
#' axes of about the same standard deviation: the ellipse is in the plane
#' of the first two axes or of the second and third ones, whichever have
#' the closest standard deviations (the smallest ratio), and the segment
#' along the remaining one of the first three axes.
#'
#' @param sdev the standard deviations along the first four principal axes.
#' @param grid a cylinder.
#' @param along_rows,along_columns the angles of the units along the rows
#'   and along the columns of the grid.
#' @returns A list with components `coordinates`, a matrix with one row per
#'   unit and three columns, and `axes`, `1:3`.
#' @noRd
cylinder_grid_layout <- function(sdev, grid, along_rows, along_columns) {
  horizontal <- wrap_directions(grid)[["horizontal"]]
  angle <- if (horizontal) along_rows else along_columns
  ## the position along the cylinder, from -1 to 1 (left to right, bottom
  ## to top, as in the layout of the sheet)
  position <- if (horizontal) grid$pts[, 2] else grid$pts[, 1]
  position <- 2 * (position - mean(range(position))) / diff(range(position))
  first_pair <- sdev[1] / sdev[2] <= sdev[2] / sdev[3]
  coordinates <- if (first_pair) {
    cbind(
      sdev[1] * cos(angle), sdev[2] * sin(angle), sdev[3] * position
    )
  } else {
    cbind(
      sdev[1] * position, sdev[2] * cos(angle), sdev[3] * sin(angle)
    )
  }
  list(coordinates = unname(2 * coordinates), axes = 1:3)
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
init_pca.default <- function(data, grid, weights, axes = NULL,
                             call = rlang::caller_env()) {
  ## we don't scale the data
  data_pca <- weighted_pca(as.matrix(data), weights, axes)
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
#' @param axes `NULL` for all the principal axes, otherwise the number of
#'   leading axes computed by the randomised method (`randomised_eigen()`).
#' @returns A list with components `center`, the weighted mean, `sdev`, the
#'   standard deviations of the principal components (in decreasing
#'   order), and `rotation`, the principal axes (one per column).
#' @noRd
weighted_pca <- function(data, weights, axes = NULL) {
  if (is.null(weights)) {
    weights <- rep(1, nrow(data))
  }
  total <- sum(weights)
  center <- colSums(data * weights) / total
  centred <- sweep(data, 2, center)
  decomposition <- if (is.null(axes)) {
    eigen(crossprod(centred * sqrt(weights)) / total, symmetric = TRUE)
  } else {
    scaled <- centred * sqrt(weights / total)
    randomised_eigen(
      function(v) crossprod(scaled, scaled %*% v), ncol(data), axes
    )
  }
  scores <- centred[weights > 0, , drop = FALSE] %*% decomposition$vectors
  list(
    center = center,
    sdev = sqrt(pmax(decomposition$values, 0)),
    rotation = orient_axes(decomposition$vectors, scores)
  )
}

#' Orient principal axes
#'
#' The sign of an eigenvector is arbitrary: linear algebra libraries can
#' return either (the reference LAPACK, OpenBLAS, Accelerate, MKL), so that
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
#' @param axes `NULL` for all the principal axes, otherwise the number of
#'   leading axes computed by the randomised method (`randomised_eigen()`).
#' @returns A list with components `sdev`, the standard deviations of the
#'   principal components with a positive variance, `axes`, the
#'   coefficients of the corresponding axes over the centred points (one
#'   axis per column), and `smallest`, the smallest eigenvalue of
#'   \eqn{W^{1/2} G W^{1/2}}, with \eqn{W} the diagonal matrix of the
#'   weights (the smallest eigenvalue of `gram` without weights), `NULL`
#'   with the randomised method.
#' @noRd
gram_pca <- function(gram, weights, axes = NULL) {
  if (is.null(weights)) {
    weights <- rep(1, nrow(gram))
  }
  total <- sum(weights)
  root <- sqrt(weights / total)
  scaled <- gram * tcrossprod(root)
  exact <- is.null(axes)
  decomposition <- if (exact) {
    eigen(scaled, symmetric = TRUE)
  } else {
    randomised_eigen(function(v) scaled %*% v, nrow(gram), axes)
  }
  positive <- decomposition$values > 0
  values <- decomposition$values[positive]
  ## the eigenvectors are the scores of the points multiplied by the
  ## square roots of their weights, up to a factor
  vectors <- decomposition$vectors[, positive, drop = FALSE]
  scores <- vectors[root > 0, , drop = FALSE] / root[root > 0]
  oriented <- orient_axes(vectors, scores) * root
  list(
    sdev = sqrt(values),
    axes = sweep(oriented, 2, sqrt(values), "/"),
    smallest = if (exact) total * min(decomposition$values)
  )
}

#' Leading eigenvalues and eigenvectors by randomised subspace iteration
#'
#' The randomised range finder of Halko, Martinsson and Tropp (2011,
#' algorithm 4.4): the matrix multiplies `axes + oversampling` random
#' directions, then `iterations` times the orthonormal basis of the
#' result; the eigenvalues and eigenvectors are those of the matrix
#' restricted to the final subspace (Rayleigh-Ritz). Halko et al. suggest
#' 5 or 10 additional directions and 1 or 2 iterations: on the countries,
#' whose second and third eigenvalues are close, 10 and 4 give the first
#' four axes within 1e-4 radian, 5 and 2 only within 0.04 radian. The
#' eigenvalues of largest absolute value dominate the subspace; those
#' returned are the largest ones, which a matrix that is not positive
#' semi-definite may approximate less well. The directions come from
#' `fixed_normals()`: the result is deterministic.
#'
#' @param multiply a function multiplying the symmetric matrix by a matrix
#'   with `n` rows.
#' @param n the size of the matrix.
#' @param axes the number of eigenvalues needed.
#' @param oversampling the number of additional directions.
#' @param iterations the number of power iterations.
#' @returns A list with components `values`, the `axes` largest
#'   eigenvalues (at most `n`) in decreasing order, and `vectors`, the
#'   corresponding eigenvectors (one per column, orthonormal).
#' @noRd
randomised_eigen <- function(multiply, n, axes, oversampling = 10L,
                             iterations = 4L) {
  size <- min(n, axes + oversampling)
  basis <- multiply(fixed_normals(n, size))
  for (i in seq_len(iterations)) {
    basis <- multiply(qr.Q(qr(basis)))
  }
  basis <- qr.Q(qr(basis))
  restricted <- crossprod(basis, multiply(basis))
  decomposition <- eigen((restricted + t(restricted)) / 2, symmetric = TRUE)
  kept <- seq_len(min(axes, size))
  list(
    values = decomposition$values[kept],
    vectors = basis %*% decomposition$vectors[, kept, drop = FALSE]
  )
}

#' Normal deviates from a fixed seed
#'
#' Draws from the seed 1 of the Mersenne-Twister generator (normal
#' deviates by inversion), then restores the random number generator of
#' the session, its kinds and its state: the draws are always the same,
#' and the random numbers of the session do not change.
#'
#' @param n,k the dimensions of the matrix.
#' @returns A matrix of `n` rows and `k` columns of standard normal
#'   deviates.
#' @noRd
fixed_normals <- function(n, k) {
  env <- globalenv()
  saved <- env[[".Random.seed"]]
  kinds <- RNGkind()
  on.exit({
    RNGkind(kinds[1], kinds[2], kinds[3])
    if (is.null(saved)) {
      rm(".Random.seed", envir = env)
    } else {
      env[[".Random.seed"]] <- saved
    }
  })
  set.seed(1L, kind = "Mersenne-Twister", normal.kind = "Inversion")
  matrix(stats::rnorm(n * k), n, k)
}

#' Principal axes computed by the randomised method
#'
#' @param init an object created by `som_init_pca()`; one created before
#'   its argument `method` uses `"auto"`.
#' @param data the data, prepared by `prepare_data()`.
#' @param grid the prior structure.
#' @returns `NULL` for the exact principal axes, otherwise the number of
#'   axes to compute by the randomised method: always with `"randomised"`,
#'   and with `"auto"` when the matrix to diagonalise has more than 2000
#'   rows (the variables of vector data, the observations otherwise).
#' @noRd
pca_axes <- function(init, data, grid) {
  method <- init$method %||% "auto"
  size <- if (data_type(data) == "numerical") ncol(data) else data_size(data)
  if (method == "randomised" || (method == "auto" && size > 2000L)) {
    layout_axes(grid)
  }
}

#' Number of principal axes a grid needs
#'
#' @param grid a `"som_grid"` object.
#' @returns The number of principal axes of the layout of the grid by the
#'   PCA initialisation: two for a sheet or a ring, three for a cylinder
#'   or a sphere, four for a torus (see `pca_grid_layout()`).
#' @noRd
layout_axes <- function(grid) {
  if (is_sphere(grid)) {
    return(3L)
  }
  switch(wrap_shape(grid),
    sheet = 2L,
    ring = 2L,
    cylinder = 3L,
    torus = 4L
  )
}

#' @rdname init_pca.default
#' @noRd
#' @export
init_random.default <- function(data, grid, method, weights,
                                candidates = 1L, cap = 0) {
  prototypes_random(data, grid$size, method, weights, candidates, cap)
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
init_pca.dist <- function(data, grid, weights, axes = NULL,
                          call = rlang::caller_env()) {
  D <- as.matrix(data^2, diag = 0)
  centring <- if (is.null(weights)) rep(1, nrow(D)) else weights
  ## classical MDS: the Gram matrix of the centred observations
  data_pca <- gram_pca(
    -0.5 * weighted_double_centering(D, centring), weights, axes
  )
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
init_random.dist <- function(data, grid, method, weights,
                             candidates = 1L, cap = 0) {
  convex_prototypes_random(data, grid$size, method, weights, candidates, cap)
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
init_pca.kernel_matrix <- function(data, grid, weights, axes = NULL,
                                   call = rlang::caller_env()) {
  centring <- if (is.null(weights)) rep(1, nrow(data)) else weights
  data_pca <- gram_pca(
    weighted_double_centering(data, centring), weights, axes
  )
  negative <- !is.null(data_pca$smallest) &&
    data_pca$smallest < -sqrt(.Machine$double.eps)
  if (negative) {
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
init_random.kernel_matrix <- function(data, grid, method, weights,
                                      candidates = 1L, cap = 0) {
  convex_prototypes_random(data, grid$size, method, weights, candidates, cap)
}

#' Random initial prototypes for vector data
#'
#' Implements the random initialisations (see `som_init_random()`) for vector
#' data, also used by the k-means.
#'
#' @param data a matrix or data frame of observations.
#' @param nb the number of prototypes.
#' @param method the initialisation method, `"prototypes"`, `"random"`,
#'   `"cluster"` or `"plus"` (see `random_method()`).
#' @param weights optional weights of the observations.
#' @param candidates the number of candidates of each step of k-means++
#'   (see `plus_plus_seeds()`).
#' @param cap the share of the squared distances capped by k-means++.
#' @returns A matrix of `nb` prototypes, one per row.
#' @noRd
prototypes_random <- function(data, nb,
                              method = c(
                                "prototypes", "random", "cluster", "plus"
                              ),
                              weights = NULL, candidates = 1L, cap = 0) {
  method <- match.arg(method)
  data <- as.matrix(data)
  nb_data <- nrow(data)
  drawn <- method == "prototypes" || (method == "cluster" && nb >= nb_data)
  if (method == "plus") {
    seeds <- plus_plus_seeds(
      function(j) cross_distances(data, data[j, , drop = FALSE])[, 1L]^2,
      nb_data, nb, weights, candidates, cap
    )
    data[seeds, , drop = FALSE]
  } else if (drawn) {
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
                                       "prototypes", "random", "cluster",
                                       "plus"
                                     ),
                                     weights = NULL, candidates = 1L,
                                     cap = 0) {
  method <- match.arg(method)
  nb_data <- data_size(data)
  drawn <- method == "prototypes" || (method == "cluster" && nb >= nb_data)
  if (method == "plus") {
    seeds <- plus_plus_seeds(
      observation_squared_distances(data), nb_data, nb, weights, candidates,
      cap
    )
    protos <- matrix(0, ncol = nb_data, nrow = nb)
    protos[cbind(seq_len(nb), seeds)] <- 1
  } else if (drawn) {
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

#' Seeds of k-means++
#'
#' Draws `nb` observations by the seeding of k-means++ (Arthur and
#' Vassilvitskii, 2007). The first one is drawn with a probability
#' proportional to its weight, and each next one with a probability
#' proportional to its weight times its squared distance to the closest
#' seed already drawn. With several `candidates`, each step draws that many
#' observations (with replacement) and keeps the one that lowers most the
#' weighted sum of the squared distances to the closest seeds, the first
#' one drawn on ties. When every observation of positive weight is a seed
#' already, the next seeds are drawn with probabilities proportional to the
#' weights.
#'
#' With `cap`, the squared distances to the closest seeds are capped at
#' their weighted quantile of order `1 - cap`, in the probabilities and in
#' the sums compared by the candidates: the outliers, far from every seed,
#' are drawn no more often than the other observations far from the seeds
#' (a form of the thresholded seeding of Bhaskara, Vadgama and Xu, 2019,
#' whose threshold needs the number of outliers and the optimal error).
#'
#' @param distances a function of the index `j` of an observation,
#'   returning the squared distances of all the observations to it.
#' @param size the number of observations.
#' @param nb the number of seeds.
#' @param weights the weights of the observations, or `NULL`.
#' @param candidates the number of candidates drawn at each step.
#' @param cap the share of the largest squared distances that are capped.
#' @returns The indices of the seeds, an integer vector of length `nb`.
#' @noRd
plus_plus_seeds <- function(distances, size, nb, weights, candidates = 1L,
                            cap = 0) {
  weights <- weights %||% rep(1, size)
  seeds <- integer(nb)
  seeds[1L] <- sample.int(size, 1L, prob = weights)
  closest <- distances(seeds[1L])
  for (s in seq_len(nb)[-1L]) {
    limit <- if (cap > 0) weighted_quantile(closest, weights, 1 - cap) else Inf
    probabilities <- weights * pmin(closest, limit)
    if (!any(probabilities > 0)) {
      probabilities <- weights
    }
    drawn <- sample.int(size, candidates, replace = TRUE, prob = probabilities)
    best <- Inf
    for (j in drawn) {
      updated <- pmin(closest, distances(j))
      potential <- sum(weights * pmin(updated, limit))
      if (potential < best) {
        best <- potential
        seeds[s] <- j
        nearest <- updated
      }
    }
    closest <- nearest
  }
  seeds
}

#' Weighted quantile
#'
#' @param x a numeric vector.
#' @param weights the weights of its values, non negative.
#' @param order the order of the quantile, between 0 and 1.
#' @returns The smallest value of positive weight at which the cumulative
#'   weight of the sorted values reaches `order` times the total weight.
#' @noRd
weighted_quantile <- function(x, weights, order) {
  positive <- which(weights > 0)
  sorted <- positive[order(x[positive])]
  cumulated <- cumsum(weights[sorted])
  reached <- cumulated >= order * cumulated[length(sorted)] * (1 - 1e-12)
  x[sorted][which(reached)[1L]]
}

#' Squared distances to an observation of dissimilarity or kernel data
#'
#' @param data a `"dist"` object or a kernel matrix.
#' @returns A function of the index `j` of an observation, returning the
#'   squared dissimilarities of all the observations to it, or their squared
#'   distances in the feature space of the kernel (\eqn{K_{ii} - 2 K_{ij} +
#'   K_{jj}}, negative values, which a kernel that is not positive
#'   semi-definite can give, replaced by zero).
#' @noRd
observation_squared_distances <- function(data) {
  if (inherits(data, "dist")) {
    squared <- as.matrix(data)^2
    function(j) unname(squared[, j])
  } else {
    gram <- unclass(data)
    norms <- diag(gram)
    function(j) unname(pmax(norms - 2 * gram[, j] + norms[j], 0))
  }
}
