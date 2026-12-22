#' Approximate dissimilarities or a kernel from landmarks (Nyström)
#'
#' `nystrom_data()` approximates dissimilarity or kernel data from a subset
#' of the observations, the landmarks, by the Nyström method (Williams and
#' Seeger, 2001): each observation is given coordinates computed from its
#' dissimilarities (or kernel values) to the landmarks only. [fit()] fits
#' a map of vector data to these coordinates, at the cost of the standard
#' self-organising map, linear in the number of observations, where the
#' relational and kernel maps cost the square of this number at each
#' iteration (Rossi, 2014).
#'
#' For dissimilarities, the coordinates are those of landmark
#' multidimensional scaling (de Silva and Tenenbaum, 2004), the Nyström
#' approximation of classical multidimensional scaling (Platt, 2005). With
#' \eqn{\Delta}{Delta} the matrix of the squared dissimilarities between the
#' landmarks, \eqn{\mu}{mu} the vector of its column means and \eqn{U
#' \Lambda U^T}{U Lambda U'} the eigendecomposition of \eqn{-\frac{1}{2} J
#' \Delta J}{-1/2 J Delta J} (\eqn{J} the centring matrix), an observation
#' whose squared dissimilarities to the landmarks are \eqn{\delta}{delta}
#' has the coordinates \eqn{-\frac{1}{2} |\Lambda|^{-1/2} U^T (\delta -
#' \mu)}{-1/2 |Lambda|^(-1/2) U' (delta - mu)}. The landmarks get the
#' coordinates of their classical multidimensional scaling, and Euclidean
#' distances between observations that span the same space as the
#' landmarks are recovered exactly.
#'
#' For a kernel, the coordinates are
#' \eqn{|\Lambda|^{-1/2} U^T k}{|Lambda|^(-1/2) U' k}, with
#' \eqn{U \Lambda U^T}{U Lambda U'} the eigendecomposition of the kernel
#' matrix of the landmarks and \eqn{k} the values of the kernel between
#' the observation and the landmarks: the inner products of the coordinates
#' approximate the kernel by
#' \eqn{K_{nm} K_{mm}^{-1} K_{mn}}{K[n, m] K[m, m]^-1 K[m, n]}.
#'
#' The coordinates are given along the eigenvectors, in decreasing order of
#' their eigenvalues (their absolute values with `spectrum = "flip"`): they
#' are approximate principal coordinates. Dissimilarities that are not
#' Euclidean, or a kernel that is not positive semi-definite, give negative
#' eigenvalues: `spectrum = "clip"` drops their eigenvectors, and
#' `spectrum = "flip"` keeps them with the absolute values of their
#' eigenvalues (see [as_kernel_matrix()]). Eigenvalues smaller than
#' `tolerance` times the largest one, in absolute value, are dropped as
#' well, and `rank` keeps only the leading coordinates. The coordinates of
#' an observation that is not a landmark are its projections on the
#' eigenvectors divided by the square roots of the eigenvalues: small
#' eigenvalues amplify the part of its dissimilarities that the landmarks
#' do not explain, above all the part that is not Euclidean, and fold the
#' map. The default `tolerance` bounds this amplification at about 30
#' times (the square root of 1000) that of the first coordinate. A smaller
#' `tolerance` keeps more coordinates, for instance to recover the
#' relational map exactly with all the observations as landmarks.
#'
#' The landmarks are drawn by the seeding of k-means++ (Arthur and
#' Vassilvitskii, 2007; Oglic and Gärtner, 2017): each one with a
#' probability proportional to its squared dissimilarity (or its squared
#' distance in the feature space of the kernel) to the closest landmark
#' already drawn, so that they spread over the data. They can also be
#' drawn uniformly (`method = "random"`), or given by their indices. Set the
#' seed of the random number generator of R with [set.seed()] to reproduce
#' the landmarks.
#'
#' For large data, the full matrix of the dissimilarities (or of the
#' kernel) is not needed: `data` can be the matrix of the dissimilarities
#' (or kernel values) between the landmarks, in rows, and all the
#' observations, in columns, `landmarks` giving then the indices of the
#' landmarks among the observations, so that `data[, landmarks]` is the
#' square matrix of the landmarks. The landmarks must then be chosen
#' beforehand, for instance at random.
#'
#' A map fitted to the result has class `"som_nystrom"`, before those of a
#' map of vector data, whose variables are the coordinates. [predict()] and
#' the quality measures take as new data the dissimilarities (or the
#' kernel values) between the landmarks, in rows, and the new observations,
#' in columns, as for a relational map. The quality measures, the
#' distances between the prototypes and the displays are computed from the
#' approximated dissimilarities.
#'
#' @param data the data: a `"dist"` object, a kernel matrix (see
#'   [as_kernel_matrix()]), or a numeric matrix of the dissimilarities or
#'   of the kernel values between the landmarks (in rows) and all the
#'   observations (in columns), see Details.
#' @param landmarks the number of landmarks, or their indices among the
#'   observations. Indices are needed when `data` is a matrix of the
#'   landmarks. The number is at most the number of observations: all the
#'   observations as landmarks give the classical multidimensional scaling
#'   of the dissimilarities, or the kernel principal coordinates.
#' @param method how the landmarks are drawn: `"kmeans++"` (default) or
#'   `"random"` (uniformly, without replacement); ignored when the
#'   indices of the landmarks are given.
#' @param type the type of a matrix of the landmarks, `"dissimilarities"`
#'   or `"kernel"`; ignored for a `"dist"` object (dissimilarities) and a
#'   kernel matrix.
#' @param spectrum the handling of the negative eigenvalues, `"clip"`
#'   (default) or `"flip"` (see Details).
#' @param rank the number of coordinates kept, the leading ones; all the
#'   coordinates of positive eigenvalues (non-zero with `spectrum =
#'   "flip"`) above `tolerance` by default.
#' @param tolerance the smallest eigenvalue kept, relative to the largest
#'   one in absolute value (see Details): a number smaller than 1, 0.001 by
#'   default. Eigenvalues below \eqn{10^{-10}}{1e-10} times the largest
#'   one are always dropped.
#' @returns An object of class `"nystrom_data"`, a list with components
#'
#'   - `coordinates`: a matrix with one row per observation and one column
#'     per coordinate, named `axis_1`, `axis_2`, ...;
#'   - `landmarks`: the indices of the landmarks among the observations
#'     (k-means++ draws fewer landmarks than asked when the data have fewer
#'     distinct observations);
#'   - `eigenvalues`: all the eigenvalues of the matrix of the landmarks
#'     (see Details), in decreasing order, which show how much of the
#'     spectrum the coordinates keep or drop;
#'   - `type`, `spectrum`, `tolerance`: the arguments;
#'   - `projection`, `centre`: what computes the coordinates of new
#'     observations (internal).
#' @references Arthur, D. and Vassilvitskii, S. (2007) k-means++: the
#'   advantages of careful seeding, *Proceedings of the Eighteenth Annual
#'   ACM-SIAM Symposium on Discrete Algorithms (SODA '07)*, 1027–1035.
#'
#'   de Silva, V. and Tenenbaum, J. B. (2004) *Sparse multidimensional
#'   scaling using landmark points*, technical report, Stanford University.
#'
#'   Oglic, D. and Gärtner, T. (2017) Nyström method with kernel k-means++
#'   samples as landmarks, *Proceedings of the 34th International
#'   Conference on Machine Learning*, PMLR 70, 2652–2660.
#'
#'   Platt, J. C. (2005) FastMap, MetricMap, and Landmark MDS are all
#'   Nyström algorithms, *Proceedings of the Tenth International Workshop
#'   on Artificial Intelligence and Statistics*, PMLR R5, 261–268.
#'
#'   Rossi, F. (2014) How many dissimilarity/kernel self organizing map
#'   variants do we need?, in: T. Villmann, F.-M. Schleif, M. Kaden and M.
#'   Lange (eds.), *Advances in Self-Organizing Maps and Learning Vector
#'   Quantization (WSOM 2014)*, vol. 295 of Advances in Intelligent Systems
#'   and Computing, Springer, pp. 3–23.
#'
#'   Williams, C. K. I. and Seeger, M. (2001) Using the Nyström method to
#'   speed up kernel machines, *Advances in Neural Information Processing
#'   Systems 13*, 682–688.
#' @family SOM fitting
#' @examples
#' X <- scale(iris[1:4])
#' # 30 landmarks drawn by k-means++
#' set.seed(1)
#' approximation <- nystrom_data(dist(X), landmarks = 30)
#' approximation
#' map <- fit(som_model(som_grid(5, 4)), approximation)
#' map
#'
#' # the dissimilarities of new observations to the landmarks
#' cross <- as.matrix(dist(X))[approximation$landmarks, 1:5]
#' predict(map, cross)
#'
#' # only the dissimilarities to the landmarks are needed
#' landmarks <- sample(nrow(X), 30)
#' to_landmarks <- as.matrix(dist(X))[landmarks, ]
#' fit(som_model(som_grid(5, 4)), nystrom_data(to_landmarks, landmarks,
#'   type = "dissimilarities"
#' ))
#' @export
nystrom_data <- function(data, landmarks = 500,
                         method = c("kmeans++", "random"), type = NULL,
                         spectrum = c("clip", "flip"), rank = NULL,
                         tolerance = 0.001) {
  method <- rlang::arg_match(method)
  spectrum <- rlang::arg_match(spectrum)
  call <- rlang::current_env()
  source <- nystrom_source(data, landmarks, type, call)
  if (!is.null(rank)) {
    check_count(rank)
  }
  check_number(tolerance)
  if (tolerance >= 1) {
    cli::cli_abort(
      c("{.arg tolerance} must be smaller than 1",
        "x" = "{.arg tolerance} is {.val {tolerance}}: no eigenvalue would
               be kept."
      ),
      call = call
    )
  }
  chosen <- if (source$given) {
    source$landmarks
  } else {
    draw_landmarks(source, landmarks, method)
  }
  cross <- source$columns(chosen)
  embedding <- nystrom_embedding(
    cross[chosen, , drop = FALSE], source$type, spectrum, rank, tolerance,
    call
  )
  coordinates <- nystrom_coordinates(embedding, cross)
  ## the signs of the eigenvectors depend on the linear algebra library
  signs <- orient_axes(matrix(1, 1L, ncol(coordinates)), coordinates)[1L, ]
  embedding$projection <- sweep(embedding$projection, 2, signs, "*")
  coordinates <- sweep(coordinates, 2, signs, "*")
  colnames(coordinates) <- paste0("axis_", seq_len(ncol(coordinates)))
  rownames(coordinates) <- source$names
  structure(
    list(
      coordinates = coordinates, landmarks = chosen,
      eigenvalues = embedding$eigenvalues, type = source$type,
      spectrum = spectrum, tolerance = tolerance,
      projection = embedding$projection, centre = embedding$centre
    ),
    class = "nystrom_data"
  )
}

#' The source of the dissimilarities or of the kernel of `nystrom_data()`
#'
#' @param data,landmarks,type the arguments of `nystrom_data()`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with components `type` (`"dissimilarities"` or
#'   `"kernel"`), `n` (the number of observations), `names` (their names, or
#'   `NULL`), `given` (whether the landmarks are given by their indices),
#'   `landmarks` (their indices when given) and `columns`, a function of
#'   the indices of landmarks returning the matrix of the dissimilarities
#'   or kernel values between all the observations (in rows) and these
#'   landmarks (in columns).
#' @noRd
nystrom_source <- function(data, landmarks, type, call) {
  if (inherits(data, "dist")) {
    n <- attr(data, "Size")
    values <- unclass(data)
    missing <- anyNA(values)
    source <- list(
      type = "dissimilarities", n = n, names = attr(data, "Labels"),
      columns = function(j) dist_columns(values, n, j)
    )
  } else if (inherits(data, "kernel_matrix")) {
    gram <- unclass(data)
    missing <- anyNA(gram)
    source <- list(
      type = "kernel", n = nrow(gram), names = rownames(gram),
      norms = diag(gram), columns = function(j) gram[, j, drop = FALSE]
    )
  } else if (is.matrix(data) && is.numeric(data)) {
    if (is.null(type)) {
      cli::cli_abort(
        c("{.arg type} is needed when {.arg data} is a matrix of the
          landmarks",
          "i" = "Use {.code type = \"dissimilarities\"} or {.code type =
            \"kernel\"}."
        ),
        call = call
      )
    }
    type <- rlang::arg_match(type, c("dissimilarities", "kernel"),
      error_call = call
    )
    if (length(landmarks) != nrow(data) || length(landmarks) < 2L) {
      cli::cli_abort(
        c("{.arg landmarks} must give the indices of the landmarks, the rows
          of {.arg data}",
          "x" = "{.arg data} has {nrow(data)} row{?s}, {.arg landmarks} has
            length {length(landmarks)}."
        ),
        class = "yasomi_error_dimension",
        call = call
      )
    }
    lookup <- t(unname(data))
    missing <- anyNA(data)
    source <- list(
      type = type, n = ncol(data), names = colnames(data),
      columns = function(j) {
        lookup[, match(j, landmarks), drop = FALSE]
      }
    )
  } else {
    cli::cli_abort(
      c("{.arg data} must be a {.cls dist} object, a kernel matrix or a
        numeric matrix",
        "x" = "{.arg data} is {.obj_type_friendly {data}}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  source$given <- length(landmarks) > 1L
  if (source$given) {
    source$landmarks <- check_landmark_indices(landmarks, source$n, call)
  } else {
    check_count(landmarks, call = call)
    if (landmarks < 2L || landmarks > source$n) {
      cli::cli_abort(
        c("{.arg landmarks} must be between 2 and the number of
          observations",
          "x" = "{.arg landmarks} is {landmarks}, for {source$n}
            observation{?s}."
        ),
        call = call
      )
    }
  }
  if (missing) {
    cli::cli_abort("{.arg data} must not contain missing values", call = call)
  }
  source
}

#' Check the indices of the landmarks
#'
#' @param landmarks the indices.
#' @param n the number of observations.
#' @param call the environment of the call, for the error messages.
#' @returns The indices, as integers.
#' @noRd
check_landmark_indices <- function(landmarks, n, call) {
  valid <- is.numeric(landmarks) && !anyNA(landmarks) &&
    all(landmarks == round(landmarks)) && all(landmarks >= 1) &&
    all(landmarks <= n) && !anyDuplicated(landmarks)
  if (!valid) {
    cli::cli_abort(
      c("{.arg landmarks} must be distinct indices of observations",
        "i" = "They must be between 1 and {n}."
      ),
      call = call
    )
  }
  as.integer(landmarks)
}

#' Columns of a dissimilarity matrix stored as a `"dist"` object
#'
#' Extracts the columns without building the full matrix.
#'
#' @param values the lower triangle of the matrix, `unclass()` of a
#'   `"dist"` object.
#' @param n the number of observations.
#' @param columns the indices of the columns.
#' @returns A matrix with `n` rows and one column per index.
#' @noRd
dist_columns <- function(values, n, columns) {
  rows <- seq_len(n)
  vapply(columns, function(j) {
    first <- pmin(rows, j)
    second <- pmax(rows, j)
    index <- n * (first - 1) - first * (first - 1) / 2 + second - first
    index[j] <- 1
    column <- values[index]
    column[j] <- 0
    column
  }, numeric(n))
}

#' Draw the landmarks of `nystrom_data()`
#'
#' @param source the source of the data (see `nystrom_source()`).
#' @param landmarks the number of landmarks.
#' @param method `"kmeans++"` or `"random"`.
#' @returns The indices of the landmarks: all the observations when
#'   `landmarks` is their number; with k-means++, fewer than `landmarks`
#'   when the data have fewer distinct observations.
#' @noRd
draw_landmarks <- function(source, landmarks, method) {
  if (landmarks == source$n) {
    return(seq_len(source$n))
  }
  if (method == "random") {
    return(sample.int(source$n, landmarks))
  }
  squared <- if (source$type == "dissimilarities") {
    function(j) source$columns(j)[, 1L]^2
  } else {
    function(j) {
      pmax(source$norms - 2 * source$columns(j)[, 1L] + source$norms[j], 0)
    }
  }
  unique(plus_plus_seeds(squared, source$n, landmarks, NULL))
}

#' The Nyström embedding of the landmarks
#'
#' @param square the matrix of the dissimilarities or of the kernel values
#'   between the landmarks.
#' @param type `"dissimilarities"` or `"kernel"`.
#' @param spectrum `"clip"` or `"flip"`.
#' @param rank the number of coordinates kept, or `NULL`.
#' @param tolerance the smallest eigenvalue kept, relative to the largest
#'   one in absolute value (at least `1e-10`).
#' @param call the environment of the call, for the error messages.
#' @returns A list with components `projection` (one row per landmark and
#'   one column per coordinate), `centre` (the column means of the squared
#'   dissimilarities between the landmarks, `NULL` for a kernel), `type`
#'   and `eigenvalues` (all of them, in decreasing order).
#' @noRd
nystrom_embedding <- function(square, type, spectrum, rank, tolerance,
                              call) {
  square <- unname(square)
  if (!isSymmetric(square, tol = 1e-8 * max(abs(square)))) {
    cli::cli_abort(
      "The matrix of the landmarks must be symmetric",
      call = call
    )
  }
  if (type == "dissimilarities") {
    squared <- square^2
    centre <- colMeans(squared)
    gram <- -0.5 * double_centering(squared)
  } else {
    centre <- NULL
    gram <- square
  }
  decomposition <- eigen(gram, symmetric = TRUE)
  values <- decomposition$values
  size <- if (spectrum == "clip") values else abs(values)
  kept <- which(size > max(tolerance, 1e-10) * max(abs(values)))
  kept <- kept[order(size[kept], decreasing = TRUE)]
  if (length(kept) == 0L) {
    cli::cli_abort(
      c("The matrix of the landmarks has no positive eigenvalue",
        "i" = "Use {.code spectrum = \"flip\"} to keep the negative ones."
      ),
      call = call
    )
  }
  if (!is.null(rank)) {
    kept <- kept[seq_len(min(rank, length(kept)))]
  }
  list(
    projection = sweep(
      decomposition$vectors[, kept, drop = FALSE], 2, sqrt(size[kept]), "/"
    ),
    centre = centre, type = type, eigenvalues = values
  )
}

#' Coordinates of observations in a Nyström embedding
#'
#' @param embedding the embedding (see `nystrom_embedding()`), or the
#'   `nystrom` component of a fitted map.
#' @param cross the matrix of the dissimilarities or of the kernel values
#'   between the observations (in rows) and the landmarks (in columns).
#' @returns The matrix of the coordinates, one row per observation.
#' @noRd
nystrom_coordinates <- function(embedding, cross) {
  cross <- unname(cross)
  if (embedding$type == "dissimilarities") {
    -0.5 * sweep(cross^2, 2, embedding$centre) %*% embedding$projection
  } else {
    cross %*% embedding$projection
  }
}

#' @export
format.nystrom_data <- function(x, ...) {
  # nolint start: object_usage_linter. Used in a cli message.
  n <- nrow(x$coordinates)
  m <- length(x$landmarks)
  r <- ncol(x$coordinates)
  values <- x$eigenvalues
  largest <- max(abs(values))
  ## the negative eigenvalues are all dropped, or flipped above the tolerance
  floor <- if (x$spectrum == "clip") 1e-10 else max(x$tolerance, 1e-10)
  negative <- sum(values < -floor * largest)
  size <- if (x$spectrum == "clip") values else abs(values)
  small <- sum(size > 1e-10 * largest & size <= x$tolerance * largest)
  what <- if (x$type == "kernel") "a kernel" else "dissimilarities"
  tolerance <- format(x$tolerance)
  # nolint end
  cli::cli_format_method({
    cli::cli_h2("Nystr\u00f6m approximation of {what}")
    cli::cli_ul()
    cli::cli_li("{.val {n}} observation{?s}, {.val {m}} landmark{?s}.")
    cli::cli_li("{.val {r}} coordinate{?s}.")
    if (negative > 0) {
      cli::cli_li("{.val {negative}} negative eigenvalue{?s},
        {if (x$spectrum == 'clip') 'dropped' else 'flipped'}.")
    }
    if (small > 0) {
      cli::cli_li("{.val {small}} small eigenvalue{?s}, below {tolerance}
        times the largest one, dropped.")
    }
    cli::cli_end()
  })
}

#' @export
print.nystrom_data <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Fit a self-organising map to a Nyström approximation
#'
#' The map of vector data fitted to the coordinates, with class
#' `"som_nystrom"` and a component `nystrom` that computes the coordinates
#' of new observations.
#'
#' @inheritParams fit_som
#' @returns A fitted map.
#' @noRd
#' @export
fit_som.nystrom_data <- function(data, model, weights, keep_data,
                                 keep_history, verbose, call) {
  if (inherits(model$algorithm, "som_median")) {
    abort_median(data, call)
  }
  if (is_adaptive(model$algorithm$adaptive)) {
    cli::cli_abort(
      c("The adaptive weights are not implemented for a Nystr\u00f6m
        approximation",
        "i" = "Its coordinates are principal coordinates, not variables."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  map <- fit_som.default(data$coordinates, model, weights, keep_data,
    keep_history, verbose,
    call = call
  )
  map$nystrom <- data[
    c("landmarks", "type", "spectrum", "projection", "centre")
  ]
  class(map) <- c("som_nystrom", class(map))
  map
}

#' Coordinates of new observations of a Nyström map
#'
#' @param nystrom the `nystrom` component of a fitted map.
#' @param new_data the dissimilarities or the kernel values between the
#'   landmarks (in rows) and the new observations (in columns).
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns The matrix of the coordinates of the new observations, one row
#'   per observation.
#' @noRd
nystrom_new_data <- function(nystrom, new_data, arg, call) {
  if (is.data.frame(new_data)) {
    new_data <- as.matrix(new_data)
  }
  m <- length(nystrom$landmarks)
  valid <- is.numeric(new_data) && is.matrix(new_data) &&
    !inherits(new_data, "dist")
  if (!valid || nrow(new_data) != m) {
    cli::cli_abort(
      c("{.arg {arg}} must be a numeric matrix with one row per landmark",
        "i" = "The map has {m} landmarks: give the {nystrom$type} between
          them (in rows) and the new observations (in columns)."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  if (anyNA(new_data)) {
    cli::cli_abort("{.arg {arg}} must not contain missing values", call = call)
  }
  coordinates <- nystrom_coordinates(nystrom, t(new_data))
  colnames(coordinates) <- paste0("axis_", seq_len(ncol(coordinates)))
  rownames(coordinates) <- colnames(new_data)
  coordinates
}
