#' Responsibilities and posterior means of a GTM
#'
#' `responsibilities()` gives the posterior probabilities of the units of a
#' fitted generative topographic mapping given each observation, their
#' *responsibilities* for it; `posterior_means()` the means of the latent
#' points under these probabilities, the positions of the observations on
#' the map, which spread them continuously where the best matching units
#' put them on the units.
#'
#' The posterior means are given in the coordinates of the displays of the
#' map ([autoplot()][autoplot.gtm_fit()], [grid_cells()]). Along a
#' direction that wraps (a cylinder, a torus, a ring), they are circular
#' means, within the period drawn; on a sphere, the normalised mean of the
#' points of the sphere, drawn with the projection of the map (the latent
#' point of the largest responsibility when the mean is the centre of the
#' sphere). The responsibilities of the observations far from the map are
#' concentrated on a few units: their posterior means are then close to
#' these units.
#'
#' The super-clusters of a GTM (see [super_cluster()]) group its units: the
#' probability of a super-cluster given an observation is the sum of the
#' responsibilities of its units, which `responsibilities()` gives for the
#' super-clusters of a GTM. The super-cluster of an observation is its
#' most probable one (see [predict()][predict.som_super_cluster()]).
#'
#' @param object a fitted GTM, an object of class `"gtm_fit"` (see
#'   [fit.gtm_model()]); for `responsibilities()`, also the super-clusters
#'   of a GTM, an object of class `"som_super_cluster"` with a cut.
#' @param new_data optional new observations, represented as for
#'   [predict()][predict.som_numeric()]: for a GTM of vector data, a numeric
#'   matrix or data frame with the variables of the data (the original
#'   variables for principal coordinates, see [reduced_data()]), for a GTM of
#'   dissimilarities, their dissimilarities with the observations used to
#'   fit the map (in rows), for a GTM of a kernel, its values; by default,
#'   the observations used to fit the map, which must have been kept
#'   (`keep_data = TRUE`) for vector data and kernels.
#' @param ... for a GTM of a kernel with `new_data`, `new_data_norms`: the
#'   squared norms of the new observations in the feature space of the
#'   kernel (see [predict()][predict.som_numeric()]).
#' @returns `responsibilities()` returns a matrix with one row per
#'   observation and one column per unit (per super-cluster for the
#'   super-clusters of a GTM), whose rows sum to one.
#'   `posterior_means()` returns a data frame with one row per observation
#'   and columns `x` and `y`.
#' @references Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998)
#'   GTM: the generative topographic mapping, *Neural Computation*, 10(1),
#'   215--234.
#' @family GTM
#' @examples
#' X <- scale(iris[1:4])
#' gtm <- fit(gtm_model(som_grid(20, 20, topology = "hexagonal")), X)
#' r <- responsibilities(gtm)
#' # the responsibilities of the units for the first observation
#' round(sort(r[1, ], decreasing = TRUE)[1:5], 3)
#' means <- posterior_means(gtm)
#' head(means)
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' # the posterior means, over the magnification factors
#' autoplot(gtm, colour = iris$Species)
#' # the responsibilities for the first observation
#' autoplot(gtm, type = "responsibilities", observation = 1)
#' @examples
#' # the probabilities of three super-clusters
#' clusters <- super_cluster(gtm, k = 3)
#' round(responsibilities(clusters)[c(1, 51, 101), ], 3)
#' @export
responsibilities <- function(object, new_data = NULL, ...) {
  call <- rlang::current_env()
  if (inherits(object, "som_super_cluster")) {
    check_gtm_fit(object$map, call = call)
    check_cut(object, call = call)
    return(super_cluster_probabilities(object, new_data, ..., call = call))
  }
  check_gtm_fit(object)
  gtm_responsibilities(object, new_data, ..., call = call)$responsibilities
}

#' @rdname responsibilities
#' @export
posterior_means <- function(object, new_data = NULL, ...) {
  check_gtm_fit(object)
  posterior <- gtm_responsibilities(object, new_data, ...,
    call = rlang::current_env()
  )
  latent_means(object$model$grid, posterior$responsibilities)
}

#' Check a fitted GTM
#'
#' @param object the object to check.
#' @param arg,call the argument and the environment of the call, for the
#'   error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_gtm_fit <- function(object, arg = rlang::caller_arg(object),
                          call = rlang::caller_env()) {
  if (!inherits(object, "gtm_fit")) {
    cli::cli_abort(
      c("{.arg {arg}} must be a fitted GTM",
        "x" = "{.arg {arg}} is {.obj_type_friendly {object}}.",
        "i" = "Fit a GTM with {.code fit(gtm_model(...), data)}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Posterior distribution of the units of a GTM
#'
#' @param object a fitted GTM.
#' @param new_data `NULL` for the training observations, or new
#'   observations.
#' @param ... `new_data_norms` for a GTM of a kernel.
#' @param call the environment of the call, for the error messages.
#' @returns The list returned by `gtm_posterior()` (vector data) or
#'   `distance_posterior()` (dissimilarities and kernels), for all the
#'   observations.
#' @noRd
gtm_responsibilities <- function(object, new_data, ..., call) {
  if (!inherits(object, "som_numeric")) {
    distances <- observation_distances(object, new_data, ...,
      what = "The posterior distribution of the observations", call = call
    )
    posterior <- distance_posterior(
      distances, object$beta, object$dimension, ncol(distances), object$nu
    )
    dimnames(posterior$responsibilities) <- list(
      rownames(distances), as.character(seq_len(ncol(distances)))
    )
    return(posterior)
  }
  rlang::check_dots_empty(call = call)
  if (is.null(new_data)) {
    if (is.null(object$data)) {
      abort_missing_data("The posterior distribution of the observations",
        hint = "Give the observations in {.arg new_data}, or fit the map
          with {.code keep_data = TRUE}.",
        call = call
      )
    }
    data <- object$data
  } else {
    data <- prepare_new_vectors(object, new_data, call = call)
  }
  if (is_multinomial(object)) {
    return(mixed_posterior(object, data))
  }
  if (is_saliency(object)) {
    return(saliency_posterior(object, data))
  }
  ## centred on the mean prototype, which keeps the distances accurate
  centre <- colMeans(object$prototypes)
  centred <- sweep(data, 2, centre)
  observed <- if (anyNA(centred)) !is.na(centred)
  centred[is.na(centred)] <- 0
  prototypes <- sweep(object$prototypes, 2, centre)
  blocks <- observation_blocks(nrow(data), nrow(prototypes))
  parts <- lapply(blocks, function(block) {
    gtm_posterior(
      centred[block, , drop = FALSE],
      if (!is.null(observed)) observed[block, , drop = FALSE],
      prototypes, object$beta, object$nu
    )
  })
  responsibilities <- do.call(rbind, lapply(parts, `[[`, "responsibilities"))
  dimnames(responsibilities) <- list(
    rownames(data), as.character(seq_len(nrow(prototypes)))
  )
  list(
    responsibilities = responsibilities,
    log_likelihood = unlist(lapply(parts, `[[`, "log_likelihood"))
  )
}

#' Means of the latent points of a GTM
#'
#' @param grid the prior structure.
#' @param responsibilities the responsibilities of the units for the
#'   observations (observations x units).
#' @returns A data frame with columns `x` and `y`, the posterior means in
#'   the coordinates of the displays (see `posterior_means()`).
#' @noRd
latent_means <- function(grid, responsibilities) {
  if (is_sphere(grid)) {
    angles <- sphere_lonlat(grid, sphere_means(grid, responsibilities))
    positions <- plane_coordinates(
      angles$lon, angles$lat, grid$projection$name
    ) * grid$projection$scale
  } else {
    periods <- grid_periods(grid)
    box <- wrap_box(grid)
    positions <- matrix(0, nrow(responsibilities), 2)
    for (axis in 1:2) {
      coordinates <- grid$pts[, axis]
      if (is.finite(periods[axis])) {
        start <- box[[axis]][1]
        angles <- 2 * pi * (coordinates - start) / periods[axis]
        mean_angle <- atan2(
          responsibilities %*% sin(angles), responsibilities %*% cos(angles)
        ) %% (2 * pi)
        positions[, axis] <- start + mean_angle / (2 * pi) * periods[axis]
      } else {
        positions[, axis] <- responsibilities %*% coordinates
      }
    }
  }
  data.frame(
    x = unname(positions[, 1]), y = unname(positions[, 2]),
    row.names = rownames(responsibilities)
  )
}

#' Posterior means of a GTM on a sphere
#'
#' @param grid the prior structure, a sphere.
#' @param responsibilities the responsibilities of the units for the
#'   observations (observations x units).
#' @returns A three-column matrix of unit vectors, the directions of the
#'   means of the units, or the mode when the mean is the centre of the
#'   sphere.
#' @noRd
sphere_means <- function(grid, responsibilities) {
  means <- responsibilities %*% grid$sphere
  norms <- sqrt(rowSums(means^2))
  central <- norms < 1e-12
  means <- means / norms
  if (any(central)) {
    modes <- max.col(responsibilities[central, , drop = FALSE],
      ties.method = "first"
    )
    means[central, ] <- grid$sphere[modes, ]
  }
  means
}

#' Log-likelihood of a GTM
#'
#' `logLik()` gives the log-likelihood of a fitted generative topographic
#' mapping, on the training observations (by default) or on new ones, as an
#' object of class `"logLik"`, from which [AIC()] and [BIC()] compute the
#' information criteria.
#'
#' The log-likelihood of an observation is that of the mixture of the Gaussians
#' centred on the prototypes, of equal priors and of variance \eqn{\beta^{-1}}{1
#' / beta}, on its observed variables. The log-likelihood of the training
#' observations is weighted by their weights (the number of observations,
#' `nobs`, being the sum of the weights) and does not include the penalty of the
#' prior of the mapping; that of new observations is not weighted by default.
#' `weights` gives other weights: without new data, they replace those of the
#' training observations, e.g. 1 for the observations left out of the fit by
#' zero weights and 0 for the others, which gives the log-likelihood of the
#' observations left out (see the section "Cross-validation" of [som_tune()]);
#' with new data, they weight the new observations. The number of parameters,
#' `df`, is the number of weights of the mapping (the number of basis functions,
#' plus one, times the number of variables), plus one for \eqn{\beta}{beta},
#' without accounting for the regularisation. For a GTM of dissimilarities or of
#' a kernel, the number of variables is the dimension of the space of the data
#' (see the section "Dissimilarities and kernels" of [fit.gtm_model()]).
#'
#' The log-likelihood of a GTM of dissimilarities or of a kernel is that of
#' the observations embedded in a Euclidean space of this dimension: it is
#' the log-likelihood of the vector GTM when the dissimilarities are the
#' Euclidean distances between vectors.
#'
#' For a GTM with multinomial factors (see the section "Multinomial
#' factors" of [fit.gtm_model()]), the density of an observation at a
#' latent point is the Gaussian density of its observed numerical
#' variables times the probabilities of its observed levels. A factor
#' counts in `df` for its number of levels minus one, as its probabilities
#' sum to one, and \eqn{\beta}{beta} only when there are numerical
#' variables.
#'
#' With a robust noise (see [gtm_robust()]), Student distributions replace
#' the Gaussians, and their degrees of freedom count for one more
#' parameter when they are estimated.
#'
#' With saliencies (see [gtm_saliency()]), the density of an observation
#' at a latent point is the product of the mixtures of its observed
#' variables. `df` counts the parameters of the distributions that the
#' model uses: the weights of the mapping and the variance of each column
#' of a variable of positive saliency, the mean and the variance of the
#' common distribution of each column of a variable of saliency below 1,
#' and each estimated saliency strictly between 0 and 1.
#'
#' The log-likelihood of new data measures how well the map generalises,
#' to compare maps of different sizes or basis functions.
#'
#' @param object a fitted GTM, an object of class `"gtm_fit"` (see
#'   [fit.gtm_model()]).
#' @param new_data optional new observations (see [posterior_means()]).
#' @param weights optional weights of the observations: of the training
#'   observations without `new_data` (replacing those of the fit), of the
#'   new observations otherwise.
#' @param ... for a GTM of a kernel with `new_data`, `new_data_norms` (see
#'   [posterior_means()]).
#' @returns An object of class `"logLik"`.
#' @family GTM
#' @examples
#' X <- scale(iris[1:4])
#' train <- seq(1, 150, by = 2)
#' model <- gtm_model(som_grid(20, 20))
#' smooth <- fit(update(model, basis = som_grid(2, 2)), X[train, ])
#' flexible <- fit(update(model, basis = som_grid(3, 3)), X[train, ])
#' BIC(smooth, flexible)
#' # on the other observations
#' c(logLik(smooth, X[-train, ]), logLik(flexible, X[-train, ]))
#' @export
logLik.gtm_fit <- function(object, new_data = NULL, weights = NULL, ...) {
  call <- rlang::current_env()
  if (is.null(new_data) && is.null(weights)) {
    rlang::check_dots_empty()
    value <- object$trace$log_likelihood[nrow(object$trace)]
    n <- if (is.null(object$weights)) {
      length(object$unit)
    } else {
      sum(object$weights)
    }
  } else {
    if (is.null(new_data)) {
      weights <- measure_weights(object, weights, NULL, call = call)
    }
    posterior <- gtm_responsibilities(object, new_data, ..., call = call)
    likelihood <- posterior$log_likelihood
    if (!is.null(new_data)) {
      weights <- measure_weights(object, weights, new_data,
        length(likelihood),
        call = call
      )
    }
    if (is.null(weights)) {
      value <- sum(likelihood)
      n <- length(likelihood)
    } else {
      value <- sum(weights * likelihood)
      n <- sum(weights)
    }
  }
  variables <- object$dimension %||% ncol(object$mapping)
  parameters <- if (is_multinomial(object)) {
    mixed_parameters(object)
  } else if (is_saliency(object)) {
    saliency_free_parameters(object)
  } else {
    nrow(object$mapping) * variables + 1L
  }
  ## estimated degrees of freedom count for one parameter
  parameters <- parameters + estimated_nu(object$model$robust)
  structure(value, df = parameters, nobs = n, class = "logLik")
}

#' Magnification factors of a GTM
#'
#' `magnification()` gives the magnification factors of a fitted generative
#' topographic mapping at its units (Bishop, Svensén and Williams, 1997):
#' the ratio between the area of the image in the space of the data of a
#' small region of the map around the unit and the area of the region, the
#' square root of \eqn{\det(J^T J)}{det(t(J) J)} for the Jacobian \eqn{J}
#' of the mapping. On a line or a ring, it is the ratio of the lengths, the
#' norm of the derivative of the mapping along the line.
#' The mapping stretches where the factors are large, between groups of
#' observations, and contracts where they are small, within them: drawn on
#' the map, they show the clusters as a u-matrix does, from the mapping
#' itself rather than from the prototypes of neighbouring units.
#'
#' The areas of the map are measured in the units of the distances between
#' the units of the prior structure (the distance between neighbouring
#' units being 1, for the mean neighbour on a sphere), along its tangent
#' plane on a sphere; the areas in the space of the data in the units of
#' the data, scaled if the specification scales them. For a GTM of
#' dissimilarities or of a kernel, the space of the data is that of the
#' observations embedded in a Euclidean space (pseudo-Euclidean for
#' dissimilarities that are not Euclidean, whose directions of negative
#' squared length are then ignored). For a GTM with multinomial factors,
#' the areas follow the Fisher information of the model, in the units of
#' the numerical variables: the probabilities \eqn{p} of the levels of a
#' factor count through \eqn{2 \sqrt{p / \beta}}{2 sqrt(p / beta)} (see
#' the section "Multinomial factors" of [fit.gtm_model()]).
#'
#' @param object a fitted GTM, an object of class `"gtm_fit"` (see
#'   [fit.gtm_model()]).
#' @returns A numeric vector, the magnification factor of each unit.
#' @references Bishop, C. M., Svensén, M. and Williams, C. K. I. (1997)
#'   Magnification factors for the GTM algorithm, in: *Proceedings of the
#'   IEE Fifth International Conference on Artificial Neural Networks*, pp.
#'   64--69.
#' @family GTM
#' @examples
#' X <- scale(iris[1:4])
#' gtm <- fit(gtm_model(som_grid(20, 20, topology = "hexagonal")), X)
#' summary(magnification(gtm))
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' # over the whole map, on a logarithmic scale
#' ggplot2::autoplot(gtm, type = "magnification")
#' @export
magnification <- function(object) {
  check_gtm_fit(object)
  magnification_at(object)
}

#' Magnification factors of a GTM at points of its latent space
#'
#' @param object a fitted GTM.
#' @param points `NULL` for the latent points, or other points of the
#'   latent space (see `latent_basis()`).
#' @returns The magnification factor at each point, computed by blocks of
#'   points.
#' @noRd
magnification_at <- function(object, points = NULL) {
  grid <- object$model$grid
  line <- !is_sphere(grid) && grid$ydim == 1L
  if (is.null(points)) {
    return(jacobian_magnification(latent_jacobian(object), line))
  }
  blocks <- observation_blocks(nrow(points), 4L * nrow(object$mapping))
  unlist(lapply(blocks, function(block) {
    jacobian_magnification(
      latent_jacobian(object, points[block, , drop = FALSE]), line
    )
  }))
}

#' Magnification factors from the Jacobian of a mapping
#'
#' @param jacobian the derivatives of the mapping along two orthonormal
#'   directions (see `latent_jacobian()`).
#' @param line whether the map is a line or a ring, laid out along the
#'   first direction.
#' @returns The square root of the determinant of the metric \eqn{J^T J},
#'   the ratio of the areas of the images and of their regions of the map,
#'   or on a line the norm of the derivative along it, the ratio of the
#'   lengths.
#' @noRd
jacobian_magnification <- function(jacobian, line = FALSE) {
  first <- jacobian[[1]]
  if (line) {
    return(sqrt(rowSums(first^2)))
  }
  second <- jacobian[[2]]
  determinant <- rowSums(first^2) * rowSums(second^2) -
    rowSums(first * second)^2
  sqrt(pmax(determinant, 0))
}

#' Jacobian of the mapping of a GTM at points of its latent space
#'
#' @param object a fitted GTM.
#' @param points `NULL` for the latent points, or other points of the
#'   latent space (see `latent_basis()`).
#' @returns A list of two matrices (points x variables), the derivatives of
#'   the mapping at each point along two orthonormal directions of the map:
#'   its two coordinates on a flat grid, those of the tangent frames of
#'   `tangent_basis()` on a sphere.
#' @noRd
latent_jacobian <- function(object, points = NULL) {
  model <- object$model
  basis <- latent_basis(model, points)
  functions <- seq_len(ncol(basis$phi) - 1L)
  ## a GTM of dissimilarities or of a kernel measures the derivatives by
  ## the weights of its metric (see `metric_weights()`)
  weights <- object$metric_weights %||%
    object$mapping[functions, , drop = FALSE]
  values <- basis$phi[, functions, drop = FALSE] / basis$sigma^2
  ## the derivative of a Gaussian of the distance to its centre along a
  ## direction is its value times the offset towards the centre along this
  ## direction, divided by its variance
  derivatives <- lapply(seq_len(dim(basis$offsets)[3]), function(axis) {
    (values * basis$offsets[, , axis]) %*% weights
  })
  if (is_multinomial(object)) {
    ## in the geometry of the model (see `metric_prototypes()`)
    factors <- object$multinomial
    images <- apply_links(basis$phi %*% object$mapping, factors)
    derivatives <- lapply(
      derivatives, metric_derivatives,
      values = images, factors = factors, beta = noise_precision(object)
    )
  }
  if (is_saliency(object)) {
    ## each variable weighted by its saliency over its variance (see
    ## `saliency_scales()`)
    scales <- saliency_scales(object)
    derivatives <- lapply(derivatives, sweep, MARGIN = 2, STATS = scales, "*")
  }
  if (!is_sphere(model$grid)) {
    return(derivatives)
  }
  frames <- tangent_basis(points %||% model$grid$sphere)
  lapply(frames, function(direction) {
    derivatives[[1]] * direction[, 1] + derivatives[[2]] * direction[, 2] +
      derivatives[[3]] * direction[, 3]
  })
}

#' Describe a fitted GTM
#'
#' Print and summary methods for fitted generative topographic mappings.
#' `print()` describes the map: its prior structure, its basis functions
#' and its fit. `summary()` adds the log-likelihood and the information
#' criteria, the quantisation error and the number of observations and of
#' empty units.
#'
#' @param x,object a fitted GTM, an object of class `"gtm_fit"`, or for
#'   `format.summary_gtm_fit()` and `print.summary_gtm_fit()` its summary,
#'   an object of class `"summary_gtm_fit"`.
#' @param ... not used.
#' @returns `print()` returns `x` invisibly and `format()` a character
#'   vector. `summary()` returns an object of class `"summary_gtm_fit"`, a
#'   list with components `model`, `log_likelihood`, `aic`, `bic`, `beta`,
#'   `nu` (the degrees of freedom of a robust noise, or `NULL`),
#'   `saliency` and `variances` (the saliencies of the variables and the
#'   variances of their noise, see [gtm_saliency()], or `NULL`),
#'   `trace`, `converged`, `error` (the quantisation error), `n` (the
#'   number of observations), `empty` (the number of units with no
#'   observation), `type` (the type of the data: `"numerical"`,
#'   `"relational"` or `"kernel"`), `dimension` (the dimension of the space
#'   of the data), `scale` (the factor dividing the dissimilarities, 1
#'   for vector data) and `reduction` (the reduction of principal
#'   coordinates, see [reduced_data()], or `NULL`).
#' @family GTM
#' @examples
#' X <- scale(iris[1:4])
#' gtm <- fit(gtm_model(som_grid(20, 20)), X)
#' gtm
#' summary(gtm)
#' @export
format.gtm_fit <- function(x, ...) {
  rlang::check_dots_empty()
  cli::cli_format_method({
    cli::cli_h2("Generative topographic mapping")
    cli::cli_ul()
    reduction_cli_item(x$reduction)
    nystrom_cli_item(x$nystrom)
    gtm_cli_items(
      x$model, som_type(x), x$dimension, x$scale %||% 1, x$coding
    )
    gtm_fit_items(
      x$trace, x$converged, x$beta, x$dimension, x$model$robust, x$nu,
      x[["saliency"]], x$variances
    )
    cli::cli_end()
  })
}

#' @rdname format.gtm_fit
#' @export
print.gtm_fit <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' @rdname format.gtm_fit
#' @export
summary.gtm_fit <- function(object, ...) {
  rlang::check_dots_empty()
  likelihood <- stats::logLik(object)
  structure(
    list(
      model = object$model, log_likelihood = as.numeric(likelihood),
      aic = stats::AIC(likelihood), bic = stats::BIC(likelihood),
      beta = object$beta, nu = object$nu, trace = object$trace,
      converged = object$converged,
      error = object$trace$error[nrow(object$trace)],
      n = length(object$unit),
      empty = object$model$grid$size - length(unique(object$unit)),
      type = som_type(object), dimension = object$dimension,
      scale = object$scale %||% 1, reduction = object$reduction,
      nystrom = object$nystrom,
      coding = object$coding, saliency = object[["saliency"]],
      variances = object$variances
    ),
    class = "summary_gtm_fit"
  )
}

#' @rdname format.gtm_fit
#' @export
format.summary_gtm_fit <- function(x, ...) {
  rlang::check_dots_empty()
  # nolint start: object_usage_linter. Used in a cli message.
  criteria <- signif(c(x$log_likelihood, x$aic, x$bic), 6)
  # nolint end
  cli::cli_format_method({
    cli::cli_h2("Generative topographic mapping")
    cli::cli_ul()
    cli::cli_li("Log-likelihood: {.val {criteria[1]}}, AIC
                 {.val {criteria[2]}}, BIC {.val {criteria[3]}}.")
    cli::cli_li("Quantisation error: {.val {signif(x$error, 6)}}.")
    cli::cli_li("{.val {x$n}} observation{?s}, {.val {x$empty}} empty
                 unit{?s}.")
    reduction_cli_item(x$reduction)
    nystrom_cli_item(x$nystrom)
    gtm_cli_items(
      x$model, x$type %||% "numerical", x$dimension, x$scale %||% 1, x$coding
    )
    gtm_fit_items(
      x$trace, x$converged, x$beta, x$dimension, x$model$robust, x$nu,
      x[["saliency"]], x$variances
    )
    cli::cli_end()
  })
}

#' @rdname format.gtm_fit
#' @export
print.summary_gtm_fit <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Describe the fit of a GTM with cli
#'
#' Emits cli list items, in a `cli::cli_format_method()` context.
#'
#' @param trace the training trace.
#' @param converged whether the EM algorithm converged.
#' @param beta the inverse of the variance of the Gaussians.
#' @param dimension the dimension of the space of the data: 0 for a
#'   generalised GTM of factors alone, which has no Gaussian noise.
#' @param robust the robust noise of the specification, or `NULL`.
#' @param nu the degrees of freedom of the Student distributions of a
#'   robust GTM.
#' @param saliency the saliencies of the variables of a GTM fitted with
#'   them, or `NULL`.
#' @param variances the variances of the noise of the columns of a GTM
#'   with saliencies.
#' @returns The value of the last cli call, used for its side effect.
#' @noRd
gtm_fit_items <- function(trace, converged, beta, dimension = NULL,
                          robust = NULL, nu = NULL, saliency = NULL,
                          variances = NULL) {
  # nolint start: object_usage_linter. Used in a cli message.
  iterations <- trace$iteration[nrow(trace)]
  status <- if (converged) "converged" else "did not converge"
  variance <- signif(1 / beta, 4)
  # nolint end
  cli::cli_li("Training: EM algorithm, {iterations} iteration{?s},
               {status}.")
  if (!is.null(saliency)) {
    saliency_fit_items(saliency, variances)
  } else if (!is.null(robust)) {
    cli::cli_li("Noise: {robust_noise_description(robust, nu)}, squared
                 scale {.val {variance}}.")
  } else if (!identical(dimension, 0L)) {
    cli::cli_li("Variance of the Gaussians: {.val {variance}}.")
  }
}

#' @export
som_energy.gtm_fit <- function(object, new_data = NULL, weights = NULL,
                               radius = NULL, ...) {
  abort_gtm_neighbourhood("Heskes' energy")
}

#' @export
distortion_decomposition.gtm_fit <- function(object, new_data = NULL,
                                             weights = NULL, radius = NULL,
                                             ...) {
  abort_gtm_neighbourhood("The distortion")
}

#' Refuse a measure of a self-organising map that needs a neighbourhood
#'
#' @param what the measure, as the subject of the message.
#' @param call the environment of the call, for the error message.
#' @returns Nothing: stops with an error of class
#'   `"yasomi_error_unsupported"`.
#' @noRd
abort_gtm_neighbourhood <- function(what, call = rlang::caller_env()) {
  cli::cli_abort(
    c("{what} needs the neighbourhood of a self-organising map",
      "x" = "A GTM has no neighbourhood.",
      "i" = "Measure a GTM by its log-likelihood, with {.fn logLik}."
    ),
    class = "yasomi_error_unsupported",
    call = call
  )
}

#' Refuse for a GTM a display of the prototypes of a self-organising map
#'
#' The latent points of a GTM sample a continuous mapping, and its model
#' is a density: its magnification factors and its posterior mass take the
#' place of the u-matrix, of the gradient fields and of the densities
#' estimated around the prototypes of a self-organising map.
#'
#' @param object a fitted map, or the distances between its prototypes.
#' @param what what is refused, after "A GTM has no".
#' @param instead what a GTM has in its place: its `"magnification"`
#'   factors, its `"density"` (the magnification factors and the posterior
#'   mass) or its posterior `"mass"`.
#' @param call the environment of the call, for the error message.
#' @returns `object` invisibly when it does not come from a GTM; otherwise
#'   stops with an error of class `"yasomi_error_unsupported"`.
#' @noRd
check_no_gtm <- function(object, what,
                         instead = c("magnification", "density", "mass"),
                         call = rlang::caller_env()) {
  if (!inherits(object, c("gtm_fit", "gtm_prototype_dist"))) {
    return(invisible(object))
  }
  details <- switch(match.arg(instead),
    magnification = c(
      "x" = "The latent points of a GTM sample a continuous mapping, whose
        stretch is given by its magnification factors.",
      "i" = "Use {.fn magnification}, or the {.val magnification} display
        of {.fn autoplot}."
    ),
    density = c(
      "x" = "The model of a GTM is a density: its magnification factors and
        its posterior mass tell where the data are.",
      "i" = "Use {.fn magnification}, or the {.val magnification} and
        {.val mass} displays of {.fn autoplot}."
    ),
    mass = c(
      "x" = "A GTM shares each observation among its latent points by its
        responsibilities.",
      "i" = "Use {.fn responsibilities}, or the {.val mass} display of
        {.fn autoplot}."
    )
  )
  cli::cli_abort(
    c(paste("A GTM has no", what), details),
    class = "yasomi_error_unsupported",
    call = call
  )
}
