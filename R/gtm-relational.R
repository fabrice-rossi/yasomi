# The relational and kernel GTM (#157)

#' Fit a GTM to dissimilarities or a kernel
#'
#' The relational GTM of Gisbrecht, Mokbel and Hammer (2010): the
#' prototypes are combinations of the observations whose coefficients sum
#' to one, the rows of \eqn{\Phi W}{Phi W}, and their distances to the
#' observations come from the relational formula on the squared
#' dissimilarities. A kernel gives the squared distances of its feature
#' space (`kernel_squared_distances()`). The EM algorithm is that of the
#' vector GTM, on the coefficients (see `coefficient_space()`).
#'
#' @param model the GTM specification.
#' @param data the data, a `"dist"` object or a kernel matrix.
#' @param weights the weights of the observations, or `NULL`.
#' @param keep_history whether to keep the prototypes of each iteration.
#' @param call the environment of the call, for the error messages.
#' With `scaling = "unit_variance"`, the fit runs on the dissimilarities
#' divided by the square root of the mean variance along the axes of the
#' embedding (see `embedding_scale()`), then the fitted mapping is expressed
#' in the units of the data (see `unscale_gtm()`): the coefficients of the
#' prototypes do not depend on the scale.
#'
#' @returns A list with components `result` (see `gtm_em()`), `data`,
#'   `class`, `scaling` (`NULL`), `dimension` (see `embedding_dimension()`),
#'   `scale` (the factor dividing the dissimilarities, 1 without scaling),
#'   `cache` (that of a relational or kernel map) and `metric_weights` (see
#'   `metric_weights()`).
#' @noRd
gtm_fit_coefficients <- function(model, data, weights, keep_history, call) {
  type <- data_type(data)
  check_saliency_data(model, type_description(type), call)
  if (model$scaling == "centre") {
    # nolint next: object_usage_linter. Used in a cli message.
    what <- type_description(type)
    cli::cli_abort(
      c("Dissimilarities and kernels cannot be centred",
        "x" = "{.arg data} holds {what}, whose embedding is always centred.",
        "i" = "Use {.code scaling = \"none\"} or {.code scaling =
          \"unit_variance\"} in {.fn gtm_model}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  squared <- if (type == "relational") {
    as.matrix(data)^2
  } else {
    kernel_squared_distances(data)
  }
  centring <- if (is.null(weights)) rep(1, nrow(squared)) else weights
  gram <- if (type == "relational") {
    -0.5 * weighted_double_centering(squared, centring)
  } else {
    weighted_double_centering(unclass(data), centring)
  }
  variances <- embedding_variances(gram, centring)
  dimension <- model$dimension %||% embedding_dimension(variances)
  scale <- if (model$scaling == "unit_variance") {
    embedding_scale(variances, dimension, centring)
  } else {
    1
  }
  ## a robust GTM starts from the observations weighted by a first
  ## Student fit (see `robust_start_weights()`)
  start_weights <- robust_start_weights(
    model$robust, coefficient_centre_distances(squared), weights, dimension,
    nrow(squared)
  )
  init <- compute_init(model$init, data, model$grid, start_weights,
    call = call
  )
  phi <- latent_basis(model)$phi
  space <- coefficient_space(squared / scale^2, weights, dimension)
  prototypes <- complete_initial_coefficients(init$prototypes, FALSE)
  result <- with_negative_summary(
    {
      start <- gtm_start(
        space, model, phi, prototypes, sqrt(pmax(variances, 0)) / scale
      )
      gtm_em(space, model, phi, start$mapping, start$beta, keep_history)
    },
    call = call
  )
  result <- unscale_gtm(result, scale, space$total, dimension)
  relational <- type == "relational"
  list(
    result = result, data = data, scale = scale,
    class = if (relational) {
      c("gtm_relational", "gtm_fit", "som_relational")
    } else {
      c("gtm_kernel", "gtm_fit", "som_kernel")
    },
    scaling = NULL, dimension = dimension,
    cache = if (relational) {
      lapply(space$cache(result$prototypes), `*`, scale^2)
    } else {
      kp <- tcrossprod(unclass(data), result$prototypes)
      list(Kp = kp, pnorms = rowSums(result$prototypes * t(kp)))
    },
    metric_weights = metric_weights(result$mapping, squared)
  )
}

#' Squared distances in the feature space of a kernel
#'
#' @param kernel a kernel matrix.
#' @returns The matrix of the squared distances between the images of the
#'   observations, \eqn{K_{ii} + K_{jj} - 2 K_{ij}}{K[i, i] + K[j, j] - 2
#'   K[i, j]}: for coefficients that sum to one, the relational formula on
#'   them gives the distances of the feature space.
#' @noRd
kernel_squared_distances <- function(kernel) {
  kernel <- unclass(kernel)
  values <- diag(kernel)
  outer(values, values, "+") - 2 * kernel
}

#' Variances of the principal axes of an embedding
#'
#' @param gram the Gram matrix of the observations centred on their
#'   weighted centre of mass.
#' @param weights the weights of the observations.
#' @returns The eigenvalues of \eqn{P^{1/2} G P^{1/2}}, with \eqn{P} the
#'   diagonal matrix of the weights divided by their total: the variances
#'   along the principal axes, in decreasing order (see `gram_pca()`),
#'   negative for dissimilarities that are not Euclidean.
#' @noRd
embedding_variances <- function(gram, weights) {
  root <- sqrt(weights / sum(weights))
  eigen(gram * tcrossprod(root), symmetric = TRUE, only.values = TRUE)$values
}

#' Scale of an embedding
#'
#' @param variances the variances along the principal axes of the embedding
#'   (see `embedding_variances()`).
#' @param dimension the dimension of the space of the data.
#' @param weights the weights of the observations.
#' @returns The square root of the mean variance along the `dimension`
#'   first axes (negative variances counting as zero), with the correction
#'   of unbiased weighted variances of `data_scaling()`: the dissimilarities
#'   divided by it have a mean variance of one along these axes, as vector
#'   data whose variables are scaled to unit variance. 1 when it is zero.
#' @noRd
embedding_scale <- function(variances, dimension, weights) {
  correction <- 1 - sum((weights / sum(weights))^2)
  scale <- sqrt(mean(pmax(utils::head(variances, dimension), 0)) / correction)
  if (scale > 0) scale else 1
}

#' Express a GTM fitted to scaled dissimilarities in their units
#'
#' @param result the result of `gtm_em()` on the dissimilarities divided by
#'   `scale`.
#' @param scale the factor dividing the dissimilarities.
#' @param total the total weight of the observations.
#' @param dimension the dimension of the space of the data.
#' @returns `result`, with the inverse variance, the quantisation errors and
#'   the log-likelihoods of the trace in the units of the dissimilarities:
#'   the responsibilities and the coefficients of the prototypes do not
#'   change, and the log-likelihoods decrease by `total * dimension *
#'   log(scale)`.
#' @noRd
unscale_gtm <- function(result, scale, total, dimension) {
  if (scale == 1) {
    return(result)
  }
  shift <- total * dimension * log(scale)
  result$beta <- result$beta / scale^2
  trace <- result$trace
  trace$log_likelihood <- trace$log_likelihood - shift
  trace$penalised_log_likelihood <- trace$penalised_log_likelihood - shift
  trace$beta <- trace$beta / scale^2
  trace$error <- trace$error * scale^2
  result$trace <- trace
  result
}

#' Dimension of an embedding
#'
#' The dimension of the space of the data, for the update of the variance
#' and the log-likelihood of a GTM of dissimilarities or of a kernel: the
#' rank of the embedding of the observations, so that the GTM of the
#' Euclidean distances between vectors in general position is the GTM of
#' the vectors.
#'
#' @param variances the variances along the principal axes (see
#'   `embedding_variances()`).
#' @returns The number of variances larger than \eqn{10^{-10}}{1e-10} times
#'   the largest one, at least 1.
#' @noRd
embedding_dimension <- function(variances) {
  max(1L, sum(variances > 1e-10 * max(variances)))
}

#' The space of coefficients for the EM algorithm of the GTM
#'
#' The operations of `gtm_em()` on prototypes given by their coefficients
#' over the observations. The EM runs on the coefficients centred on those
#' of the weighted centre of mass \eqn{u}: the centred coefficients
#' \eqn{\Phi V}{Phi V} sum to zero, the prototypes are \eqn{\Phi V + 1
#' u^T}{Phi V + 1 t(u)}, and the M step fits \eqn{V} to the centred
#' observations, whose coefficients are \eqn{e_n - u}{e[n] - u}. On the
#' Euclidean distances between vectors \eqn{X}, the mapping of the vector
#' GTM is \eqn{V X}, and the penalty \eqn{\|V X\|^2 = -\frac{1}{2} \mathrm{tr}(V
#' D V^T)}{|V X|^2 = -tr(V D t(V)) / 2} for coefficients that sum to zero.
#' The squared distances of the prototypes of each iteration are kept for
#' the next one: they serve the update of the variance and the next E step.
#'
#' @param squared the matrix of the squared dissimilarities.
#' @param weights the weights of the observations, or `NULL`.
#' @param dimension the dimension of the space of the data.
#' @returns A list with the elements of `vector_space()`, and the function
#'   `cache()`, the cache of a relational map with the given prototypes.
#' @noRd
coefficient_space <- function(squared, weights, dimension) {
  n <- nrow(squared)
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  total <- sum(weights)
  centre <- weights / total
  ## the squared distances between the observations and the prototypes
  ## whose centred coefficients are current, kept for the next call in the
  ## memory of the space
  memory <- new.env(parent = emptyenv())
  distances <- function(current) {
    cached <- memory$cached
    if (!is.null(cached) && identical(cached$current, current)) {
      return(cached)
    }
    alpha <- sweep(current, 2, centre, "+")
    d_alpha <- tcrossprod(squared, alpha)
    nf <- 0.5 * rowSums(alpha * t(d_alpha))
    values <- relational_keep_positive(sweep(d_alpha, 2, nf, "-"))
    memory$cached <- list(
      current = current, alpha = alpha, d_alpha = d_alpha, nf = nf,
      values = values
    )
    memory$cached
  }
  last_row <- function(mapping, shift) {
    mapping[nrow(mapping), ] <- mapping[nrow(mapping), ] + shift
    mapping
  }
  list(
    total = total,
    weights = weights,
    dimension = dimension,
    centre_prototypes = function(prototypes) sweep(prototypes, 2, centre),
    uncentre_mapping = function(mapping) last_row(mapping, centre),
    centre_mapping = function(mapping) last_row(mapping, -centre),
    restore_mapping = function(mapping) last_row(mapping, centre),
    steps = function(prototypes, grid) {
      coefficient_steps(
        prototypes, list(Dalpha = tcrossprod(squared, prototypes)),
        neighbour_pairs(grid)
      )
    },
    expectation = function(current, beta, nu = NULL) {
      values <- distances(current)$values
      posterior <- distance_posterior(
        values, beta, dimension, nrow(current), nu
      )
      weighted <- posterior$responsibilities * weights
      ## Student noise: the factors of the precision weight the updates
      sums <- if (!is.null(nu)) {
        student_sums(posterior, weights, nu, dimension)
      }
      if (!is.null(nu)) {
        weighted <- sums$weighted
      }
      g <- colSums(weighted)
      list(
        g = g, rt = t(weighted) - outer(g, centre), weighted = weighted,
        values = values,
        log_likelihood = sum(weights * posterior$log_likelihood),
        robust_weights = sums$observations, nu_sum = sums$nu_sum
      )
    },
    penalty = function(mapping) -0.5 * sum(mapping * (mapping %*% squared)),
    prototypes = function(current) sweep(current, 2, centre, "+"),
    assign = function(prototypes, expectation) {
      values <- expectation$values
      clusters <- max.col(-values, ties.method = "first")
      list(
        clusters = clusters,
        error = sum(weights * values[cbind(seq_len(n), clusters)]) / total
      )
    },
    targets = function(expectation, current) expectation$rt,
    residuals = function(expectation, current, updated, beta) {
      sum(expectation$weighted * distances(updated)$values)
    },
    history = function(history) {
      array(unlist(history), c(dim(history[[1]]), length(history)))
    },
    cache = function(prototypes) {
      cached <- memory$cached
      if (is.null(cached) || !identical(cached$alpha, prototypes)) {
        cached <- distances(sweep(prototypes, 2, centre))
      }
      list(Dalpha = cached$d_alpha, nf = cached$nf)
    }
  )
}

#' Squared distances between prototypes given by coefficients
#'
#' @param prototypes the coefficients of the prototypes, one row per unit.
#' @param cache the products of the dissimilarities with the prototypes
#'   (`Dalpha`, a relational map) or of the kernel (`Kp`, a kernel map),
#'   one column per unit.
#' @param pairs a two-column matrix of pairs of units.
#' @returns The squared distances between the prototypes of each pair,
#'   negative values replaced by zero.
#' @noRd
coefficient_steps <- function(prototypes, cache, pairs) {
  if (is.null(cache$Kp)) {
    products <- t(cache$Dalpha)
    factor <- -0.5
  } else {
    products <- t(cache$Kp)
    factor <- 1
  }
  own <- rowSums(prototypes * products)
  cross <- rowSums(
    prototypes[pairs[, 1], , drop = FALSE] *
      products[pairs[, 2], , drop = FALSE]
  )
  pmax(factor * (own[pairs[, 1]] + own[pairs[, 2]] - 2 * cross), 0)
}

#' Weights giving the metric of the mapping of a relational GTM
#'
#' The derivatives of the mapping of a GTM of dissimilarities or of a
#' kernel are combinations of the observations whose coefficients sum to
#' zero: \eqn{\partial\phi W}{d phi W}. Their inner products are those of
#' the rows of \eqn{\partial\phi L}{d phi L}, with \eqn{L L^T = -\frac{1}{2}
#' W_f D W_f^T}{L t(L) = -W[f] D t(W[f]) / 2} for the weights \eqn{W_f}{W[f]}
#' of the basis functions (without the constant), which `latent_jacobian()`
#' uses in place of the mapping. The negative eigenvalues of this matrix,
#' which dissimilarities that are not Euclidean can give, are dropped.
#'
#' @param mapping the weights of the mapping, one row per basis function
#'   (the last one for the constant) and one column per observation.
#' @param squared the matrix of the squared dissimilarities.
#' @returns The matrix \eqn{L}, one row per basis function (without the
#'   constant).
#' @noRd
metric_weights <- function(mapping, squared) {
  functions <- mapping[-nrow(mapping), , drop = FALSE]
  gram <- -0.5 * functions %*% tcrossprod(squared, functions)
  decomposition <- eigen((gram + t(gram)) / 2, symmetric = TRUE)
  kept <- decomposition$values > 0
  sweep(
    decomposition$vectors[, kept, drop = FALSE], 2,
    sqrt(decomposition$values[kept]), "*"
  )
}
