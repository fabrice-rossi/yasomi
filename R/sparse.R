## Sparse adaptive weights at the chance level (#219).
##
## The between dispersion of a view, the dispersion of the prototypes of the
## neighbourhoods around the centre of the data, is a Mantel statistic
## B = sum_ik K[i, k] G[i, k]: K depends on the map (the units of the
## observations, their weights and the neighbourhood), G on the view (the
## centred scalar products of its observations). Its mean and variance when
## the observations of the view are permuted at random have closed forms,
## which give the threshold of a view at the chance level.

#' Moments of a Mantel statistic under random permutations
#'
#' The mean and the variance of \eqn{B(\pi) = \sum_{ik} K_{ik} G_{\pi(i)
#' \pi(k)}}{B(pi) = sum K[i, k] G[pi(i), pi(k)]} over the uniform random
#' permutations \eqn{\pi}{pi} of the \eqn{n} observations, for symmetric
#' matrices whose rows sum to zero. They depend on three sums of each
#' matrix: its trace \eqn{t}, the sum of its squared entries \eqn{f} and
#' the sum of its squared diagonal entries \eqn{d}. The moments of order
#' two and four of the permutations give, with \eqn{n_{(k)}}{n_(k)} the
#' falling factorial \eqn{n (n - 1) \cdots (n - k + 1)}{n (n - 1) ... (n -
#' k + 1)}, \eqn{E[B] = t_K t_G / (n - 1)} and
#' \deqn{E[B^2] = \frac{a_K a_G}{n_{(4)}} + \frac{2 b_K b_G + 4 c_K
#' c_G}{n_{(3)}} + \frac{(t_K^2 - d_K)(t_G^2 - d_G) + 2 (f_K - d_K)(f_G -
#' d_G) + 4 d_K d_G}{n_{(2)}} + \frac{d_K d_G}{n},}{E[B^2] = a_K a_G /
#' n_(4) + (2 b_K b_G + 4 c_K c_G) / n_(3) + ((t_K^2 - d_K) (t_G^2 - d_G) + 2
#' (f_K - d_K) (f_G - d_G) + 4 d_K d_G) / n_(2) + d_K d_G / n,}
#' where \eqn{a = t^2 + 2 f - 6 d}, \eqn{b = 2 d - t^2} and \eqn{c = 2 d -
#' f}.
#'
#' @param k the sums of \eqn{K}: a named vector with `trace`, `frobenius`
#'   and `diag2`.
#' @param g the sums of the matrices \eqn{G}: a matrix with the same columns
#'   and one row per view.
#' @param n the number of observations.
#' @returns A matrix with columns `mean` and `variance`, one row per view.
#' @noRd
mantel_moments <- function(k, g, n) {
  falling <- function(order) prod(n - seq_len(order) + 1)
  t_k <- k[["trace"]]
  f_k <- k[["frobenius"]]
  d_k <- k[["diag2"]]
  t_g <- g[, "trace"]
  f_g <- g[, "frobenius"]
  d_g <- g[, "diag2"]
  first <- t_k * t_g / (n - 1)
  # the terms of the four distinct indices, then of three, two and one
  four <- (t_k^2 + 2 * f_k - 6 * d_k) * (t_g^2 + 2 * f_g - 6 * d_g)
  three <- 2 * (2 * d_k - t_k^2) * (2 * d_g - t_g^2) +
    4 * (2 * d_k - f_k) * (2 * d_g - f_g)
  two <- (t_k^2 - d_k) * (t_g^2 - d_g) + 2 * (f_k - d_k) * (f_g - d_g) +
    4 * d_k * d_g
  second <- four / falling(4) + three / falling(3) + two / falling(2) +
    d_k * d_g / n
  cbind(mean = first, variance = second - first^2)
}

#' Sums of the matrix of a map in the between dispersions
#'
#' The between dispersion of a variable \eqn{x} is \eqn{\sum_u N_u (p_u -
#' m)^2 = x' K x}, where \eqn{N_u = \sum_i w_i h(u, c_i)} is the weight of
#' the neighbourhood of the unit \eqn{u}, \eqn{p_u} its weighted mean and
#' \eqn{m} the weighted mean of the data. \eqn{K = C' K_0 C}, where
#' \eqn{K_0[i, k] = w_i w_k \Gamma(c_i, c_k)}{K0[i, k] = w[i] w[k]
#' Gamma(c[i], c[k])} with \eqn{\Gamma = \sum_u h(u, .) h(u, .)' /
#' N_u}{Gamma = sum_u h(u, .) h(u, .)' / N[u]}, and \eqn{C} subtracts the
#' weighted mean: the rows of \eqn{K} sum to zero. Its sums are computed
#' without forming it, from \eqn{\Gamma} restricted to the units that hold
#' observations (\eqn{O(M M_o^2)} operations for \eqn{M_o} such units).
#'
#' @param unit the unit of each observation.
#' @param weights the weights of the observations.
#' @param nv the neighbourhood matrix of the units.
#' @returns A named vector with the `trace`, `frobenius` (sum of the squared
#'   entries) and `diag2` (sum of the squared diagonal entries) of \eqn{K}.
#' @noRd
influence_sums <- function(unit, weights, nv) {
  occupied <- sort(unique(unit))
  index <- match(unit, occupied)
  omega <- as.vector(rowsum(weights, index))
  omega2 <- as.vector(rowsum(weights^2, index))
  counts <- drop(nv[, occupied, drop = FALSE] %*% omega)
  reached <- counts > 0
  a <- nv[reached, occupied, drop = FALSE]
  gamma <- crossprod(a / counts[reached], a)
  total <- sum(weights)
  g_omega <- drop(gamma %*% omega)
  rho <- weights * g_omega[index]
  s0 <- sum(omega * g_omega)
  diagonal <- weights^2 * gamma[cbind(index, index)] -
    2 * rho * weights / total + s0 * weights^2 / total^2
  k0w <- weights * drop(gamma %*% omega2)[index]
  ww <- sum(weights^2)
  rw <- sum(rho * weights)
  inner <- 2 * sum(rho * k0w) / total - s0 * sum(weights * k0w) / total^2
  extra <- (2 * sum(rho^2) * ww + 2 * rw^2) / total^2 -
    4 * s0 * rw * ww / total^3 + s0^2 * ww^2 / total^4
  frobenius <- sum(omega2 * drop(gamma^2 %*% omega2)) - 2 * inner + extra
  c(trace = sum(diagonal), frobenius = frobenius, diag2 = sum(diagonal^2))
}

#' Sums of the views of vector data
#'
#' The matrix of a view is \eqn{G = Y Y'}, where \eqn{Y} holds its centred
#' variables: the variable itself, or the variables of a group. Its rows
#' sum to zero, and centring by the unweighted mean does not change the
#' between dispersion, whose matrix \eqn{K} has rows summing to zero.
#'
#' @param data the data, a matrix.
#' @param views the view of each column (integers from 1).
#' @returns A matrix with columns `trace`, `frobenius` and `diag2`, one row
#'   per view.
#' @noRd
vector_view_sums <- function(data, views) {
  y <- sweep(data, 2, colMeans(data))
  do.call(rbind, lapply(split(seq_len(ncol(data)), views), function(j) {
    yj <- y[, j, drop = FALSE]
    norms <- rowSums(yj^2)
    c(
      trace = sum(norms), frobenius = sum(crossprod(yj)^2),
      diag2 = sum(norms^2)
    )
  }))
}

#' Sums of the views of dissimilarities
#'
#' The matrix of a dissimilarity is its doubly centred Gram matrix,
#' \eqn{-J D^2 J / 2}; that of a group of dissimilarities the sum of the
#' matrices of its members.
#'
#' @param squared the squared dissimilarities, a list of matrices.
#' @param views the view of each dissimilarity (integers from 1).
#' @returns A matrix with columns `trace`, `frobenius` and `diag2`, one row
#'   per view.
#' @noRd
dissimilarity_view_sums <- function(squared, views) {
  do.call(rbind, lapply(split(seq_along(squared), views), function(m) {
    gram <- Reduce(`+`, lapply(squared[m], function(d2) {
      -0.5 * (d2 - outer(rowMeans(d2), colMeans(d2), "+") + mean(d2))
    }))
    diagonal <- diag(gram)
    c(
      trace = sum(diagonal), frobenius = sum(gram^2),
      diag2 = sum(diagonal^2)
    )
  }))
}

#' Sparse weights of the views at the chance level
#'
#' A view is kept when its between dispersion exceeds its threshold, the
#' mean plus `margin` standard deviations of the between dispersion of the
#' view under random permutations of its observations. The weights of the
#' kept views are proportional to their excess over the threshold divided
#' by the square of their total dispersion, \eqn{\lambda_v \propto (B_v -
#' s_v) / T_v^2}{lambda[v] ~ (B[v] - s[v]) / T[v]^2}, with a product of 1;
#' the share of a view in the dispersion of the weighted data, \eqn{\lambda_v
#' T_v}{lambda[v] T[v]}, is then proportional to its excess relative to its
#' total dispersion, whatever the units of the views. When no view exceeds
#' its threshold, the weights do not change.
#'
#' @param between the between dispersions of the views.
#' @param chance the views (see `vector_chance()`): `sums`, `total` and
#'   `margin`.
#' @param k_sums the sums of the matrix of the map (see
#'   `influence_sums()`).
#' @param kept whether each view was kept by the previous update.
#' @param previous the current weights of the views.
#' @param floor the weight of the views left out, relative to the largest
#'   weight.
#' @returns A list with components `lambda` (the weights of the views),
#'   `kept` (whether each view is kept) and `ratios` (the ratios of the
#'   between dispersions to the thresholds).
#' @noRd
sparse_weights <- function(between, chance, k_sums, kept, previous, floor) {
  moments <- mantel_moments(k_sums, chance$sums, chance$n)
  threshold <- moments[, "mean"] +
    chance$margin * sqrt(pmax(moments[, "variance"], 0))
  ratios <- unname(between / threshold)
  excess <- pmax(between - threshold, 0) / chance$total
  # a constant view is never kept
  excess[!(chance$total > 0)] <- 0
  if (!(max(excess) > 0)) {
    return(list(lambda = previous, kept = kept, ratios = ratios))
  }
  kept <- excess > 0
  lambda <- excess / chance$total
  lambda <- lambda / exp(mean(log(lambda[kept])))
  lambda[!kept] <- floor * max(lambda)
  list(lambda = unname(lambda), kept = unname(kept), ratios = ratios)
}

#' Views of vector data for the sparse weights
#'
#' @param data the data, a matrix.
#' @param weights the weights of the observations.
#' @param groups the group of each column (integers from 1), or `NULL`.
#' @param margin the number of standard deviations of the thresholds.
#' @returns A list with components `views` (the view of each column),
#'   `first` (the first column of each view), `centre` (the weighted mean
#'   of the data), `sums` (see `vector_view_sums()`), `total` (the total
#'   dispersion of each view), `n` and `margin`.
#' @noRd
vector_chance <- function(data, weights, groups, margin) {
  views <- groups %||% seq_len(ncol(data))
  centre <- colSums(weights * data) / sum(weights)
  total <- colSums(weights * sweep(data, 2, centre)^2)
  list(
    views = views, first = match(sort(unique(views)), views),
    centre = centre, sums = vector_view_sums(data, views),
    total = view_totals(total, views), n = nrow(data), margin = margin
  )
}

#' Views of dissimilarities for the sparse weights
#'
#' The total dispersion of the neighbourhoods of a dissimilarity is
#' \eqn{\sum_i w_i H_i q_i}{sum_i w[i] H[i] q[i]}, where \eqn{H_i}{H[i]} is
#' the sum of the influences of the unit of the observation \eqn{i} and
#' \eqn{q_i = (D^2 b)_i - b' D^2 b / 2}{q[i] = (D^2 b)[i] - b' D^2 b / 2}
#' its squared distance to the weighted mean of the data, \eqn{b} the
#' weights of the observations divided by their sum.
#'
#' @param squared the squared dissimilarities, a list of matrices.
#' @param weights the weights of the observations.
#' @param groups the group of each dissimilarity (integers from 1), or
#'   `NULL`.
#' @param margin the number of standard deviations of the thresholds.
#' @returns A list with components `views` (the view of each
#'   dissimilarity), `first` (the first dissimilarity of each view),
#'   `centred` (the squared distances \eqn{q_i}{q[i]} of the observations to
#'   the mean, one column per dissimilarity), `sums` (see
#'   `dissimilarity_view_sums()`), `total` (the total dispersion of each
#'   view), `n` and `margin`.
#' @noRd
dissimilarity_chance <- function(squared, weights, groups, margin) {
  views <- groups %||% seq_along(squared)
  b <- weights / sum(weights)
  centred <- vapply(squared, function(d2) {
    db <- drop(d2 %*% b)
    db - 0.5 * sum(b * db)
  }, numeric(length(b)))
  list(
    views = views, first = match(sort(unique(views)), views),
    centred = centred, sums = dissimilarity_view_sums(squared, views),
    total = view_totals(colSums(weights * centred), views),
    n = length(weights), margin = margin
  )
}

#' Sums of the columns of each view
#'
#' @param values a value per column.
#' @param views the view of each column (integers from 1).
#' @returns The sum of the values of each view.
#' @noRd
view_totals <- function(values, views) {
  as.vector(rowsum(values, views))
}

#' Weights of the refit of sparse weights
#'
#' The refit gives the views kept their initial weights, those of
#' standardised views, with a product of 1 over the views kept.
#'
#' @param chance the views (see `vector_chance()` and
#'   `dissimilarity_chance()`).
#' @param kept whether each view is kept.
#' @param floor the weight of the views left out, relative to the largest
#'   weight.
#' @returns The weight of each column or dissimilarity.
#' @noRd
refit_weights <- function(chance, kept, floor) {
  total <- chance$total
  lambda <- numeric(length(total))
  lambda[kept] <- exp(mean(log(total[kept]))) / total[kept]
  lambda[!kept] <- floor * max(lambda)
  lambda[chance$views]
}

#' Refit a map of vector data with sparse weights
#'
#' The refit trains the map with the weights of `refit_weights()`, fixed,
#' from the prototypes of the sparse map, by the compiled batch algorithm
#' on the weighted variables.
#'
#' @param model the SOM specification.
#' @param data the data, a matrix.
#' @param weights the weights of the observations, or `NULL`.
#' @param sparse the result of `adaptive_som()`.
#' @param keep_history whether to keep the prototypes of each assignment.
#' @param verbose whether to report the training.
#' @returns The result of `batchsom_lowlevel()`, its prototypes and history
#'   in the space of the data, with `variable_weights`.
#' @noRd
refit_vectors <- function(model, data, weights, sparse, keep_history,
                          verbose) {
  lambda <- refit_weights(sparse$chance, sparse$kept, floor = 1e-12)
  root <- sqrt(lambda)
  prototypes <- sweep(sparse$prototypes, 2, root, "*")
  refit <- refit_model(model, prototypes)
  result <- batchsom_lowlevel(
    model$grid, sweep(data, 2, root, "*"), prototypes,
    if (is.null(weights)) rep(1, nrow(data)) else weights,
    model_control(refit, keep_history)
  )
  result$prototypes <- sweep(result$prototypes, 2, root, "/")
  if (!is.null(result$history)) {
    result$history <- sweep(result$history, 2, root, "/")
  }
  result$variable_weights <- stats::setNames(lambda, colnames(data))
  if (verbose) {
    report_refit(sparse$kept, model)
    report_training(result$trace, refit)
  }
  result
}

#' Report the start of the refit of sparse weights
#'
#' @param kept whether each view is kept.
#' @param model the SOM specification.
#' @returns `NULL`, invisibly.
#' @noRd
report_refit <- function(kept, model) {
  # nolint next: object_usage_linter. Used in a cli message.
  radius <- model$algorithm$adaptive$refit_radius
  cli::cli_inform(
    c("i" = "Refit with equal weights on the {sum(kept)} view{?s} kept out of
             {length(kept)}, from the radius {radius}."),
    class = "yasomi_message_training"
  )
  invisible(NULL)
}

#' The sparse component of a map
#'
#' @param map the fitted map, with its weights.
#' @param phase the result of the training with sparse weights
#'   (`adaptive_som()` or `multiple_relational_som()`).
#' @param weights the weights at the end of the sparse training, named.
#' @returns A list with components `weights`, `views`, `margin`, `refit`
#'   and `trace` (see the section "Value" of `fit()`).
#' @noRd
sparse_component <- function(map, phase, weights) {
  adaptive <- map$model$algorithm$adaptive
  views <- names(weight_views(map))
  list(
    weights = weights,
    views = data.frame(
      view = views, kept = phase$kept,
      ratio = phase$ratios %||% rep(NA_real_, length(views))
    ),
    margin = adaptive$margin,
    trace = phase$trace
  )
}

#' Specification of the refit of sparse weights
#'
#' The refit starts from the prototypes of the sparse map with a narrow
#' neighbourhood: its radii decrease from `refit_radius` to the final radius
#' of the model, with the default number of radii (the power schedule
#' starts at `max_radius - 1`).
#'
#' A k-means has its own refit, from new starts (see `sparse_refit()`).
#'
#' @param model the SOM specification.
#' @param prototypes the prototypes of the sparse map.
#' @returns The specification of the refit, without adaptive weights.
#' @noRd
refit_model <- function(model, prototypes) {
  radius <- model$algorithm$adaptive$refit_radius
  algorithm <- model$algorithm
  stats::update(model,
    max_radius = if (model$decrease == "power") radius + 1 else radius,
    steps = NULL, init = som_init_given(prototypes),
    algorithm = som_batch(algorithm$annealing, algorithm$max_iter,
      cut = algorithm$cut
    )
  )
}

#' Check the radius of the refit of sparse weights
#'
#' @param algorithm the algorithm of a SOM specification.
#' @param min_radius,decrease the final radius and the decrease of the
#'   radii of the specification.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` invisibly, or stops: the refit radius must exceed the
#'   final radius, and be at least 1 with Letrémy's schedule.
#' @noRd
check_refit_radius <- function(algorithm, min_radius, decrease,
                               call = rlang::caller_env()) {
  adaptive <- algorithm$adaptive
  if (!isTRUE(adaptive$sparse) || !adaptive$refit) {
    return(invisible(NULL))
  }
  radius <- adaptive$refit_radius
  if (decrease == "letremy" && radius < 1) {
    cli::cli_abort(
      c("Letr\u00e9my's schedule starts at a radius of 1 or more",
        "x" = "{.arg refit_radius} of {.fn som_adaptive} is {.val {radius}}."
      ),
      call = call
    )
  }
  if (radius <= min_radius) {
    cli::cli_abort(
      c("The refit of the sparse weights must start above the final radius",
        "x" = "{.arg refit_radius} of {.fn som_adaptive} is {.val {radius}}
               and {.arg min_radius} is {.val {min_radius}}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Warn that sparse weights start from random prototypes
#'
#' @param model the SOM specification.
#' @param call the environment of the call, for the warning.
#' @returns `NULL` invisibly.
#' @noRd
warn_random_sparse <- function(model, call) {
  random <- isTRUE(model$algorithm$adaptive$sparse) &&
    inherits(model$init, "som_init_random")
  if (random) {
    cli::cli_warn(
      c("The sparse weights start from random prototypes",
        "i" = "They may then leave out views that organise the map: start
               from {.fn som_init_pca}, or compare several fits."
      ),
      class = "yasomi_warning_random_sparse",
      call = call
    )
  }
  invisible(NULL)
}
