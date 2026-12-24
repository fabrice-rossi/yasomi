# Helpers of the tests of the GTM with the saliency of its variables
# (#229).

#' A bent square in three variables with two noise variables
#'
#' @param n the number of observations.
#' @returns A standardised matrix whose last two columns are independent
#'   of the first three.
#' @noRd
saliency_data <- function(n = 120) {
  withr::local_seed(229)
  s <- runif(n, -1, 1)
  t <- runif(n, -1, 1)
  x <- cbind(a = s, b = t, c = s^2 - t^2) + rnorm(3 * n, sd = 0.1)
  x <- cbind(x, noise1 = rnorm(n), noise2 = rnorm(n))
  x <- scale(x)
  attributes(x)[c("scaled:center", "scaled:scale")] <- NULL
  x
}

#' A GTM with saliencies on a small grid
#' @noRd
saliency_gtm <- function(data = saliency_data(), ..., saliency = TRUE,
                         grid = som_grid(8, 6, topology = "hexagonal"),
                         weights = NULL, keep_history = FALSE) {
  without_coarse_warning(fit(gtm_model(grid, saliency = saliency, ...), data,
    weights = weights, keep_history = keep_history
  ))
}

#' The start of the EM algorithm of a GTM of vector data
#'
#' @returns A list with `phi`, `space`, `mapping` and `beta`, as
#'   `gtm_fit_saliency()` computes them.
#' @noRd
saliency_start <- function(model, data, weights = NULL) {
  phi <- latent_basis(model)$phi
  space <- vector_space(data, weights)
  prototypes <- compute_init(model$init, data, model$grid, weights)$prototypes
  sdev <- weighted_pca(fill_missing_means(data, weights), weights)$sdev
  start <- gtm_start(space, model, phi, prototypes, sdev)
  list(phi = phi, space = space, mapping = start$mapping, beta = start$beta)
}

#' The EM algorithm of the package and the naive one from the same start
#'
#' @param data the data, possibly with missing values.
#' @param weights the weights of the observations, or `NULL`.
#' @param specification the specification of the saliencies.
#' @param group the index of the variable of each column.
#' @param iterations the number of iterations.
#' @returns A list with `result`, the value of `saliency_em()`, and
#'   `expected`, that of `naive_saliency_em()`.
#' @noRd
saliency_both <- function(data, weights, specification,
                          group = seq_len(ncol(data)), iterations = 10) {
  model <- gtm_model(som_grid(6, 5, topology = "hexagonal"),
    regularisation = 0.01, max_iter = iterations, tol = 0,
    saliency = specification
  )
  start <- saliency_start(model, data, weights)
  space <- start$space
  centred <- sweep(data, 2, space$centre)
  observed <- if (anyNA(centred)) !is.na(centred)
  centred[is.na(centred)] <- 0
  variables <- list(group = group, names = paste0("v", seq_len(max(group))))
  given <- given_saliency(specification, variables$names, NULL)
  list(
    result = saliency_em(
      centred, observed, space$weights, space, model, start$phi,
      start$mapping, start$beta, variables, given, FALSE
    ),
    expected = naive_saliency_em(
      data, space$weights, group, start$phi, start$mapping, start$beta,
      0.01, iterations, specification$penalty, specification$prior, given
    )
  )
}

#' The EM algorithm of the GTM with saliencies written with the densities
#' themselves
#'
#' For each variable, the density of an observation at a latent point is
#' rho times the product of the Gaussians of its observed columns centred
#' on the mapping, plus 1 - rho times the product of the Gaussians of its
#' common distribution, that of all its observations. The M step solves
#' the weights of each column, then its variance from the updated mapping
#' and its prior, then the saliencies.
#'
#' @param data the data, possibly with missing values.
#' @param weights the weights of the observations.
#' @param group the index of the variable of each column.
#' @param phi the basis functions at the latent points.
#' @param mapping,beta the initial mapping and inverse of the variance.
#' @param regularisation the precision of the prior of the weights.
#' @param iterations the number of iterations.
#' @param penalty whether the update of the saliencies is penalised.
#' @param prior the number of observations that the prior of each
#'   variance counts for.
#' @param given `NULL`, or the saliencies to keep.
#' @returns A list with `prototypes`, `mapping`, `saliency`, `variances`,
#'   `mean`, `spread`, `log_likelihood` and `penalised` (one value per E
#'   step), `saliencies` (one row per E step) and `responsibilities`.
#' @noRd
naive_saliency_em <- function(data, weights, group, phi, mapping, beta,
                              regularisation, iterations, penalty = TRUE,
                              prior = 1, given = NULL) {
  n <- nrow(data)
  units <- nrow(phi)
  functions <- ncol(phi)
  columns <- ncol(data)
  variables <- max(group)
  observed <- !is.na(data)
  count <- colSums(weights * observed)
  centre <- colSums(weights * data, na.rm = TRUE) / count
  x <- sweep(data, 2, centre)
  mapping[functions, ] <- mapping[functions, ] - centre
  marginal_mean <- colSums(weights * x, na.rm = TRUE) / count
  marginal_spread <- colSums(weights * sweep(x, 2, marginal_mean)^2,
    na.rm = TRUE
  ) / count
  floors <- pmax(1e-6 * marginal_spread, .Machine$double.eps)
  rho <- if (is.null(given)) rep(0.5, variables) else given
  penalty <- penalty && is.null(given)
  sigma2 <- pmax(rep(1 / beta, columns), floors)
  mu <- marginal_mean
  s2 <- pmax(marginal_spread, floors)
  left <- which(rho[group] == 0)
  mapping[, left] <- 0
  mapping[functions, left] <- mu[left]
  sizes <- tabulate(group, variables)
  log_likelihood <- penalised <- double(iterations + 1)
  saliencies <- matrix(0, iterations + 1, variables)
  tiny <- sum(weights) * .Machine$double.eps
  for (iteration in 0:iterations) {
    y <- phi %*% mapping
    relevant <- common <- array(1, c(n, units, variables))
    for (g in seq_len(variables)) {
      for (d in which(group == g)) {
        here <- observed[, d]
        relevant[here, , g] <- relevant[here, , g] *
          outer(x[here, d], y[, d], stats::dnorm, sd = sqrt(sigma2[d]))
        common[here, , g] <- common[here, , g] *
          stats::dnorm(x[here, d], mu[d], sqrt(s2[d]))
      }
      relevant[, , g] <- rho[g] * relevant[, , g]
      common[, , g] <- (1 - rho[g]) * common[, , g]
    }
    mixture <- relevant + common
    joint <- apply(mixture, c(1, 2), prod) / units
    likelihood <- rowSums(joint)
    responsibilities <- joint / likelihood
    log_likelihood[iteration + 1] <- sum(weights * log(likelihood))
    free <- rho > 0 & rho < 1
    used <- rho[group] > 0
    penalised[iteration + 1] <- log_likelihood[iteration + 1] -
      regularisation / 2 * sum(mapping^2) -
      (prior > 0) * sum((prior / 2 + 1) * log(sigma2[used]) +
        prior * s2[used] / (2 * sigma2[used])) -
      penalty * sum(sizes[free] * (functions + 1) / 2 * log(rho[free]))
    saliencies[iteration + 1, ] <- rho
    if (iteration == iterations) {
      break
    }
    kept <- seen <- double(variables)
    for (g in seq_len(variables)) {
      u <- responsibilities * relevant[, , g] / mixture[, , g]
      has <- rowSums(observed[, group == g, drop = FALSE]) > 0
      kept[g] <- sum(weights * rowSums(u) * has)
      seen[g] <- sum(weights * has)
      for (d in which(group == g)) {
        here <- observed[, d]
        uw <- u[here, , drop = FALSE] * weights[here]
        values <- x[here, d]
        if (sum(uw) > tiny) {
          gram <- crossprod(phi, colSums(uw) * phi) +
            regularisation * sigma2[d] * diag(functions)
          mapping[, d] <- solve(gram, crossprod(phi, crossprod(uw, values)))
          residuals <- outer(values, drop(phi %*% mapping[, d]), "-")
          sigma2[d] <- max(
            (sum(uw * residuals^2) + prior * s2[d]) /
              (sum(uw) + prior + 2 * (prior > 0)),
            floors[d]
          )
        }
      }
    }
    if (!is.null(given)) {
      rho <- given
    } else if (penalty) {
      inside <- pmax(kept - sizes * (functions + 1) / 2, 0)
      outside <- pmax(seen - kept, 0)
      rho <- ifelse(inside + outside > 0, inside / (inside + outside), rho)
    } else {
      rho <- kept / seen
    }
    left <- which(rho[group] == 0)
    mapping[, left] <- 0
    mapping[functions, left] <- mu[left]
  }
  list(
    prototypes = sweep(y, 2, centre, "+"),
    mapping = mapping, saliency = rho, variances = sigma2,
    mean = mu + centre, spread = s2, log_likelihood = log_likelihood,
    penalised = penalised, saliencies = saliencies,
    responsibilities = responsibilities
  )
}

#' Density of coded observations under a fitted GTM with saliencies,
#' written with the densities themselves
#'
#' @param map a GTM fitted with saliencies.
#' @param data the coded observations, scaled as those of the map.
#' @returns A list with `joint` (observations x units, the density at each
#'   latent point over the number of units) and `best` (the density of
#'   each observation at a prototype equal to it).
#' @noRd
naive_saliency_densities <- function(map, data) {
  group <- saliency_variables(data, map$coding)$group
  rho <- map$saliency[group]
  units <- nrow(map$prototypes)
  joint <- matrix(1, nrow(data), units)
  best <- rep(1, nrow(data))
  for (g in unique(group)) {
    relevant <- matrix(1, nrow(data), units)
    peak <- common <- rep(1, nrow(data))
    for (d in which(group == g)) {
      here <- !is.na(data[, d])
      sd <- sqrt(map$variances[d])
      relevant[here, ] <- relevant[here, ] *
        outer(data[here, d], map$prototypes[, d], stats::dnorm, sd = sd)
      peak[here] <- peak[here] * stats::dnorm(0, 0, sd)
      common[here] <- common[here] * stats::dnorm(
        data[here, d], map$common$mean[d], sqrt(map$common$variance[d])
      )
    }
    share <- map$saliency[g]
    joint <- joint * (share * relevant + (1 - share) * common)
    best <- best * (share * peak + (1 - share) * common)
  }
  list(joint = joint / units, best = best)
}
