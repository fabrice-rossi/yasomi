# Helpers of the tests of the GTM with Student noise (#228).

#' Data on a curve with three outliers
#'
#' @param n the number of observations.
#' @returns A matrix of four variables: the last three observations are far
#'   from the others.
#' @noRd
outlier_data <- function(n = 60) {
  t <- seq_len(n)
  x <- cbind(a = sin(t), b = 2 * cos(t / 3), c = sin(t / 5), d = cos(t / 2))
  x[n - 2, ] <- x[n - 2, ] + 9
  x[n - 1, ] <- x[n - 1, ] - 8
  x[n, 1:2] <- x[n, 1:2] + c(10, -10)
  x
}

#' Gaussian noise around a square bent in four dimensions
#' @noRd
gaussian_sheet <- function(n = 300) {
  withr::local_seed(228)
  s <- runif(n, -1, 1)
  t <- runif(n, -1, 1)
  cbind(s, t, s * t, s^2) + rnorm(4 * n, sd = 0.1)
}

#' A robust GTM on a small grid
#' @noRd
robust_gtm <- function(data = outlier_data(), ..., robust = gtm_robust(3),
                       grid = som_grid(6, 5, topology = "hexagonal"),
                       weights = NULL, keep_history = FALSE) {
  without_coarse_warning(fit(gtm_model(grid, robust = robust, ...), data,
    weights = weights, keep_history = keep_history
  ))
}

#' Density of a Student distribution with the scale matrix identity / beta,
#' at the squared distance `squared` of its centre, in `dimension`
#' dimensions
#' @noRd
student_density <- function(squared, beta, dimension, nu) {
  gamma((nu + dimension) / 2) / gamma(nu / 2) *
    (beta / (nu * pi))^(dimension / 2) *
    (1 + beta * squared / nu)^(-(nu + dimension) / 2)
}

#' The EM algorithm of the GTM with Student noise written observation by
#' observation: Student densities of the observed numerical variables times
#' the probabilities of the observed levels (`factors` is an empty list for
#' numerical data). The factor of the precision of each observation at each
#' latent point, (nu + D) / (nu + beta d^2), multiplies its responsibility
#' in the updates of the numerical variables and of beta, not in those of
#' the factors. With `range`, the degrees of freedom are updated by
#' maximising the expected log-likelihood numerically.
#' @noRd
naive_student_em <- function(data, weights, factors, phi, mapping, beta,
                             regularisation, iterations, nu, range = NULL,
                             steps = 10) {
  n <- nrow(data)
  units <- nrow(phi)
  if (is.null(weights)) weights <- rep(1, n)
  indicators <- unlist(factors, use.names = FALSE)
  gaussian <- setdiff(seq_len(ncol(data)), indicators)
  shift <- double(ncol(data))
  for (d in gaussian) {
    o <- !is.na(data[, d])
    shift[d] <- sum(weights[o] * data[o, d]) / sum(weights[o])
  }
  for (columns in factors) {
    counts <- vapply(columns, function(d) {
      sum(weights[which(data[, d] == 1)])
    }, double(1))
    counts <- pmax(counts, 0.5)
    shift[columns] <- log(counts / sum(counts))
  }
  mapping[nrow(mapping), ] <- mapping[nrow(mapping), ] - shift
  images <- function(mapping) {
    values <- sweep(phi %*% mapping, 2, shift, "+")
    for (columns in factors) {
      e <- exp(values[, columns, drop = FALSE])
      values[, columns] <- e / rowSums(e)
    }
    values
  }
  log_likelihoods <- double(iterations + 1)
  betas <- double(iterations + 1)
  nus <- double(iterations + 1)
  for (iteration in 0:iterations) {
    values <- images(mapping)
    r <- matrix(0, n, units)
    u <- matrix(0, n, units)
    squared <- matrix(0, n, units)
    observed <- integer(n)
    log_likelihood <- 0
    for (i in seq_len(n)) {
      o <- gaussian[!is.na(data[i, gaussian])]
      observed[i] <- length(o)
      levels <- indicators[which(data[i, indicators] == 1)]
      for (k in seq_len(units)) {
        squared[i, k] <- sum((data[i, o] - values[k, o])^2)
      }
      densities <- student_density(squared[i, ], beta, length(o), nu) *
        vapply(seq_len(units), function(k) prod(values[k, levels]), double(1))
      log_likelihood <- log_likelihood + weights[i] * log(mean(densities))
      r[i, ] <- densities / sum(densities)
      u[i, ] <- (nu + length(o)) / (nu + beta * squared[i, ])
    }
    log_likelihoods[iteration + 1] <- log_likelihood
    betas[iteration + 1] <- beta
    nus[iteration + 1] <- nu
    if (iteration == iterations) break
    starred <- weights * r * u
    g <- colSums(starred)
    ## the numerical variables
    y <- values[, gaussian, drop = FALSE]
    targets <- matrix(0, units, length(gaussian))
    for (i in seq_len(n)) {
      completed <- matrix(data[i, gaussian], units, length(gaussian),
        byrow = TRUE
      )
      missing <- is.na(data[i, gaussian])
      completed[, missing] <- y[, missing]
      targets <- targets + starred[i, ] * completed
    }
    targets <- targets - outer(g, shift[gaussian])
    solved <- solve(
      t(phi) %*% diag(g) %*% phi + diag(regularisation / beta, ncol(phi)),
      t(phi) %*% targets
    )
    ## the factors, from the responsibilities alone
    for (columns in factors) {
      present <- !is.na(data[, columns[1]])
      totals <- colSums(weights[present] * r[present, , drop = FALSE])
      counts <- t(r[present, , drop = FALSE]) %*%
        (weights[present] * data[present, columns, drop = FALSE])
      level_weights <- mapping[, columns, drop = FALSE]
      hessian <- t(phi) %*% diag(totals) %*% phi / 2 +
        diag(regularisation, ncol(phi))
      for (step in seq_len(steps)) {
        e <- exp(sweep(phi %*% level_weights, 2, shift[columns], "+"))
        p <- e / rowSums(e)
        level_weights <- level_weights + solve(
          hessian,
          t(phi) %*% (counts - totals * p) - regularisation * level_weights
        )
      }
      mapping[, columns] <- level_weights
    }
    mapping[, gaussian] <- solved
    ## the scale of the noise: given the factor of the precision, a missing
    ## coordinate is Gaussian around that of the prototype, with the
    ## variance 1 / (beta factor)
    updated <- sweep(phi %*% solved, 2, shift[gaussian], "+")
    expected <- 0
    for (i in seq_len(n)) {
      x <- data[i, gaussian]
      o <- !is.na(x)
      for (k in seq_len(units)) {
        expected <- expected + weights[i] * r[i, k] * (
          u[i, k] * sum((x[o] - updated[k, o])^2) +
            sum(u[i, k] * (y[k, !o] - updated[k, !o])^2 + 1 / beta)
        )
      }
    }
    ## the degrees of freedom, from the expected logarithm of the factor
    if (!is.null(range)) {
      log_factor <- digamma((nu + observed) / 2) -
        log((nu + beta * squared) / 2)
      expected_likelihood <- function(candidate) {
        half <- candidate / 2
        sum(weights * r * (
          half * log(half) - lgamma(half) + half * (log_factor - u)
        ))
      }
      nu <- optimize(expected_likelihood, range,
        maximum = TRUE, tol = 1e-10
      )$maximum
    }
    beta <- sum(weights) * length(gaussian) / expected
  }
  list(
    prototypes = values, beta = beta, nu = nu, responsibilities = r,
    robust_weights = rowSums(r * u), log_likelihood = log_likelihoods,
    betas = betas, nus = nus
  )
}

#' The same algorithm from squared dissimilarities: the prototypes are
#' coefficients over the observations, their distances come from the
#' relational formula, and the dimension is given.
#' @noRd
naive_student_relational <- function(squared, weights, phi, mapping, beta,
                                     regularisation, iterations, dimension,
                                     nu) {
  n <- nrow(squared)
  if (is.null(weights)) weights <- rep(1, n)
  centre <- weights / sum(weights)
  mapping[nrow(mapping), ] <- mapping[nrow(mapping), ] - centre
  distances <- function(mapping) {
    alpha <- sweep(phi %*% mapping, 2, centre, "+")
    t(vapply(seq_len(n), function(i) {
      vapply(seq_len(nrow(alpha)), function(k) {
        sum(alpha[k, ] * squared[i, ]) -
          0.5 * sum(alpha[k, ] * (squared %*% alpha[k, ]))
      }, double(1))
    }, double(nrow(alpha))))
  }
  log_likelihoods <- double(iterations + 1)
  for (iteration in 0:iterations) {
    d <- pmax(distances(mapping), 0)
    densities <- student_density(d, beta, dimension, nu)
    log_likelihoods[iteration + 1] <- sum(weights * log(rowMeans(densities)))
    r <- densities / rowSums(densities)
    u <- (nu + dimension) / (nu + beta * d)
    if (iteration == iterations) break
    starred <- weights * r * u
    g <- colSums(starred)
    mapping <- solve(
      t(phi) %*% diag(g) %*% phi + diag(regularisation / beta, ncol(phi)),
      t(phi) %*% (t(starred) - outer(g, centre))
    )
    beta <- sum(weights) * dimension /
      sum(starred * pmax(distances(mapping), 0))
  }
  list(
    prototypes = sweep(phi %*% mapping, 2, centre, "+"), beta = beta,
    robust_weights = rowSums(r * u), log_likelihood = log_likelihoods
  )
}
