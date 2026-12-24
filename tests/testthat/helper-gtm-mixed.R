#' Data with numerical variables and related factors for the tests of the
#' generalised GTM
#'
#' @param n the number of observations.
#' @returns A data frame with three numerical variables and two factors,
#'   of three and two levels, that depend on them.
#' @noRd
multinomial_data <- function(n = 80) {
  t <- seq_len(n)
  x <- sin(t)
  y <- 2 * cos(t / 3)
  z <- sin(t / 5) + cos(t)
  data.frame(
    x = x, y = y, z = z,
    colour = factor(
      c("red", "blue", "green")[1 + (x > -0.3) + (y > 0.5)],
      levels = c("red", "blue", "green")
    ),
    shape = factor(ifelse(z + x / 2 > 0, "circle", "square"))
  )
}

#' A generalised GTM on a small grid
#' @noRd
multinomial_gtm <- function(data = multinomial_data(), ...,
                            grid = som_grid(6, 5, topology = "hexagonal"),
                            scaling = "unit_variance",
                            formula = NULL, weights = NULL,
                            keep_data = TRUE, keep_history = FALSE) {
  model <- gtm_model(grid, scaling = scaling, factors = "multinomial", ...)
  without_coarse_warning(fit(model, data,
    formula = formula, weights = weights, keep_data = keep_data,
    keep_history = keep_history
  ))
}

#' The coded and scaled matrix of a specification, with the columns of its
#' factors
#' @noRd
coded_data <- function(data, model, weights = NULL) {
  coded <- prepare_training_data(data, NULL, model)
  coding <- attr(coded, "coding")
  attr(coded, "coding") <- NULL
  scaling <- data_scaling(coded, weights, model$scaling, coding)
  list(
    data = apply_scaling(coded, scaling),
    factors = multinomial_columns(coding)
  )
}

#' The EM algorithm of the generalised GTM written observation by
#' observation: Gaussian densities of the observed numerical variables times
#' the probabilities of the observed levels, the M step of the numerical
#' variables of `gtm_em_r()` (test-gtm.R), and for each factor steps of the
#' bound of Böhning from its expected counts. The means are centred on those
#' of the data and the logits on the logarithms of the proportions of the
#' levels, as in fit.gtm_model().
#' @noRd
naive_mixed_em <- function(data, weights, factors, phi, mapping, beta,
                           regularisation, iterations, steps = 10) {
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
  for (iteration in 0:iterations) {
    values <- images(mapping)
    r <- matrix(0, n, units)
    log_likelihood <- 0
    for (i in seq_len(n)) {
      o <- gaussian[!is.na(data[i, gaussian])]
      levels <- indicators[which(data[i, indicators] == 1)]
      densities <- vapply(seq_len(units), function(k) {
        prod(dnorm(data[i, o], values[k, o], 1 / sqrt(beta))) *
          prod(values[k, levels])
      }, double(1))
      log_likelihood <- log_likelihood + weights[i] * log(mean(densities))
      r[i, ] <- densities / sum(densities)
    }
    log_likelihoods[iteration + 1] <- log_likelihood
    betas[iteration + 1] <- beta
    if (iteration == iterations) break
    g <- colSums(weights * r)
    ## the numerical variables
    y <- values[, gaussian, drop = FALSE]
    targets <- matrix(0, units, length(gaussian))
    for (i in seq_len(n)) {
      completed <- matrix(data[i, gaussian], units, length(gaussian),
        byrow = TRUE
      )
      missing <- is.na(data[i, gaussian])
      completed[, missing] <- y[, missing]
      targets <- targets + weights[i] * r[i, ] * completed
    }
    targets <- targets - outer(g, shift[gaussian])
    solved <- matrix(0, ncol(phi), 0)
    if (length(gaussian) > 0) {
      solved <- solve(
        t(phi) %*% diag(g) %*% phi + diag(regularisation / beta, ncol(phi)),
        t(phi) %*% targets
      )
    }
    ## the factors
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
    ## the variance of the noise
    if (length(gaussian) > 0) {
      updated <- sweep(phi %*% solved, 2, shift[gaussian], "+")
      expected <- 0
      for (i in seq_len(n)) {
        x <- data[i, gaussian]
        o <- !is.na(x)
        for (k in seq_len(units)) {
          expected <- expected + weights[i] * r[i, k] * (
            sum((x[o] - updated[k, o])^2) +
              sum((y[k, !o] - updated[k, !o])^2 + 1 / beta)
          )
        }
      }
      beta <- sum(weights) * length(gaussian) / expected
    }
  }
  list(
    prototypes = values, beta = beta, responsibilities = r,
    log_likelihood = log_likelihoods, betas = betas
  )
}

#' Logarithms of the densities of coded observations at the latent points
#' of a generalised GTM, observation by observation from its prototypes
#' @noRd
naive_mixed_densities <- function(map, coded) {
  indicators <- unlist(map$multinomial, use.names = FALSE)
  gaussian <- setdiff(seq_len(ncol(coded)), indicators)
  t(vapply(seq_len(nrow(coded)), function(i) {
    o <- gaussian[!is.na(coded[i, gaussian])]
    levels <- indicators[which(coded[i, indicators] == 1)]
    vapply(seq_len(nrow(map$prototypes)), function(k) {
      sum(dnorm(coded[i, o], map$prototypes[k, o], 1 / sqrt(map$beta),
        log = TRUE
      )) + sum(log(map$prototypes[k, levels]))
    }, double(1))
  }, double(nrow(map$prototypes))))
}
