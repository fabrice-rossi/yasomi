## Generalised GTM (#227): the GTM of numerical variables and factors of
## Randrianandrasana, Mumtaz and Nabney (2015), after the latent trait model
## of Kabán and Girolami (2001). The numerical variables keep their Gaussian
## noise, and each factor has a multinomial distribution, whose
## probabilities are the softmax of a mapping of the latent space. The M
## step of the factors does not use the gradient steps of the papers, whose
## learning rate must be chosen, but the bound of the Hessian of Böhning
## (1992): each step solves a linear system, and the penalised
## log-likelihood cannot decrease.
##
## The prototypes of such a GTM hold the means of the numerical variables
## and the probabilities of the levels, in the columns of the indicators
## (coded 0 or 1, see `new_coding()`). The map keeps `multinomial`, the
## columns of each factor, which the functions shared with the other maps
## test by `is_multinomial()`:
## - the squared distance between an observation and a prototype is the
##   deviance of the model, minus 2 / beta times the logarithm of the density
##   of the observation at the latent point, up to a constant
##   (`mixed_distances()`). The best matching unit is then the most probable
##   one, as for the Gaussian GTM;
## - the magnification factors and the distances between neighbouring
##   latent points follow the Fisher information of the model, through the
##   embedding of `metric_prototypes()`;
## - the model defines no distance between distant prototypes nor between
##   two observations: what needs one is refused by `check_model_metric()`
##   until it has a definition that follows from the likelihood (#248,
##   #249).

#' Whether a GTM has factors with multinomial distributions
#'
#' @param object a fitted map.
#' @returns `TRUE` for a generalised GTM, fitted with `factors =
#'   "multinomial"` to data with factors.
#' @noRd
is_multinomial <- function(object) {
  !is.null(object$multinomial)
}

#' Refuse what needs a distance that a generalised GTM does not define
#'
#' The model of a GTM with multinomial factors gives the deviance of an
#' observation at a latent point, and a metric between neighbouring latent
#' points, its Fisher information (see `metric_prototypes()`). It gives no
#' distance between distant prototypes nor between two observations, and
#' what needs one is refused (decision of the user, 2026-12-25, #248 and
#' #249): a refusal can be lifted without changing a result.
#'
#' @param object a fitted map.
#' @param what what was asked, the subject of the message with its verb
#'   (`"Super-clusters need"`), in the markup of cli.
#' @param needs the distances needed, between distant `"prototypes"` or
#'   between `"observations"`.
#' @param call the environment of the call, for the error message.
#' @returns `object`, invisibly; an error of class
#'   `"yasomi_error_unsupported"` for a GTM with multinomial factors.
#' @noRd
check_model_metric <- function(object, what,
                               needs = c("prototypes", "observations"),
                               call = rlang::caller_env()) {
  if (!is_multinomial(object)) {
    return(invisible(object))
  }
  needs <- match.arg(needs)
  ## `what` is pasted into the message, so that cli reads its markup
  details <- if (needs == "prototypes") {
    c(paste(what, "distances between distant prototypes"),
      "x" = "The model of a GTM with multinomial factors defines distances
        between neighbouring latent points only.",
      "i" = "A GTM of coded factors compares its prototypes, e.g.
        {.code gtm_model(factors = \"balanced\")}."
    )
  } else {
    c(paste(what, "distances between observations"),
      "x" = "The model of a GTM with multinomial factors defines no
        distance between two observations.",
      "i" = "A GTM of coded factors compares the observations, e.g.
        {.code gtm_model(factors = \"balanced\")}."
    )
  }
  cli::cli_abort(details, class = "yasomi_error_unsupported", call = call)
}

#' Columns of the factors with multinomial distributions of a coding
#'
#' @param coding the coding of the variables of a fit, or `NULL`.
#' @returns A list with the columns of the indicators of each factor, named
#'   by the factors, when the coding is that of a generalised GTM (`factors
#'   = "multinomial"`); an empty list otherwise.
#' @noRd
multinomial_columns <- function(coding) {
  if (!identical(coding$factors, "multinomial")) {
    return(list())
  }
  kinds <- vapply(coding$variables, `[[`, "", "kind")
  names <- vapply(coding$variables, `[[`, "", "name")
  stats::setNames(indicator_columns(coding), names[kinds == "factor"])
}

#' Probabilities of the levels from rows of logits
#'
#' @param logits a matrix, one row per distribution and one column per
#'   level.
#' @returns The softmax of each row (`softmax()`) or its logarithm
#'   (`log_softmax()`), computed from the logits minus their largest value.
#' @noRd
softmax <- function(logits) {
  exp(log_softmax(logits))
}

#' @rdname softmax
#' @noRd
log_softmax <- function(logits) {
  largest <- logits[cbind(
    seq_len(nrow(logits)), max.col(logits, ties.method = "first")
  )]
  logits <- logits - largest
  logits - log(rowSums(exp(logits)))
}

#' Columns of the numerical variables of a generalised GTM
#'
#' @param factors the columns of the indicators of each factor.
#' @param columns the number of columns.
#' @returns The indices of the other columns.
#' @noRd
gaussian_columns <- function(factors, columns) {
  setdiff(seq_len(columns), unlist(factors, use.names = FALSE))
}

#' Squared distances between observations and the prototypes of a
#' generalised GTM
#'
#' @param data the coded observations: numerical variables, scaled as those
#'   of the map, and indicators of the levels; missing values are left out.
#' @param prototypes the prototypes: means and probabilities of the levels.
#' @param factors the columns of the indicators of each factor.
#' @param beta the inverse of the variance of the Gaussian noise.
#' @param nu `NULL` for Gaussian noise, or the degrees of freedom of the
#'   Student distributions of the numerical variables.
#' @returns A matrix (observations x units): the squared Euclidean distance
#'   on the numerical variables, plus 2 / beta times minus the logarithm of
#'   the probabilities of the levels of the observation. It is minus 2 /
#'   beta times the logarithm of the density of the observation at each
#'   latent point, up to a constant that depends on the observation only.
#'   With Student noise, the squared Euclidean distance is replaced by
#'   `student_deviance()`, so that the matrix keeps this meaning.
#' @noRd
mixed_distances <- function(data, prototypes, factors, beta, nu = NULL) {
  parts <- mixed_parts(data, prototypes, factors)
  squared <- parts$squared
  if (!is.null(nu)) {
    squared <- student_deviance(
      squared, beta, observed_dimension(data, factors), nu
    )
  }
  squared - 2 / beta * parts$log_levels
}

#' Parts of the density of observations under a generalised GTM
#'
#' @inheritParams mixed_distances
#' @returns A list of two matrices (observations x units): `squared`, the
#'   squared Euclidean distances on the numerical variables observed, and
#'   `log_levels`, the logarithms of the probabilities of the levels of the
#'   factors observed.
#' @noRd
mixed_parts <- function(data, prototypes, factors) {
  indicators <- unlist(factors, use.names = FALSE)
  gaussian <- gaussian_columns(factors, ncol(prototypes))
  squared <- matrix(0, nrow(data), nrow(prototypes))
  if (length(gaussian) > 0L) {
    squared <- t(cross_distances(
      prototypes[, gaussian, drop = FALSE], data[, gaussian, drop = FALSE]
    ))^2
  }
  levels <- data[, indicators, drop = FALSE]
  levels[is.na(levels)] <- 0
  ## a probability rounded to zero keeps a finite logarithm
  log_probabilities <- log(pmax(
    prototypes[, indicators, drop = FALSE], .Machine$double.xmin
  ))
  list(
    squared = squared, log_levels = tcrossprod(levels, log_probabilities)
  )
}

#' Squared distances between coded observations and the prototypes of a
#' map of vector data
#'
#' @param object a fitted map of vector data.
#' @param data the coded observations, scaled as those of the map.
#' @returns A matrix (observations x units): the squared Euclidean
#'   distances, for a generalised GTM those of `mixed_distances()`, and for
#'   a GTM with saliencies those of `saliency_distances()`.
#' @noRd
vector_distances <- function(object, data) {
  if (is_multinomial(object)) {
    return(mixed_distances(
      data, object$prototypes, object$multinomial, object$beta, object$nu
    ))
  }
  if (is_saliency(object)) {
    return(saliency_distances(object, data))
  }
  t(cross_distances(object$prototypes, data))^2
}

#' Best matching units of coded observations
#'
#' @param object a fitted map of vector data.
#' @param data the coded observations, scaled as those of the map.
#' @returns The index of the closest prototype of each observation; for a
#'   generalised GTM or a GTM with saliencies, its most probable unit (see
#'   `mixed_distances()` and `saliency_distances()`), the first one in case
#'   of ties.
#' @noRd
vector_units <- function(object, data) {
  if (model_distances(object)) {
    return(as.double(max.col(-vector_distances(object, data), "first")))
  }
  bmu(object$prototypes, data)$clusters
}

#' Numbers of numerical variables observed in observations
#'
#' @param data the coded observations.
#' @param factors the columns of the indicators of each factor.
#' @returns The number of numerical variables observed in each observation,
#'   the dimension of its Gaussian density.
#' @noRd
observed_dimension <- function(data, factors) {
  gaussian <- gaussian_columns(factors, ncol(data))
  rowSums(!is.na(data[, gaussian, drop = FALSE]))
}

#' Responsibilities and log-likelihood under a generalised GTM
#'
#' @param object a fitted generalised GTM.
#' @param data the coded observations, scaled as those of the map.
#' @returns The list of `distance_posterior()`, from the distances of
#'   `mixed_distances()`: the numerical variables and the factors observed
#'   in each observation.
#' @noRd
mixed_posterior <- function(object, data) {
  factors <- object$multinomial
  units <- nrow(object$prototypes)
  dimension <- observed_dimension(data, factors)
  nu <- object$nu
  parts <- lapply(observation_blocks(nrow(data), units), function(block) {
    rows <- data[block, , drop = FALSE]
    if (is.null(nu)) {
      distances <- mixed_distances(
        rows, object$prototypes, factors, object$beta
      )
      return(
        distance_posterior(distances, object$beta, dimension[block], units)
      )
    }
    ## Student noise: the density of the numerical variables is not a
    ## function of the sum of both parts
    densities <- mixed_parts(rows, object$prototypes, factors)
    distance_posterior(
      densities$squared, object$beta, dimension[block], units, nu,
      densities$log_levels
    )
  })
  responsibilities <- do.call(rbind, lapply(parts, `[[`, "responsibilities"))
  dimnames(responsibilities) <- list(
    rownames(data), as.character(seq_len(units))
  )
  list(
    responsibilities = responsibilities,
    log_likelihood = unlist(lapply(parts, `[[`, "log_likelihood"))
  )
}

#' Prototypes of a generalised GTM in the geometry of its model
#'
#' @param object a fitted map.
#' @returns For a generalised GTM, its prototypes with the probabilities of
#'   the levels replaced by twice their square roots over the square root
#'   of beta: the squared Euclidean distance between two such rows
#'   approximates the distance of the Fisher information of the model
#'   between the two distributions, in the units of the numerical
#'   variables (the squared distance of the means, plus 4 / beta times the
#'   squared Hellinger distances of the factors). With Student noise,
#'   beta is the precision of `noise_precision()`. For a GTM with
#'   saliencies, its prototypes scaled by `saliency_scales()`. The
#'   prototypes of any other map, unchanged.
#' @noRd
metric_prototypes <- function(object) {
  prototypes <- object$prototypes
  if (is_saliency(object)) {
    return(sweep(prototypes, 2, saliency_scales(object), "*"))
  }
  if (is_multinomial(object)) {
    indicators <- unlist(object$multinomial, use.names = FALSE)
    prototypes[, indicators] <- 2 / sqrt(noise_precision(object)) *
      sqrt(prototypes[, indicators])
  }
  prototypes
}

#' Apply the links of a generalised GTM to values of its mapping
#'
#' @param values a matrix in the columns of the map: the linear mapping
#'   at points of the latent space.
#' @param factors the columns of the indicators of each factor, or `NULL`.
#' @returns `values`, the logits of each factor replaced by the
#'   probabilities of its levels.
#' @noRd
apply_links <- function(values, factors) {
  for (columns in factors) {
    values[, columns] <- softmax(values[, columns, drop = FALSE])
  }
  values
}

#' Derivatives of the mapping of a generalised GTM in its geometry
#'
#' @param derivatives the derivatives of the linear mapping along a
#'   direction (points x columns).
#' @param values the mapping at the points, links applied (see
#'   `apply_links()`).
#' @param factors the columns of the indicators of each factor.
#' @param beta the inverse of the variance of the Gaussian noise.
#' @returns The derivatives of the rows of `metric_prototypes()`: those of
#'   the means, unchanged, and for each factor the derivatives of twice the
#'   square roots of the probabilities over the square root of beta. Their
#'   squared norm is the Fisher information of the model along the
#'   direction, divided by beta.
#' @noRd
metric_derivatives <- function(derivatives, values, factors, beta) {
  for (columns in factors) {
    probabilities <- values[, columns, drop = FALSE]
    logits <- derivatives[, columns, drop = FALSE]
    centred <- logits - rowSums(probabilities * logits)
    derivatives[, columns] <- sqrt(probabilities) * centred / sqrt(beta)
  }
  derivatives
}

#' Number of free parameters of a generalised GTM
#'
#' @param object a fitted generalised GTM.
#' @returns The number of weights of the mapping, a factor counting for its
#'   levels minus one (the probabilities sum to one), plus one for the
#'   variance of the noise when the map has numerical variables.
#' @noRd
mixed_parameters <- function(object) {
  factors <- object$multinomial
  gaussian <- length(gaussian_columns(factors, ncol(object$mapping)))
  free <- gaussian + sum(lengths(factors) - 1L)
  nrow(object$mapping) * free + (gaussian > 0L)
}

#' The space of numerical variables and factors for the EM algorithm
#'
#' The operations of `gtm_em()` on the coded data of a generalised GTM.
#' The weights of the mapping give the means of the numerical variables,
#' centred on those of the data as in `vector_space()`, and the logits of
#' the levels of each factor, centred on the logarithms of the proportions
#' of its levels: a mapping of weights zero is the model of independent
#' variables, and the prior of the weights shrinks the mapping towards it.
#'
#' @param data the coded data: numerical variables and indicators of the
#'   levels, possibly with missing values.
#' @param weights the weights of the observations, or `NULL`.
#' @param factors the columns of the indicators of each factor.
#' @param steps the number of steps of the bound of Böhning in each M step.
#' @returns A list as that of `vector_space()`, whose `dimension` is the
#'   number of numerical variables and whose `targets()` and `residuals()`
#'   are those of the numerical variables, plus `complete()`, which
#'   completes the weights of the numerical variables solved by `gtm_em()`
#'   with those of the factors (see `multinomial_steps()`).
#' @noRd
mixed_space <- function(data, weights, factors, steps = 10L) {
  if (is.null(weights)) {
    weights <- rep(1, nrow(data))
  }
  indicators <- unlist(factors, use.names = FALSE)
  gaussian <- gaussian_columns(factors, ncol(data))
  values <- data[, gaussian, drop = FALSE]
  centre <- data_scaling(values, weights, "centre")$centre
  centred <- sweep(values, 2, centre)
  observed <- if (anyNA(centred)) !is.na(centred)
  centred[is.na(centred)] <- 0
  ## the indicators of a missing factor are zero: it counts for no level
  levels <- data[, indicators, drop = FALSE]
  seen <- if (anyNA(levels)) !is.na(levels)
  levels[is.na(levels)] <- 0
  ## what the weights of the constant add: the means and the logarithms of
  ## the proportions of the levels, a level without weight counting for
  ## half an observation
  shift <- double(ncol(data))
  shift[gaussian] <- centre
  for (columns in factors) {
    present <- levels[, match(columns, indicators), drop = FALSE]
    counts <- pmax(colSums(weights * present), 0.5)
    shift[columns] <- log(counts / sum(counts))
  }
  last_row <- function(mapping, shift) {
    mapping[nrow(mapping), ] <- mapping[nrow(mapping), ] + shift
    mapping
  }
  log_probabilities <- function(current) {
    logits <- sweep(current, 2, shift, "+")
    for (columns in factors) {
      logits[, columns] <- log_softmax(logits[, columns, drop = FALSE])
    }
    logits[, indicators, drop = FALSE]
  }
  list(
    total = sum(weights),
    weights = weights,
    dimension = length(gaussian),
    centre_prototypes = function(prototypes) {
      for (columns in factors) {
        ## proportions away from 0 and 1, then centred logits
        proportions <- pmax(prototypes[, columns, drop = FALSE], 0.01)
        logits <- sweep(
          log(proportions / rowSums(proportions)), 2, shift[columns]
        )
        prototypes[, columns] <- logits - rowMeans(logits)
      }
      prototypes[, gaussian] <- sweep(
        prototypes[, gaussian, drop = FALSE], 2, centre
      )
      prototypes
    },
    uncentre_mapping = function(mapping) last_row(mapping, shift),
    centre_mapping = function(mapping) last_row(mapping, -shift),
    restore_mapping = function(mapping) {
      mapping <- last_row(mapping, shift)
      dimnames(mapping) <- list(NULL, colnames(data))
      mapping
    },
    steps = function(prototypes, grid) {
      pairs <- neighbour_pairs(grid)
      steps <- prototypes[pairs[, 1], gaussian, drop = FALSE] -
        prototypes[pairs[, 2], gaussian, drop = FALSE]
      rowSums(steps^2)
    },
    expectation = function(current, beta, nu = NULL) {
      mixed_expectation(
        centred, observed, levels, seen,
        current[, gaussian, drop = FALSE], log_probabilities(current),
        beta, weights, nu
      )
    },
    penalty = function(mapping) sum(mapping^2),
    prototypes = function(current) {
      prototypes <- apply_links(sweep(current, 2, shift, "+"), factors)
      dimnames(prototypes) <- list(NULL, colnames(data))
      prototypes
    },
    assign = function(prototypes, expectation) {
      list(clusters = expectation$units, error = expectation$error)
    },
    targets = function(expectation, current) {
      expectation$rt +
        missing_part(expectation) * current[, gaussian, drop = FALSE]
    },
    residuals = function(expectation, current, updated, beta) {
      gaussian_residuals(
        expectation, current[, gaussian, drop = FALSE],
        updated[, gaussian, drop = FALSE], beta
      )
    },
    complete = function(solved, mapping, phi, expectation, regularisation) {
      mapping[, gaussian] <- solved
      for (columns in factors) {
        positions <- match(columns, indicators)
        totals <- if (is.null(seen)) {
          expectation$responsibilities
        } else {
          expectation$seen[, positions[1]]
        }
        mapping[, columns] <- multinomial_steps(
          phi, mapping[, columns, drop = FALSE],
          expectation$counts[, positions, drop = FALSE], totals,
          shift[columns], regularisation, steps
        )
      }
      mapping
    },
    history = function(history) {
      array(unlist(history), c(dim(history[[1]]), length(history)),
        dimnames = list(NULL, colnames(data), NULL)
      )
    }
  )
}

#' M step of the factors of a generalised GTM
#'
#' The Hessian of minus the expected log-likelihood of a factor in the
#' weights of its logits is at most half the Gram matrix of the basis
#' functions weighted by the responsibilities (Böhning, 1992). Each step
#' maximises the quadratic function that this bound puts under the
#' penalised expected log-likelihood, which it therefore cannot decrease.
#'
#' @param phi the values of the basis functions at the latent points.
#' @param weights the weights of the logits of the levels (basis functions
#'   x levels), each row summing to zero.
#' @param counts the expected numbers of observations of each level at each
#'   latent point (units x levels).
#' @param totals their sums over the levels: the responsibilities of the
#'   observations whose factor is observed, summed for each unit.
#' @param offsets the logarithms of the proportions of the levels, added to
#'   the logits.
#' @param ridge the precision of the prior of the weights.
#' @param steps the number of steps.
#' @returns The updated weights; their rows still sum to zero.
#' @noRd
multinomial_steps <- function(phi, weights, counts, totals, offsets, ridge,
                              steps) {
  gram <- crossprod(phi, phi * totals) / 2
  for (step in seq_len(steps)) {
    probabilities <- softmax(sweep(phi %*% weights, 2, offsets, "+"))
    gradient <- crossprod(phi, counts - totals * probabilities) -
      ridge * weights
    weights <- weights + solve_regularised(gram, gradient, ridge)
  }
  weights
}

#' E step of the generalised GTM
#'
#' @param centred the centred numerical variables, missing values replaced
#'   by zeros.
#' @param observed `NULL` without missing values, otherwise the logical
#'   matrix of the observed values.
#' @param levels the indicators of the levels, those of a missing factor
#'   being zero.
#' @param seen `NULL` when no factor is missing, otherwise the logical
#'   matrix of the indicators of the observed factors.
#' @param means the centred means of the numerical variables at the latent
#'   points.
#' @param log_probabilities the logarithms of the probabilities of the
#'   levels at the latent points (units x indicators).
#' @param beta the inverse of the variance of the Gaussians.
#' @param weights the weights of the observations.
#' @param nu `NULL` for Gaussian noise, or the degrees of freedom of the
#'   Student distributions of the numerical variables.
#' @returns A list with the sums of `gtm_expectation()` for the numerical
#'   variables (`g`, `rt`, `gd`, `sum_squares`, and with Student noise
#'   `plain`, `robust_weights` and `nu_sum`), `responsibilities`, the
#'   weighted sums of the responsibilities of each unit, `counts`, the
#'   expected numbers of observations of each level at each latent point
#'   (units x indicators), `seen`, when factors are missing, the sums of
#'   the responsibilities of the observations in which each indicator is
#'   observed, `log_likelihood`, the weighted log-likelihood of the data,
#'   `units`, the most probable latent point of each observation, and
#'   `error`, the weighted mean of the squared distances between the
#'   observations and the prototypes of these units (see
#'   `mixed_distances()`).
#' @noRd
mixed_expectation <- function(centred, observed, levels, seen, means,
                              log_probabilities, beta, weights, nu = NULL) {
  units <- nrow(means)
  n <- nrow(centred)
  g <- double(units)
  rt <- matrix(0, units, ncol(centred))
  gd <- if (!is.null(observed)) rt
  counts <- matrix(0, units, ncol(levels))
  seen_sums <- if (!is.null(seen)) counts
  assigned <- double(n)
  closest <- double(n)
  log_likelihood <- 0
  squares <- means^2
  student <- !is.null(nu)
  responsibilities <- g
  plain <- if (student && !is.null(observed)) list(g = g, gd = gd)
  robust_weights <- if (student) double(n)
  nu_sum <- 0
  sum_squares <- 0
  for (block in observation_blocks(n, units)) {
    data <- centred[block, , drop = FALSE]
    if (is.null(observed)) {
      distances <- outer(rowSums(data^2), rowSums(squares), "+")
      dimension <- ncol(data)
    } else {
      mask <- observed[block, , drop = FALSE] * 1
      distances <- rowSums(data^2) + tcrossprod(mask, squares)
      dimension <- rowSums(mask)
    }
    log_levels <- tcrossprod(levels[block, , drop = FALSE], log_probabilities)
    if (student) {
      distances <- pmax(distances - 2 * tcrossprod(data, means), 0)
      posterior <- distance_posterior(
        distances, beta, dimension, units, nu, log_levels
      )
      distances <- student_deviance(distances, beta, dimension, nu) -
        2 / beta * log_levels
    } else {
      distances <- distances - 2 * tcrossprod(data, means) -
        2 / beta * log_levels
      posterior <- distance_posterior(distances, beta, dimension, units)
    }
    best <- max.col(posterior$responsibilities, ties.method = "first")
    assigned[block] <- best
    closest[block] <- pmax(distances[cbind(seq_along(block), best)], 0)
    weighted <- posterior$responsibilities * weights[block]
    responsibilities <- responsibilities + colSums(weighted)
    counts <- counts + crossprod(weighted, levels[block, , drop = FALSE])
    if (!is.null(seen)) {
      seen_sums <- seen_sums +
        crossprod(weighted, seen[block, , drop = FALSE] * 1)
    }
    if (student) {
      if (!is.null(plain)) {
        plain$g <- plain$g + colSums(weighted)
        plain$gd <- plain$gd + crossprod(weighted, mask)
      }
      sums <- student_sums(posterior, weights[block], nu, dimension)
      weighted <- sums$weighted
      robust_weights[block] <- sums$observations
      nu_sum <- nu_sum + sums$nu_sum
      sum_squares <- sum_squares + sum(rowSums(weighted) * rowSums(data^2))
    }
    g <- g + colSums(weighted)
    rt <- rt + crossprod(weighted, data)
    if (!is.null(observed)) {
      gd <- gd + crossprod(weighted, mask)
    }
    log_likelihood <- log_likelihood +
      sum(weights[block] * posterior$log_likelihood)
  }
  if (!student) {
    sum_squares <- sum(weights * rowSums(centred^2))
  }
  list(
    g = g, rt = rt, gd = gd, counts = counts, seen = seen_sums,
    responsibilities = responsibilities, sum_squares = sum_squares,
    log_likelihood = log_likelihood, units = assigned,
    error = sum(weights * closest) / sum(weights), plain = plain,
    robust_weights = robust_weights, nu_sum = nu_sum
  )
}

#' Warn that a GTM of factors alone is a latent trait model
#'
#' Without numerical variables, the generalised GTM is the latent trait
#' model of Kabán and Girolami (2001) with one draw per factor: it has no
#' Gaussian noise, and the `beta` of the map stays at 1 by convention
#' (decision of the user, 2026-12-25; a latent trait model of its own is
#' #250). rlang gives the warning once every eight hours in a session.
#'
#' @returns Nothing: called for its warning, of class
#'   `"yasomi_warning_latent_trait"`.
#' @noRd
warn_latent_trait <- function() {
  cli::cli_warn(
    c("A GTM of factors alone is a latent trait model",
      "i" = "It has no Gaussian noise: its {.field beta} is 1 by convention
        and measures nothing."
    ),
    class = "yasomi_warning_latent_trait",
    .frequency = "regularly", .frequency_id = "yasomi_latent_trait"
  )
}

#' Fit a generalised GTM to coded numerical variables and factors
#'
#' @param model the GTM specification.
#' @param data the coded and scaled data (see `gtm_fit_vectors()`).
#' @param weights the weights of the observations, or `NULL`.
#' @param factors the columns of the indicators of each factor.
#' @param keep_history whether to keep the prototypes of each iteration.
#' @param call the environment of the call, for the error messages.
#' @returns The list of `gtm_em()`. Without numerical variables, the model
#'   has no Gaussian noise and `beta` stays at 1.
#' @noRd
gtm_fit_mixed <- function(model, data, weights, factors, keep_history,
                          call) {
  gaussian <- gaussian_columns(factors, ncol(data))
  if (length(gaussian) == 0L && !is.null(model$robust)) {
    cli::cli_abort(
      c("The robust noise of a GTM is that of its numerical variables",
        "x" = "{.arg data} holds factors only, which have multinomial
          distributions.",
        "i" = "Use {.code robust = FALSE} in {.fn gtm_model}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  ## a robust GTM starts from the observations weighted by a first
  ## Student fit of their numerical variables (see
  ## `robust_start_weights()`)
  values <- data[, gaussian, drop = FALSE]
  start_weights <- robust_start_weights(
    model$robust, vector_centre_distances(values), weights,
    rowSums(!is.na(values)), nrow(data)
  )
  prototypes <- compute_init(model$init, data, model$grid, start_weights,
    call = call
  )$prototypes
  phi <- latent_basis(model)$phi
  space <- mixed_space(data, weights, factors)
  if (length(gaussian) == 0L) {
    warn_latent_trait()
    mapping <- solve_regularised(
      crossprod(phi), crossprod(phi, space$centre_prototypes(prototypes)),
      model$regularisation
    )
    start <- list(mapping = space$uncentre_mapping(mapping), beta = 1)
  } else {
    sdev <- weighted_pca(fill_missing_means(values, weights), weights)$sdev
    start <- gtm_start(space, model, phi, prototypes, sdev)
  }
  gtm_em(space, model, phi, start$mapping, start$beta, keep_history)
}
