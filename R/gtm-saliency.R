#' Saliency of the variables of a generative topographic mapping
#'
#' A GTM gives every variable the same role and the same noise. With
#' `gtm_saliency()`, each variable has a noise variance of its own and a
#' *saliency*: the probability that its values are related to the map. A
#' variable unrelated to the others, such as pure noise, gets a saliency
#' close to 0 and no longer shapes the map. The model is the feature
#' saliency of Law, Figueiredo and Jain (2004), applied to the GTM by
#' Maniyar and Nabney (2006) and by Vellido (2006).
#'
#' @details
#' Given a latent point, the variables are independent, and the density of
#' a variable is a mixture of two distributions:
#' \deqn{\rho\, N(x; y, \sigma^2) + (1 - \rho)\, N(x; \mu, s^2)}{rho N(x; y,
#' sigma^2) + (1 - rho) N(x; mu, s^2)}
#' The first one is *relevant*: a Gaussian centred on the mapping \eqn{y}
#' of the latent point, with a variance \eqn{\sigma^2}{sigma^2} of its own
#' (the noise of a GTM has otherwise the same variance for all the
#' variables). The second one is *common* to all the latent points: the
#' Gaussian with the mean \eqn{\mu}{mu} and the variance \eqn{s^2} of all
#' the observations of the variable, which does not depend on the map. The
#' saliency \eqn{\rho}{rho} is the weight of the relevant distribution. The
#' EM algorithm estimates the saliencies and the variances with the
#' mapping.
#'
#' The mixture applies observation by observation: the saliency of a
#' variable is also the share of the observations whose value the map
#' explains. A variable related to the map for a part of the observations
#' only has an intermediate saliency, and a small variance
#' \eqn{\sigma^2}{sigma^2}: read both.
#'
#' The variables are those of the user: the columns of a term of a formula
#' share one saliency, and are relevant or common together. Missing values
#' are left out of the densities.
#'
#' @section Estimation:
#' With `penalty = FALSE`, the saliencies are the maximum likelihood
#' estimates of Maniyar and Nabney. They do not tell a noise variable from
#' the others reliably: the mapping can fit a noise variable a little, and
#' when it does not, both distributions are the same and the likelihood
#' does not depend on the saliency. With `penalty = TRUE` (default), their
#' update is that of Law, Figueiredo and Jain, derived from the minimum
#' message length: for a variable whose relevant distributions hold the
#' total weight \eqn{U} of the \eqn{N} observations,
#' \deqn{\rho = \frac{\max(U - P / 2, 0)}{\max(U - P / 2, 0) + N -
#' U}}{rho = max(U - P / 2, 0) / (max(U - P / 2, 0) + N - U)}
#' where \eqn{P} is the number of parameters of the relevant
#' distributions: for each column of the variable, the weights of the
#' basis functions and the variance. A saliency can then be exactly 0.
#' Mumtaz et al. (2015) count two parameters for each latent point, which
#' suits a mixture of free components, not the latent points of a GTM:
#' with a fine grid, this count exceeds the number of observations.
#'
#' The likelihood of the published models is unbounded, and yasomi departs
#' from them in two ways. Their common distributions are estimated, and
#' settle on tied values with a variance close to zero, such as a rate at
#' 100% for many observations: those of yasomi are fixed. Their variances
#' \eqn{\sigma^2}{sigma^2} are free, and a relevant distribution can shrink
#' around a few observations: those of yasomi have a prior, an inverse
#' gamma distribution that counts for `prior` observations at the variance
#' \eqn{s^2} of the variable. With `prior = 0`, the variances are only
#' kept above a millionth of \eqn{s^2}.
#'
#' @section Given saliencies:
#' `saliency` gives saliencies that the training keeps. With `saliency =
#' 1`, every variable is relevant and the model is a GTM with a variance
#' per variable: the map then follows the variables that it explains well
#' more than the others, and the share of the variance of a variable that
#' it explains is one minus the ratio of the `variances` of the fitted map
#' to the variances of its `common` distributions, which
#' `autoplot(type = "saliency")` draws. A variable of saliency 0 stays in
#' the data and does not shape the map.
#'
#' @section What a saliency says:
#' A saliency compares two descriptions of the values of a variable, and
#' is high when the relevant one is better, whatever the reason:
#'
#' - a variable unrelated to the others gets a saliency close to 0 when
#'   its distribution is close to a Gaussian. With two modes, or with many
#'   tied values, the relevant distributions describe it better than a
#'   single Gaussian without any relation to the map, and its saliency is
#'   intermediate;
#' - a map of two dimensions can always follow two variables: the
#'   saliencies of data made of noise only are not all 0;
#' - a variable that the map explains for a part of the observations only
#'   has an intermediate saliency, as do skewed variables: a low saliency
#'   is not a proof that a variable is noise.
#'
#' The variances help: the map explains little of a variable whose
#' variance \eqn{\sigma^2}{sigma^2} is close to the variance of its common
#' distribution. With `saliency = 1`, this share does not depend on the
#' shape of the distribution of an unrelated variable, whose mapping is
#' flat: compare both displays. The map of the variables kept is in any
#' case better fitted again without the others, by a GTM without
#' saliencies: with them, the map is less faithful to the distances
#' between the observations.
#'
#' @section The fitted map:
#' The fitted map has the components `saliency` (one value per variable),
#' `variances` (the variance of the relevant distribution of each column),
#' `common` (the mean and the variance of the common distribution of each
#' column) and `saliency_history` (the saliencies at each iteration). The
#' variances are in the units of the scaled data, as the prototypes of the
#' map. Its `beta` is the inverse of the mean of the variances, weighted by
#' the saliencies. The prototypes of a variable of saliency 0 are the mean
#' of its common distribution: the map says nothing else about it.
#'
#' The other outputs follow the model. The responsibilities, the
#' log-likelihood and the posterior means are those of the mixtures. The
#' best matching unit of an observation is its most probable latent point,
#' and its squared distance to a prototype is its deviance divided by
#' `beta`: twice the logarithm of the ratio of its density at a prototype
#' equal to it to its density at the prototype, so that a variable of
#' saliency 0 does not count. The distances between prototypes and the
#' magnification factors weight each column by its saliency over its
#' variance, the Fisher information of the model when the origin of each
#' value is known.
#'
#' The saliency applies to numerical variables with Gaussian noise: it is
#' not available with a robust noise, dissimilarities, kernels or
#' principal coordinates, nor with factors, whose indicators are tied
#' values on which the variances shrink.
#'
#' @param saliency `NULL` (default) to estimate the saliencies, or the
#'   saliencies to keep: a number between 0 and 1 for all the variables,
#'   or one number per variable, in their order or with their names.
#' @param penalty whether the update of the saliencies is penalised by the
#'   number of parameters of the relevant distributions (`TRUE`, default)
#'   or is the maximum likelihood one (`FALSE`). Unused with given
#'   saliencies.
#' @param prior the number of observations that the prior of each variance
#'   counts for, 0 for no prior.
#' @returns An object of class `"gtm_saliency"`, a list with components
#'   `saliency`, `penalty` and `prior`.
#' @references Law, M. H. C., Figueiredo, M. A. T. and Jain, A. K. (2004)
#'   Simultaneous feature selection and clustering using mixture models,
#'   *IEEE Transactions on Pattern Analysis and Machine Intelligence*,
#'   26(9), 1154--1166. \doi{10.1109/TPAMI.2004.71}
#'
#'   Maniyar, D. M. and Nabney, I. T. (2006) Data visualization with
#'   simultaneous feature selection, *IEEE Symposium on Computational
#'   Intelligence in Bioinformatics and Computational Biology*.
#'   \doi{10.1109/CIBCB.2006.330985}
#'
#'   Vellido, A. (2006) Assessment of an unsupervised feature selection
#'   method for generative topographic mapping, *ICANN 2006*, Lecture
#'   Notes in Computer Science 4132, 361--370. \doi{10.1007/11840930_37}
#'
#'   Mumtaz, S., Randrianandrasana, M. F., Bassi, G. and Nabney, I. T.
#'   (2015) Visualisation of heterogeneous data with simultaneous feature
#'   saliency using generalised generative topographic mapping, *Workshop
#'   New Challenges in Neural Computation*.
#' @seealso [som_adaptive()] for the adaptive and sparse weights of the
#'   variables of a self-organising map.
#' @family GTM
#' @examples
#' gtm_saliency()
#' # two noise variables beside the measurements of the flowers
#' set.seed(42)
#' X <- scale(cbind(iris[1:4], noise1 = rnorm(150), noise2 = rnorm(150)))
#' model <- gtm_model(som_grid(14, 10), saliency = TRUE)
#' map <- fit(model, X)
#' round(map$saliency, 2)
#' # a variance per variable, and the share of each one that the map
#' # explains
#' model <- gtm_model(som_grid(14, 10), saliency = gtm_saliency(1))
#' map <- fit(model, X)
#' round(1 - map$variances / map$common$variance, 2)
#' @export
gtm_saliency <- function(saliency = NULL, penalty = TRUE, prior = 1) {
  if (!is.null(saliency)) {
    valid <- is.numeric(saliency) && length(saliency) > 0L &&
      !anyNA(saliency) && all(saliency >= 0 & saliency <= 1) &&
      any(saliency > 0)
    if (!valid) {
      cli::cli_abort(
        c("{.arg saliency} must be {.code NULL} or numbers between 0 and 1,
           one of them at least positive",
          "x" = "It is {.obj_type_friendly {saliency}}."
        )
      )
    }
  }
  check_flag(penalty)
  check_number(prior)
  structure(
    list(saliency = saliency, penalty = penalty, prior = prior),
    class = "gtm_saliency"
  )
}

#' @export
format.gtm_saliency <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_text("Saliency of the variables: {saliency_description(x)}.")
  })
}

#' @export
print.gtm_saliency <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Describe the estimation of the saliencies of a GTM
#'
#' @param saliency an object of class `"gtm_saliency"`.
#' @returns A character string.
#' @noRd
saliency_description <- function(saliency) {
  if (!is.null(saliency$saliency)) {
    "given"
  } else if (saliency$penalty) {
    "penalised estimates"
  } else {
    "maximum likelihood estimates"
  }
}

#' Describe the saliencies of a fitted GTM with cli
#'
#' Emits cli list items, in a `cli::cli_format_method()` context.
#'
#' @param saliency the saliencies of the variables.
#' @param variances the variances of the noise of the columns.
#' @returns The value of the last cli call, used for its side effect.
#' @noRd
saliency_fit_items <- function(saliency, variances) {
  # nolint start: object_usage_linter. Used in a cli message.
  spread <- signif(range(variances), 4)
  salient <- signif(range(saliency), 3)
  variables <- length(saliency)
  left <- sum(saliency == 0)
  # nolint end
  cli::cli_li("Variances of the Gaussians: one per variable, from
               {.val {spread[1]}} to {.val {spread[2]}}.")
  cli::cli_li("Saliency of the {variables} variable{?s}: from
               {.val {salient[1]}} to {.val {salient[2]}}, {left} at 0.")
}

#' Resolve the `saliency` argument of `gtm_model()`
#'
#' @param saliency `FALSE`, `TRUE` or an object of class `"gtm_saliency"`.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` for a GTM without saliencies, otherwise their
#'   specification (`gtm_saliency()` for `TRUE`).
#' @noRd
saliency_specification <- function(saliency, call = rlang::caller_env()) {
  if (inherits(saliency, "gtm_saliency")) {
    return(saliency)
  }
  if (!rlang::is_bool(saliency)) {
    cli::cli_abort(
      c("{.arg saliency} must be {.code TRUE}, {.code FALSE} or a
         specification made by {.fn gtm_saliency}",
        "x" = "It is {.obj_type_friendly {saliency}}."
      ),
      call = call
    )
  }
  if (saliency) gtm_saliency() else NULL
}

#' Whether a fitted map estimates the saliency of its variables
#'
#' @param object a fitted map.
#' @returns `TRUE` for a GTM fitted with saliencies.
#' @noRd
is_saliency <- function(object) {
  !is.null(object[["saliency"]])
}

#' Whether the distances of a map to observations are those of its model
#'
#' @param object a fitted map.
#' @returns `TRUE` for a generalised GTM and for a GTM with saliencies,
#'   whose best matching units are the most probable latent points.
#' @noRd
model_distances <- function(object) {
  is_multinomial(object) || is_saliency(object)
}

#' A GTM with saliencies with the noise of an iteration of its training
#'
#' @param map a GTM fitted with saliencies and `keep_history = TRUE`.
#' @param beta the inverse of the mean variance at the iteration.
#' @param iteration the index of the iteration in the history.
#' @returns The map with the saliencies, the variances and the common
#'   distributions of the iteration.
#' @noRd
saliency_iteration <- function(map, beta, iteration) {
  noise <- map$noise_history[[iteration]]
  map$beta <- beta
  map$saliency[] <- noise$saliency
  map$variances[] <- noise$variances
  map$common$mean <- noise$mean
  map$common$variance <- noise$spread
  map
}

#' Refuse the saliencies of a GTM on data that they do not handle
#'
#' @param model the GTM specification.
#' @param what the data, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly, or an error of class
#'   `"yasomi_error_unsupported"`.
#' @noRd
check_saliency_data <- function(model, what, call) {
  if (is.null(model$saliency)) {
    return(invisible(NULL))
  }
  cli::cli_abort(
    c("The saliency of the variables of a GTM is for numerical variables",
      "x" = "{.arg data} holds {what}.",
      "i" = "Use {.code saliency = FALSE} in {.fn gtm_model}."
    ),
    class = "yasomi_error_unsupported",
    call = call
  )
}

#' Variables of the columns of the data of a GTM with saliencies
#'
#' @param data the coded data.
#' @param coding the coding of the variables (see `new_coding()`), or
#'   `NULL`.
#' @returns A list with components `group`, the index of the variable of
#'   each column, and `names`, the names of the variables: those of the
#'   user with a coding (the indicators of a factor share its variable),
#'   the columns otherwise.
#' @noRd
saliency_variables <- function(data, coding) {
  if (is.null(coding)) {
    columns <- colnames(data) %||% paste0("V", seq_len(ncol(data)))
    return(list(group = seq_len(ncol(data)), names = columns))
  }
  list(
    group = as.integer(coding$assign),
    names = vapply(coding$variables, `[[`, "", "name")
  )
}

#' Saliencies given for the variables of the data
#'
#' @param specification the specification of the saliencies.
#' @param variables the names of the variables.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` when the saliencies are estimated, otherwise one
#'   saliency per variable: a single number is repeated, and named ones
#'   are matched to the variables.
#' @noRd
given_saliency <- function(specification, variables, call) {
  given <- specification$saliency
  if (is.null(given)) {
    return(NULL)
  }
  named <- names(given)
  if (is.null(named) && length(given) == 1L) {
    return(rep(as.double(given), length(variables)))
  }
  matched <- if (is.null(named)) {
    length(given) == length(variables)
  } else {
    !anyDuplicated(named) && setequal(named, variables)
  }
  if (!matched) {
    cli::cli_abort(
      c("The saliencies do not match the variables of the data",
        "x" = if (is.null(named)) {
          "{.fn gtm_saliency} gives {length(given)} value{?s}."
        } else {
          "{.fn gtm_saliency} gives values named {.val {named}}."
        },
        "i" = "The data have {length(variables)} variable{?s}:
          {.val {variables}}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  as.double(if (is.null(named)) given else given[variables])
}

#' Densities of a block of observations under a GTM with saliencies
#'
#' @param rows the centred observations of the block, missing values
#'   replaced by zeros.
#' @param mask `NULL` without missing values, otherwise the logical matrix
#'   of the observed values of the block.
#' @param current the centred prototypes (units x columns).
#' @param noise the parameters of the noise: a list with components
#'   `saliency` (one per variable), `variances`, `mean` and `spread` (the
#'   variance of the relevant distribution, the mean and the variance of
#'   the common distribution of each column).
#' @param group the index of the variable of each column.
#' @returns A list with components `total` (observations x units), the
#'   logarithm of the density of each observation at each latent point;
#'   `shares`, for each variable the share of its relevant distribution in
#'   its density (observations x units, or a single number for a saliency
#'   of 0 or 1); `best`, the logarithm of the density of each observation
#'   at a prototype equal to it; and `seen`, for each variable whether each
#'   observation has one of its columns (`NULL` without missing values).
#' @noRd
saliency_densities <- function(rows, mask, current, noise, group) {
  n <- nrow(rows)
  units <- nrow(current)
  variables <- length(noise$saliency)
  total <- matrix(0, n, units)
  best <- double(n)
  shares <- vector("list", variables)
  seen <- if (!is.null(mask)) vector("list", variables)
  for (variable in seq_len(variables)) {
    rho <- noise$saliency[variable]
    relevant <- matrix(0, n, units)
    peak <- common <- double(n)
    for (column in which(group == variable)) {
      variance <- noise$variances[column]
      spread <- noise$spread[column]
      constant <- -log(2 * pi * variance) / 2
      distances <- constant - outer(rows[, column], current[, column], "-")^2 /
        (2 * variance)
      flat <- -log(2 * pi * spread) / 2 -
        (rows[, column] - noise$mean[column])^2 / (2 * spread)
      if (is.null(mask)) {
        relevant <- relevant + distances
        peak <- peak + constant
        common <- common + flat
      } else {
        here <- mask[, column]
        relevant <- relevant + distances * here
        peak <- peak + constant * here
        common <- common + flat * here
      }
    }
    if (!is.null(mask)) {
      seen[[variable]] <- rowSums(mask[, group == variable, drop = FALSE]) > 0
    }
    if (rho <= 0) {
      ## the common distribution alone
      total <- total + common
      best <- best + common
      shares[[variable]] <- 0
    } else if (rho >= 1) {
      total <- total + relevant
      best <- best + peak
      shares[[variable]] <- 1
    } else {
      ## the logarithm of the ratio of both terms of the mixture, whose
      ## logistic function is the share of the relevant one
      common <- log1p(-rho) + common
      gap <- log(rho) + relevant - common
      total <- total + common - stats::plogis(-gap, log.p = TRUE)
      best <- best + common -
        stats::plogis(common - log(rho) - peak, log.p = TRUE)
      shares[[variable]] <- stats::plogis(gap)
    }
  }
  list(total = total, shares = shares, best = best, seen = seen)
}

#' Responsibilities of a block of observations from their densities
#'
#' @param total the logarithm of the density of each observation at each
#'   latent point (observations x units).
#' @returns A list with components `responsibilities` (observations x
#'   units) and `log_likelihood` (one value per observation), the latent
#'   points having equal probabilities.
#' @noRd
density_posterior <- function(total) {
  largest <- total[cbind(
    seq_len(nrow(total)), max.col(total, ties.method = "first")
  )]
  responsibilities <- exp(total - largest)
  sums <- rowSums(responsibilities)
  list(
    responsibilities = responsibilities / sums,
    log_likelihood = largest + log(sums) - log(ncol(total))
  )
}

#' Blocks of observations for the E step of a GTM with saliencies
#'
#' @param n the number of observations.
#' @param units the number of units.
#' @param variables the number of variables.
#' @returns A list of consecutive ranges of observations: the E step keeps
#'   one matrix (observations x units) per variable.
#' @noRd
saliency_blocks <- function(n, units, variables) {
  observation_blocks(n, units * max(variables, 1L))
}

#' E step of the GTM with saliencies
#'
#' @param centred the centred data, missing values replaced by zeros.
#' @param observed `NULL` without missing values, otherwise the logical
#'   matrix of the observed values.
#' @param weights the weights of the observations.
#' @inheritParams saliency_densities
#' @param beta the inverse of the mean variance of the noise, which scales
#'   the distances.
#' @returns A list with components `log_likelihood` (weighted), `units`
#'   (the most probable latent point of each observation), `error` (the
#'   weighted mean of the squared distances of `saliency_distances()` to
#'   these units), and the sums of the M step: for each column, `g` (units
#'   x columns: the weights of the relevant distribution at each latent
#'   point), `rt` and `squares` (the same sums of the values and of their
#'   squares); for each variable, `relevant` (the total weight of its
#'   relevant distributions) and `seen` (the total weight of the
#'   observations that have it).
#' @noRd
saliency_expectation <- function(centred, observed, weights, current, noise,
                                 group, beta) {
  n <- nrow(centred)
  units <- nrow(current)
  columns <- ncol(centred)
  variables <- length(noise$saliency)
  g <- rt <- squares <- matrix(0, units, columns)
  relevant <- seen <- double(variables)
  assigned <- closest <- double(n)
  log_likelihood <- 0
  for (block in saliency_blocks(n, units, variables)) {
    rows <- centred[block, , drop = FALSE]
    mask <- if (!is.null(observed)) observed[block, , drop = FALSE]
    densities <- saliency_densities(rows, mask, current, noise, group)
    posterior <- density_posterior(densities$total)
    best <- max.col(posterior$responsibilities, ties.method = "first")
    assigned[block] <- best
    closest[block] <- 2 / beta * pmax(
      densities$best - densities$total[cbind(seq_along(block), best)], 0
    )
    block_weights <- weights[block]
    log_likelihood <- log_likelihood +
      sum(block_weights * posterior$log_likelihood)
    for (variable in seq_len(variables)) {
      shares <- posterior$responsibilities * densities$shares[[variable]] *
        block_weights
      has <- if (is.null(mask)) 1 else densities$seen[[variable]]
      relevant[variable] <- relevant[variable] + sum(rowSums(shares) * has)
      seen[variable] <- seen[variable] + sum(block_weights * has)
      for (column in which(group == variable)) {
        values <- rows[, column]
        here <- if (is.null(mask)) 1 else mask[, column]
        g[, column] <- g[, column] + colSums(shares * here)
        rt[, column] <- rt[, column] + crossprod(shares, values)
        squares[, column] <- squares[, column] + crossprod(shares, values^2)
      }
    }
  }
  list(
    log_likelihood = log_likelihood, units = assigned,
    error = sum(weights * closest) / sum(weights),
    g = g, rt = rt, squares = squares, relevant = relevant, seen = seen
  )
}

#' Reference precision of a GTM with saliencies
#'
#' @param noise the parameters of the noise (see `saliency_densities()`).
#' @param group the index of the variable of each column.
#' @returns The inverse of the mean of the variances of the relevant
#'   distributions of the columns, weighted by the saliencies of their
#'   variables: the variance of a plain GTM when every saliency is 1. When
#'   every saliency is 0, the inverse of the mean variance of the common
#'   distributions.
#' @noRd
saliency_beta <- function(noise, group) {
  shares <- noise$saliency[group]
  if (sum(shares) > 0) {
    sum(shares) / sum(shares * noise$variances)
  } else {
    1 / mean(noise$spread)
  }
}

#' Numbers of parameters of the relevant distributions of a GTM
#'
#' @param group the index of the variable of each column.
#' @param functions the number of basis functions, the constant included.
#' @returns For each variable, the number of parameters of its relevant
#'   distributions: the weights of the basis functions and a variance for
#'   each of its columns.
#' @noRd
saliency_parameters <- function(group, functions) {
  tabulate(group) * (functions + 1L)
}

#' Update of the saliencies of the variables of a GTM
#'
#' @param relevant the total weight of the relevant distributions of each
#'   variable.
#' @param seen the total weight of the observations that have each
#'   variable.
#' @param previous the current saliencies, kept for a variable that both
#'   terms of the penalised update leave without weight.
#' @param parameters `NULL` for the maximum likelihood update, or the
#'   numbers of parameters of the relevant distributions (see
#'   `saliency_parameters()`) for the update of Law, Figueiredo and Jain
#'   (2004), whose common distributions have no parameter here.
#' @returns The saliencies.
#' @noRd
update_saliency <- function(relevant, seen, previous, parameters = NULL) {
  if (is.null(parameters)) {
    return(pmin(pmax(relevant / seen, 0), 1))
  }
  kept <- pmax(relevant - parameters / 2, 0)
  left <- pmax(seen - relevant, 0)
  ifelse(kept + left > 0, kept / (kept + left), previous)
}

#' Mapping of a GTM without its variables of saliency 0
#'
#' @param mapping the centred weights of the mapping.
#' @param noise the parameters of the noise (see `saliency_densities()`).
#' @param group the index of the variable of each column.
#' @returns The mapping, flat at the mean of the common distribution for
#'   the columns of the variables of saliency 0: the map says nothing else
#'   about them.
#' @noRd
flat_mapping <- function(mapping, noise, group) {
  left <- which(noise$saliency[group] == 0)
  mapping[, left] <- 0
  mapping[nrow(mapping), left] <- noise$mean[left]
  mapping
}

#' M step of the GTM with saliencies
#'
#' @param phi the values of the basis functions at the latent points.
#' @param mapping the centred weights of the mapping.
#' @param noise the parameters of the noise (see `saliency_densities()`).
#' @param sums the sums of the E step (see `saliency_expectation()`).
#' @param regularisation the precision of the prior of the weights.
#' @param parameters `NULL`, or the numbers of parameters that penalise
#'   the saliencies (see `update_saliency()`).
#' @param floors the smallest variance of each column.
#' @param group the index of the variable of each column.
#' @param prior the number of observations that the prior of each variance
#'   counts for, at the variance of the common distribution of its column.
#' @param estimated whether the saliencies are estimated.
#' @returns A list with components `mapping` and `noise`. The weights of
#'   each column solve its own regularised system, weighted by its
#'   relevant distributions; its variance then follows from the residuals
#'   of the updated mapping. A distribution without weight keeps its
#'   parameters.
#' @noRd
saliency_update <- function(phi, mapping, noise, sums, regularisation,
                            parameters, floors, group, prior, estimated) {
  tiny <- sum(sums$seen) * .Machine$double.eps
  ## the mode of the posterior of a variance under its inverse gamma prior
  extra <- prior + 2 * (prior > 0)
  for (column in seq_len(ncol(mapping))) {
    g <- sums$g[, column]
    weight <- sum(g)
    if (weight > tiny) {
      mapping[, column] <- solve_regularised(
        crossprod(phi, phi * g), crossprod(phi, sums$rt[, column]),
        regularisation * noise$variances[column]
      )
      updated <- drop(phi %*% mapping[, column])
      residuals <- sum(sums$squares[, column]) -
        2 * sum(updated * sums$rt[, column]) + sum(g * updated^2)
      noise$variances[column] <- max(
        (residuals + prior * noise$spread[column]) / (weight + extra),
        floors[column]
      )
    }
  }
  if (estimated) {
    noise$saliency <- update_saliency(
      sums$relevant, sums$seen, noise$saliency, parameters
    )
  }
  list(mapping = flat_mapping(mapping, noise, group), noise = noise)
}

#' Penalties of the log-likelihood of a GTM with saliencies
#'
#' @param mapping the centred weights of the mapping.
#' @param noise the parameters of the noise.
#' @param regularisation the precision of the prior of the weights.
#' @param parameters `NULL`, or the numbers of parameters that penalise
#'   the saliencies.
#' @param group the index of the variable of each column.
#' @param prior the number of observations that the prior of each variance
#'   counts for.
#' @returns What the EM algorithm subtracts from the log-likelihood: the
#'   prior of the weights, the priors of the variances of the variables of
#'   positive saliency and, for the penalised saliencies, half the number
#'   of parameters of the relevant distributions times the logarithm of
#'   their weight (a distribution of weight 0 or 1 has left the model, and
#'   its term with it).
#' @noRd
saliency_penalty <- function(mapping, noise, regularisation, parameters,
                             group, prior) {
  penalty <- regularisation / 2 * sum(mapping^2)
  if (prior > 0) {
    used <- noise$saliency[group] > 0
    variances <- noise$variances[used]
    penalty <- penalty + sum(
      (prior / 2 + 1) * log(variances) +
        prior * noise$spread[used] / (2 * variances)
    )
  }
  if (is.null(parameters)) {
    return(penalty)
  }
  rho <- noise$saliency
  free <- rho > 0 & rho < 1
  penalty + sum(parameters[free] / 2 * log(rho[free]))
}

#' EM algorithm of the GTM with saliencies
#'
#' @param centred the centred data, missing values replaced by zeros.
#' @param observed `NULL` without missing values, otherwise the logical
#'   matrix of the observed values.
#' @param weights the weights of the observations.
#' @param space the operations of the space of the data (see
#'   `vector_space()`).
#' @param model the GTM specification.
#' @param phi the values of the basis functions at the latent points.
#' @param mapping,beta the initial weights of the mapping and inverse of
#'   the variance.
#' @param variables the variables of the columns (see
#'   `saliency_variables()`).
#' @param given `NULL`, or the saliencies to keep (see
#'   `given_saliency()`).
#' @param keep_history whether to keep the prototypes and the parameters
#'   of the noise of each iteration.
#' @returns The list of `gtm_em()`, plus `saliency`, `variances`,
#'   `common`, `saliency_history` and, with `keep_history`,
#'   `noise_history` (see `gtm_saliency()`).
#' @noRd
saliency_em <- function(centred, observed, weights, space, model, phi,
                        mapping, beta, variables, given, keep_history) {
  group <- variables$group
  total <- sum(weights)
  regularisation <- model$regularisation
  mapping <- space$centre_mapping(mapping)
  ## the start: every variable as likely relevant as not and the variance
  ## of the plain GTM; the common distribution is that of all the
  ## observations
  seen <- if (is.null(observed)) {
    matrix(weights, nrow(centred), ncol(centred))
  } else {
    observed * weights
  }
  means <- colSums(seen * centred) / pmax(colSums(seen), .Machine$double.xmin)
  spreads <- colSums(seen * sweep(centred, 2, means)^2) /
    pmax(colSums(seen), .Machine$double.xmin)
  ## a variance cannot shrink to zero around a few observations
  floors <- pmax(1e-6 * spreads, .Machine$double.eps)
  noise <- list(
    saliency = given %||% rep(0.5, length(variables$names)),
    variances = pmax(rep(1 / beta, ncol(centred)), floors),
    mean = means, spread = pmax(spreads, floors)
  )
  estimated <- is.null(given)
  prior <- model$saliency$prior
  parameters <- if (estimated && model$saliency$penalty) {
    saliency_parameters(group, ncol(phi))
  }
  mapping <- flat_mapping(mapping, noise, group)
  current <- phi %*% mapping
  history <- list()
  noises <- list()
  rows <- list()
  previous <- NULL
  units <- NULL
  converged <- FALSE
  iteration <- 0L
  repeat {
    beta <- saliency_beta(noise, group)
    expectation <- saliency_expectation(
      centred, observed, weights, current, noise, group, beta
    )
    penalised <- expectation$log_likelihood - saliency_penalty(
      mapping, noise, regularisation, parameters, group, prior
    )
    prototypes <- space$prototypes(current)
    rows[[length(rows) + 1L]] <- data.frame(
      iteration = iteration,
      log_likelihood = expectation$log_likelihood,
      penalised_log_likelihood = penalised, beta = beta,
      error = expectation$error,
      stable = !is.null(units) && identical(units, expectation$units)
    )
    units <- expectation$units
    noises[[length(noises) + 1L]] <- noise
    if (keep_history) {
      history[[length(history) + 1L]] <- prototypes
    }
    if (!is.null(previous) && penalised - previous < model$tol * total) {
      converged <- TRUE
      break
    }
    if (iteration == model$max_iter) {
      break
    }
    previous <- penalised
    iteration <- iteration + 1L
    updated <- saliency_update(
      phi, mapping, noise, expectation, regularisation, parameters, floors,
      group, prior, estimated
    )
    ## a variable that leaves or joins the map changes the penalty: the
    ## two values of the objective are not comparable
    was <- noise$saliency %in% c(0, 1)
    now <- updated$noise$saliency %in% c(0, 1)
    if (any(was != now)) {
      previous <- NULL
    }
    mapping <- updated$mapping
    noise <- updated$noise
    current <- phi %*% mapping
  }
  named <- colnames(prototypes)
  list(
    prototypes = prototypes, mapping = space$restore_mapping(mapping),
    beta = beta, unit = units, trace = do.call(rbind, rows),
    converged = converged,
    history = if (keep_history) space$history(history),
    saliency = stats::setNames(noise$saliency, variables$names),
    variances = stats::setNames(noise$variances, named),
    common = data.frame(
      mean = noise$mean + space$centre, variance = noise$spread,
      row.names = named
    ),
    saliency_history = matrix(
      unlist(lapply(noises, `[[`, "saliency")),
      nrow = length(noises), byrow = TRUE,
      dimnames = list(NULL, variables$names)
    ),
    noise_history = if (keep_history) {
      lapply(noises, function(noise) {
        noise$mean <- noise$mean + space$centre
        noise
      })
    }
  )
}

#' Fit a GTM with saliencies to vector data
#'
#' @param model the GTM specification.
#' @param data the coded and scaled data (see `gtm_fit_vectors()`).
#' @param weights the weights of the observations, or `NULL`.
#' @param coding the coding of the variables, or `NULL`.
#' @param keep_history whether to keep the prototypes of each iteration.
#' @param call the environment of the call, for the error messages.
#' @returns The list of `saliency_em()`. The mapping starts as that of the
#'   plain GTM, on the data weighted by the saliencies when they are
#'   given: a variable of saliency 0 does not shape the start either.
#' @noRd
gtm_fit_saliency <- function(model, data, weights, coding, keep_history,
                             call) {
  if (!is.null(model$robust)) {
    cli::cli_abort(
      c("The saliency of the variables of a GTM needs Gaussian noise",
        "x" = "The model has a robust noise.",
        "i" = "Use either {.arg saliency} or {.arg robust} in
          {.fn gtm_model}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  variables <- saliency_variables(data, coding)
  given <- given_saliency(model$saliency, variables$names, call)
  ## given saliencies weight the variables at the start, as the adaptive
  ## weights of a self-organising map
  shares <- if (is.null(given)) {
    rep(1, ncol(data))
  } else {
    pmax(given[variables$group] / max(given), sqrt(.Machine$double.eps))
  }
  prototypes <- adaptive_init(
    model$init, data, model$grid, weights, shares, call
  )
  phi <- latent_basis(model)$phi
  space <- vector_space(data, weights)
  sdev <- weighted_pca(
    fill_missing_means(sweep(data, 2, sqrt(shares), "*"), weights), weights
  )$sdev
  start <- gtm_start(space, model, phi, prototypes, sdev)
  centred <- sweep(data, 2, space$centre)
  observed <- if (anyNA(centred)) !is.na(centred)
  centred[is.na(centred)] <- 0
  saliency_em(
    centred, observed, space$weights, space, model, phi, start$mapping,
    start$beta, variables, given, keep_history
  )
}

#' Parameters of the noise of a fitted GTM with saliencies
#'
#' @param object a GTM fitted with saliencies.
#' @returns The list of `saliency_densities()`, the mean of the common
#'   distributions being relative to the mean prototype (see
#'   `saliency_blockwise()`).
#' @noRd
saliency_noise <- function(object) {
  list(
    saliency = unname(object[["saliency"]]),
    variances = unname(object$variances),
    mean = object$common$mean - colMeans(object$prototypes),
    spread = object$common$variance
  )
}

#' Densities of coded observations under a fitted GTM with saliencies
#'
#' @param object a GTM fitted with saliencies.
#' @param data the coded observations, scaled as those of the map.
#' @param summarise a function of the densities of a block of observations
#'   (see `saliency_densities()`).
#' @returns The list of the values of `summarise` for the blocks of
#'   observations. The observations and the prototypes are centred on the
#'   mean prototype, which keeps the distances accurate.
#' @noRd
saliency_blockwise <- function(object, data, summarise) {
  centre <- colMeans(object$prototypes)
  centred <- sweep(data, 2, centre)
  observed <- if (anyNA(centred)) !is.na(centred)
  centred[is.na(centred)] <- 0
  current <- sweep(object$prototypes, 2, centre)
  noise <- saliency_noise(object)
  group <- saliency_variables(data, object$coding)$group
  blocks <- saliency_blocks(nrow(data), nrow(current), length(noise$saliency))
  lapply(blocks, function(block) {
    summarise(saliency_densities(
      centred[block, , drop = FALSE],
      if (!is.null(observed)) observed[block, , drop = FALSE],
      current, noise, group
    ))
  })
}

#' Squared distances between observations and the prototypes of a GTM
#' with saliencies
#'
#' @inheritParams saliency_blockwise
#' @returns A matrix (observations x units): the deviance of each
#'   observation at each latent point, divided by the `beta` of the map.
#'   The deviance is twice the logarithm of the ratio of the density of the
#'   observation at a prototype equal to it to its density at the
#'   prototype: zero when they coincide on the variables of positive
#'   saliency, the squared distance over the variance for a variable of
#'   saliency 1, and less beyond the scale of the noise for the others.
#' @noRd
saliency_distances <- function(object, data) {
  parts <- saliency_blockwise(object, data, function(densities) {
    2 / object$beta * pmax(densities$best - densities$total, 0)
  })
  distances <- do.call(rbind, parts)
  dimnames(distances) <- list(rownames(data), NULL)
  distances
}

#' Responsibilities and log-likelihood under a GTM with saliencies
#'
#' @inheritParams saliency_blockwise
#' @returns A list with components `responsibilities` (observations x
#'   units) and `log_likelihood` (one value per observation).
#' @noRd
saliency_posterior <- function(object, data) {
  parts <- saliency_blockwise(object, data, function(densities) {
    density_posterior(densities$total)
  })
  responsibilities <- do.call(rbind, lapply(parts, `[[`, "responsibilities"))
  dimnames(responsibilities) <- list(
    rownames(data), as.character(seq_len(ncol(responsibilities)))
  )
  list(
    responsibilities = responsibilities,
    log_likelihood = unlist(lapply(parts, `[[`, "log_likelihood"))
  )
}

#' Scales of the columns of a GTM with saliencies in its geometry
#'
#' @param object a GTM fitted with saliencies.
#' @returns The factor of each column of the prototypes: the square root of
#'   the saliency of its variable over its variance, divided by the square
#'   root of the `beta` of the map. The squared Euclidean distance between
#'   prototypes so scaled, times `beta`, is that of the Fisher information
#'   of the model when the distribution of each value is known. A variable
#'   of saliency 1 whose variance is the mean variance keeps its scale.
#' @noRd
saliency_scales <- function(object) {
  group <- saliency_variables(object$prototypes, object$coding)$group
  sqrt(object[["saliency"]][group] / (object$variances * object$beta))
}

#' Shares of the variances of the variables that a GTM explains
#'
#' @param object a GTM fitted with saliencies.
#' @returns For each variable, one minus the ratio of the variance of its
#'   relevant distribution to the variance of its common distribution, the
#'   variances of its columns being added; `NA` for a variable of saliency
#'   0, which has no relevant distribution.
#' @noRd
saliency_explained <- function(object) {
  saliency <- object[["saliency"]]
  group <- saliency_variables(object$prototypes, object$coding)$group
  explained <- 1 - rowsum(unname(object$variances), group)[, 1] /
    rowsum(object$common$variance, group)[, 1]
  explained[saliency == 0] <- NA
  stats::setNames(explained, names(saliency))
}

#' Number of free parameters of a GTM with saliencies
#'
#' @param object a GTM fitted with saliencies.
#' @returns The number of parameters of the distributions that the model
#'   uses: for each column of a variable of positive saliency, the weights
#'   of its mapping and its variance; for each column of a variable of
#'   saliency below 1, the mean and the variance of its common
#'   distribution; and the estimated saliencies strictly between 0 and 1.
#' @noRd
saliency_free_parameters <- function(object) {
  saliency <- object[["saliency"]]
  group <- saliency_variables(object$prototypes, object$coding)$group
  shares <- saliency[group]
  estimated <- is.null(object$model$saliency$saliency)
  sum(shares > 0) * (nrow(object$mapping) + 1L) + 2L * sum(shares < 1) +
    estimated * sum(saliency > 0 & saliency < 1)
}
