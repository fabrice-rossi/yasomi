#' Robust noise of a generative topographic mapping
#'
#' The noise of a GTM is Gaussian by default: an observation far from the
#' mapping pulls it as the square of its distance, and the variance of the
#' noise grows with the outliers. `gtm_robust()` specifies the *t-GTM* of
#' Vellido (2006), whose noise follows Student distributions: their heavy
#' tails leave room for the outliers, which weigh less in the mapping and
#' in the scale of the noise.
#'
#' @details
#' Each latent point is the centre of a Student distribution with `nu`
#' degrees of freedom and the scale matrix \eqn{\beta^{-1} I}{I / beta}, in
#' place of a Gaussian of variance \eqn{\beta^{-1}}{1 / beta}. Such a
#' distribution is a Gaussian whose precision is multiplied by a hidden
#' factor, which follows a gamma distribution: the EM algorithm estimates
#' this factor for each observation and each latent point, by
#' \deqn{u = \frac{\nu + D}{\nu + \beta d^2}}{u = (nu + D) / (nu + beta
#' d^2)}
#' where \eqn{d} is the distance between the observation and the centre of
#' the latent point and \eqn{D} the number of variables observed. The
#' factors weight the observations in the updates of the mapping and of
#' \eqn{\beta}{beta}: an observation at the scale of the noise has a factor
#' close to 1, an outlier a factor close to 0.
#'
#' The fitted map has the component `robust_weights`: the factor of each
#' observation, averaged over the latent points by its responsibilities.
#' The observations of low weight are the outliers of the model. The
#' component `nu` holds the degrees of freedom.
#'
#' The smaller `nu`, the heavier the tails; the Gaussian GTM is the limit
#' of large values. By default, `nu` is estimated with the other
#' parameters, by maximum likelihood, between the two values of `range`:
#' it counts for one more parameter in [logLik()][logLik.gtm_fit]. A map
#' fitted to data without outliers then has a large `nu`, and its noise is
#' close to the Gaussian one. With a single value common to all the latent
#' points, as here, the estimation needs many observations to be accurate;
#' a value can also be chosen by the log-likelihood of observations left
#' out ([som_tune()] with `folds`).
#'
#' The variance of a Student distribution is \eqn{\beta^{-1} \nu / (\nu -
#' 2)}{nu / (beta (nu - 2))} for more than two degrees of freedom, and
#' infinite otherwise: \eqn{\beta^{-1}}{1 / beta} is the squared scale of
#' the bulk of the noise, not its variance.
#'
#' With heavy tails, the likelihood of the model can be unbounded. A
#' mapping with \eqn{m} basis functions (the constant included) can go
#' exactly through \eqn{m} observations: when the scale of the noise
#' shrinks to zero around them, they gain more than the \eqn{n - m} other
#' observations lose as soon as \eqn{m D \ge \nu (n - m)}{m D >= nu (n -
#' m)}, which happens with few observations or many variables. The
#' Gaussian GTM has no such limit. Estimated degrees of freedom therefore
#' stay at twice this limit or above, whatever the smallest value of
#' `range`, and [fit()][fit.gtm_model] warns when the degrees of freedom
#' given are at the limit or under it (a warning of class
#' `"yasomi_warning_unbounded_likelihood"`).
#'
#' The start of the map is robust as well. The principal components of
#' the default initialisation follow the outliers grouped on one side of
#' the data, and a mapping started on them stays on them, whatever its
#' noise. A robust GTM therefore computes its initialisation with the
#' observations weighted by a first fit, that of a single Student
#' distribution with the same scale in every direction (the noise of a
#' map of one latent point, with `nu` degrees of freedom, or 4 when they
#' are estimated). Initial prototypes given to [gtm_model()] are used as
#' they are. This start is not in the paper. As the EM algorithm ends at
#' a local maximum of the likelihood, which depends on its start, the
#' robust map of data without outliers can differ from their Gaussian map
#' by more than the noise: give both the same initial prototypes to
#' compare them.
#'
#' The robust noise applies to every type of data of a GTM. The
#' dissimilarities and the kernels use the distances of their relational
#' formulas and the dimension of their embedding (see
#' [fit()][fit.gtm_model]). With `factors = "multinomial"`, the Student
#' distributions are those of the numerical variables, and the factors
#' keep their multinomial distributions.
#'
#' @param nu the degrees of freedom of the Student distributions, a
#'   positive number, or `NULL` (default) to estimate them.
#' @param range when `nu` is estimated, the smallest and the largest values
#'   it can take.
#' @returns An object of class `"gtm_robust"`, a list with components `nu`
#'   (`NULL` when estimated) and `range`.
#' @references Vellido, A. (2006) Missing data imputation through GTM as a
#'   mixture of t-distributions, *Neural Networks*, 19(10), 1624--1635.
#'   \doi{10.1016/j.neunet.2005.11.003}
#'
#'   Peel, D. and McLachlan, G. J. (2000) Robust mixture modelling using
#'   the t distribution, *Statistics and Computing*, 10(4), 339--348.
#'   \doi{10.1023/A:1008981510081}
#' @seealso [som_robust()] for the robust updates of a self-organising map.
#' @family GTM
#' @examples
#' gtm_robust()
#' gtm_robust(nu = 3)
#' # three flowers moved far away
#' X <- scale(iris[1:4])
#' X[c(10, 60, 110), ] <- X[c(10, 60, 110), ] + 8
#' model <- gtm_model(som_grid(14, 10), robust = TRUE)
#' map <- fit(model, X)
#' map
#' head(sort(map$robust_weights), 5)
#' @export
gtm_robust <- function(nu = NULL, range = c(1, 100)) {
  if (!is.null(nu)) {
    check_number(nu, positive = TRUE)
  }
  valid <- is.numeric(range) && length(range) == 2L && !anyNA(range) &&
    all(is.finite(range)) && range[1] > 0 && range[1] < range[2]
  if (!valid) {
    cli::cli_abort(
      c("{.arg range} must hold two increasing positive numbers",
        "x" = "It is {.obj_type_friendly {range}}."
      )
    )
  }
  structure(list(nu = nu, range = as.double(range)), class = "gtm_robust")
}

#' @export
format.gtm_robust <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_text("Robust noise: {robust_noise_description(x)}.")
  })
}

#' @export
print.gtm_robust <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Describe the robust noise of a GTM
#'
#' @param robust an object of class `"gtm_robust"`.
#' @param nu the degrees of freedom of a fitted map, or `NULL` for a
#'   specification.
#' @returns A character string.
#' @noRd
robust_noise_description <- function(robust, nu = NULL) {
  if (!is.null(robust$nu)) {
    return(sprintf(
      "Student distributions, %s degrees of freedom", format(robust$nu)
    ))
  }
  if (is.null(nu)) {
    return(sprintf(
      "Student distributions, degrees of freedom estimated between %s and %s",
      format(robust$range[1]), format(robust$range[2])
    ))
  }
  sprintf(
    "Student distributions, %s degrees of freedom (estimated)",
    format(signif(nu, 4))
  )
}

#' Resolve the `robust` argument of `gtm_model()`
#'
#' @param robust `FALSE`, `TRUE` or an object of class `"gtm_robust"`.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` for the Gaussian noise, otherwise the specification of
#'   the robust noise (`gtm_robust()` for `TRUE`).
#' @noRd
robust_noise <- function(robust, call = rlang::caller_env()) {
  if (inherits(robust, "gtm_robust")) {
    return(robust)
  }
  if (!rlang::is_bool(robust)) {
    cli::cli_abort(
      c("{.arg robust} must be {.code TRUE}, {.code FALSE} or a
         specification made by {.fn gtm_robust}",
        "x" = "It is {.obj_type_friendly {robust}}."
      ),
      call = call
    )
  }
  if (robust) gtm_robust() else NULL
}

#' Initial degrees of freedom of a robust GTM
#'
#' @param robust the robust noise of a GTM specification, or `NULL`.
#' @param range the range in which the degrees of freedom are estimated
#'   (see `nu_range()`).
#' @returns `NULL` for the Gaussian noise, the degrees of freedom given, or
#'   the value from which they are estimated: 4, a usual choice for robust
#'   fits, moved into their range.
#' @noRd
initial_nu <- function(robust, range = robust$range) {
  if (is.null(robust)) {
    return(NULL)
  }
  robust$nu %||% min(max(4, range[1]), range[2])
}

#' Degrees of freedom under which the likelihood of a robust GTM is
#' unbounded
#'
#' A mapping with m basis functions can go exactly through m
#' observations. When the scale s of the noise tends to zero, each of them
#' multiplies the likelihood by s to the power minus the dimension D, and
#' each of the other observations by s to the power nu, the degrees of
#' freedom: the likelihood is unbounded when m D exceeds nu times the
#' number of the other observations. The Gaussian GTM has no such limit:
#' its density decreases exponentially.
#'
#' @param weights the weights of the observations.
#' @param dimension the dimension of the space of the numerical data.
#' @param functions the number of basis functions, the constant included.
#' @returns The degrees of freedom at or under which the likelihood is
#'   unbounded, the heaviest observations being those on the mapping; 0
#'   when the mapping can go through all the observations, which leaves
#'   no model of the noise.
#' @noRd
degenerate_nu <- function(weights, dimension, functions) {
  heaviest <- sum(utils::head(sort(weights, decreasing = TRUE), functions))
  others <- sum(weights) - heaviest
  if (others <= 0) 0 else dimension * heaviest / others
}

#' Range of the estimated degrees of freedom of a robust GTM
#'
#' @param robust the robust noise of a GTM specification.
#' @param limit the degrees of freedom under which the likelihood is
#'   unbounded (see `degenerate_nu()`).
#' @returns The range of the specification, its smallest value raised to
#'   twice `limit`, and its largest value to the smallest one.
#' @noRd
nu_range <- function(robust, limit) {
  lower <- max(robust$range[1], 2 * limit)
  c(lower, max(robust$range[2], lower))
}

#' Weights of the observations for the start of a robust GTM
#'
#' The principal components that start a map follow gross outliers, and
#' the EM algorithm then keeps the mapping on them: from the plain start,
#' 5% of outliers grouped beside the data ruin a robust GTM as they ruin
#' the Gaussian one. A robust GTM starts from the observations weighted by
#' a first fit: a single Student distribution with the same scale in every
#' direction, the noise of a map of a single latent point, fitted by its EM
#' algorithm.
#'
#' @param robust the robust noise of a GTM specification, or `NULL`.
#' @param distances a function of weights of the observations summing to
#'   one, which returns the squared distances between the observations and
#'   their weighted centre (see `vector_centre_distances()` and
#'   `coefficient_centre_distances()`). It is not evaluated for a Gaussian
#'   GTM.
#' @param weights the weights of the observations, or `NULL`.
#' @param dimension the dimension of the space of the data, a number or one
#'   per observation.
#' @param size the number of observations.
#' @returns `weights` for a Gaussian GTM. For a robust GTM, the weights
#'   multiplied by the factors of the precision of the Student
#'   distribution, small for the observations far from the others.
#' @noRd
robust_start_weights <- function(robust, distances, weights, dimension,
                                 size) {
  if (is.null(robust)) {
    return(weights)
  }
  weights <- weights %||% rep(1, size)
  weights * student_factors(distances, weights, dimension, initial_nu(robust))
}

#' Factors of the precision of a single Student distribution
#'
#' The EM algorithm of a Student distribution of scale matrix s^2 I, with
#' given degrees of freedom: the centre is the mean of the observations
#' weighted by their factors, and s^2 their weighted mean squared distance
#' to it, per dimension.
#'
#' @inheritParams robust_start_weights
#' @param nu the degrees of freedom.
#' @param max_iter the maximum number of iterations.
#' @param tolerance the iterations stop when no factor changes by more.
#' @returns The factor of each observation, `(nu + D) / (nu + d^2 / s^2)`
#'   for an observation of `D` coordinates at the distance `d` of the
#'   centre; 1 for all when the observations do not differ.
#' @noRd
student_factors <- function(distances, weights, dimension, nu,
                            max_iter = 100L, tolerance = 1e-8) {
  factors <- rep(1, length(weights))
  for (iteration in seq_len(max_iter)) {
    current <- weights * factors
    squared <- distances(current / sum(current))
    scale <- sum(current * squared) / sum(weights * dimension)
    if (scale <= 0) {
      break
    }
    updated <- (nu + dimension) / (nu + squared / scale)
    change <- max(abs(updated - factors))
    factors <- updated
    if (change < tolerance) {
      break
    }
  }
  factors
}

#' Squared distances between vectors and their weighted centre
#'
#' @param data a matrix, possibly with missing values.
#' @returns A function of weights of the observations summing to one, which
#'   returns the squared distance between each observation and the
#'   weighted mean of the observations, over its observed variables.
#' @noRd
vector_centre_distances <- function(data) {
  observed <- !is.na(data)
  data[!observed] <- 0
  function(shares) {
    seen <- pmax(colSums(observed * shares), .Machine$double.xmin)
    deviations <- sweep(data, 2, colSums(data * shares) / seen)
    deviations[!observed] <- 0
    rowSums(deviations^2)
  }
}

#' Squared distances between embedded observations and their weighted
#' centre
#'
#' @param squared the squared dissimilarities between the observations.
#' @returns A function of weights of the observations summing to one, which
#'   returns the squared distance between each observation and the
#'   weighted centre of the observations in the embedding of the
#'   dissimilarities (the relational formula), zero at least.
#' @noRd
coefficient_centre_distances <- function(squared) {
  function(shares) {
    products <- as.vector(squared %*% shares)
    pmax(products - sum(shares * products) / 2, 0)
  }
}

#' Whether the degrees of freedom of a GTM are estimated
#'
#' @param robust the robust noise of a GTM specification, or `NULL`.
#' @returns `TRUE` for a robust noise without given degrees of freedom.
#' @noRd
estimated_nu <- function(robust) {
  !is.null(robust) && is.null(robust$nu)
}

#' Sums of the M step of a robust GTM
#'
#' @param posterior the list of `distance_posterior()` for Student
#'   distributions: the `responsibilities` and the factors `robust` of the
#'   precision of the noise (observations x units).
#' @param weights the weights of the observations.
#' @param nu the degrees of freedom.
#' @param dimension the dimension of the space of the data, a number or one
#'   per observation.
#' @returns A list with components `weighted`, the responsibilities
#'   multiplied by the factors and by the weights of the observations,
#'   which replace the weighted responsibilities in the updates of the
#'   mapping and of beta; `observations`, the factor of each observation
#'   averaged by its responsibilities (its robust weight); and `nu_sum`,
#'   the weighted sum over the observations of the expected logarithm of
#'   the factor minus the expected factor, which the update of the degrees
#'   of freedom needs.
#' @noRd
student_sums <- function(posterior, weights, nu, dimension) {
  scales <- posterior$robust
  responsibilities <- posterior$responsibilities
  starred <- responsibilities * scales
  half <- (nu + dimension) / 2
  list(
    weighted = starred * weights,
    observations = unname(rowSums(starred)),
    nu_sum = sum(weights * (
      rowSums(responsibilities * log(scales)) - rowSums(starred) +
        digamma(half) - log(half)
    ))
  )
}

#' Update of the degrees of freedom of a robust GTM
#'
#' The M step of the degrees of freedom of a mixture of Student
#' distributions that share them (Peel and McLachlan, 2000): the root of
#' a decreasing function, so that the expected log-likelihood is concave
#' in the degrees of freedom and its maximum over an interval is the root
#' moved into it.
#'
#' @param mean_sum the sum `nu_sum` of `student_sums()` over the total
#'   weight of the observations.
#' @param range the smallest and the largest degrees of freedom.
#' @returns The degrees of freedom that maximise the expected
#'   log-likelihood within `range`.
#' @noRd
update_nu <- function(mean_sum, range) {
  slope <- function(log_nu) {
    half <- exp(log_nu) / 2
    log(half) - digamma(half) + 1 + mean_sum
  }
  bounds <- log(range)
  if (slope(bounds[1]) <= 0) {
    return(range[1])
  }
  if (slope(bounds[2]) >= 0) {
    return(range[2])
  }
  exp(stats::uniroot(slope, bounds, tol = 1e-10)$root)
}

#' Deviance of Student noise as a squared distance
#'
#' @param squared squared distances between observations and the centres
#'   of Student distributions (observations x units).
#' @param beta the inverse of the squared scale of the distributions.
#' @param dimension the dimension of the distributions, a number or one per
#'   observation.
#' @param nu their degrees of freedom.
#' @returns Minus 2 / beta times the logarithms of the densities, up to a
#'   constant that depends on the observation only: (nu + dimension) / beta
#'   times log(1 + beta squared / nu), which tends to `squared` when the
#'   degrees of freedom grow.
#' @noRd
student_deviance <- function(squared, beta, dimension, nu) {
  (nu + dimension) / beta * log1p(beta / nu * squared)
}

#' Precision of the noise of a GTM in its Fisher information
#'
#' @param object a fitted GTM.
#' @returns The factor of the identity in the Fisher information of the
#'   centres of the noise of the numerical variables: beta for Gaussians,
#'   and beta times (nu + D) / (nu + D + 2) for Student distributions in D
#'   dimensions (Lange, Little and Taylor, 1989).
#' @noRd
noise_precision <- function(object) {
  beta <- object$beta
  nu <- object$nu
  if (is.null(nu)) {
    return(beta)
  }
  dimension <- object$dimension
  beta * (nu + dimension) / (nu + dimension + 2)
}
