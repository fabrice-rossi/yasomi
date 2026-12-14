#' Online training algorithm of a self-organising map
#'
#' `som_online()` gives the online (stochastic) training algorithm of a
#' self-organising map and its parameters, for [som_model()]. The
#' observations are presented one at a time, drawn at random with
#' replacement (with probabilities proportional to their weights): each one
#' is assigned to its best matching unit \eqn{c}, then the prototype of every
#' unit \eqn{v} moves towards it,
#' \deqn{m_v \leftarrow m_v + \alpha_t h_r(c, v) (x - m_v),}{m[v] <- m[v] +
#' alpha[t] h(c, v) (x - m[v]),}
#' where \eqn{\alpha_t}{alpha[t]} is the learning rate of the presentation
#' \eqn{t} and \eqn{h_r(c, v)}{h(c, v)} the influence of \eqn{c} on \eqn{v}
#' for the current radius \eqn{r} (Kohonen, 2001).
#'
#' The `iterations` presentations are divided evenly between the radii of
#' the annealing schedule of [som_model()], from the largest to the
#' smallest. After the presentations of each radius, all the observations
#' are assigned to the units, which gives a row of the training trace of the
#' fitted map (see [fit()]); the last one is the final assignment.
#'
#' The learning rate decreases from `learning_rate` with the number \eqn{t}
#' of presentations (starting at 0): with `decay = "inverse"` (default),
#' \eqn{\alpha_t = \alpha_0 / (1 + t / \tau)}{alpha[t] = alpha[0] / (1 + t /
#' tau)}, where \eqn{\tau}{tau} = `half_life` is the number of
#' presentations after which the rate is halved; with `decay = "linear"`,
#' \eqn{\alpha_t = \alpha_0 (1 - t / T)}{alpha[t] = alpha[0] (1 - t / T)}
#' for \eqn{T} presentations.
#'
#' The updates use the neighbourhood kernel of the specification without
#' normalisation, so that the prototype of the best matching unit moves by
#' \eqn{\alpha_t}{alpha[t]}; in the training, `normalised` applies to
#' Heskes' assignment rule only. For dissimilarities and kernels, the
#' prototypes are linear combinations of the observations, and moving a
#' prototype towards an observation updates its coefficients; the distances
#' between the observations and the prototypes are updated incrementally,
#' in \eqn{O(n)} operations per prototype for \eqn{n} observations
#' (Olteanu and Villa-Vialaneix, 2015; Mariette et al., 2017).
#'
#' The training depends on the random number generator of R: set its seed with
#' [set.seed()] to reproduce a fit.
#'
#' @param iterations the number of presentations of observations; by
#'   default, the largest of 500 times the number of units and 5 times the
#'   number of observations, resolved by [fit()].
#' @param learning_rate the initial learning rate, in \eqn{(0, 1]}{(0, 1]}.
#' @param decay the decrease of the learning rate, `"inverse"` (default) or
#'   `"linear"`.
#' @param half_life the number of presentations after which the learning
#'   rate is halved, with `decay = "inverse"`; by default, a tenth of the
#'   number of presentations.
#' @param cut the smallest influence taken into account in the updates of
#'   the prototypes.
#' @returns An object of class `"som_online"` and `"som_algorithm"`, a list
#'   with components `iterations`, `learning_rate`, `decay`, `half_life` and
#'   `cut` (`iterations` and `half_life` may be `NULL`, their defaults being
#'   resolved by [fit()]).
#' @references Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition,
#'   Springer Series in Information Sciences 30, Springer.
#'
#'   Olteanu, M. and Villa-Vialaneix, N. (2015) On-line relational and
#'   multiple relational SOM, *Neurocomputing*, 147, 15–30.
#'
#'   Mariette, J., Rossi, F., Olteanu, M. and Villa-Vialaneix, N. (2017)
#'   Accelerating stochastic kernel SOM, in: *Proceedings of the 25th
#'   European Symposium on Artificial Neural Networks (ESANN 2017)*, pp.
#'   269–274.
#' @family SOM fitting
#' @examples
#' som_online()
#' model <- som_model(som_grid(6, 5, topology = "hexagonal"),
#'   algorithm = som_online()
#' )
#' set.seed(1)
#' map <- fit(model, scale(iris[1:4]))
#' map
#' @export
som_online <- function(iterations = NULL, learning_rate = 0.3,
                       decay = c("inverse", "linear"), half_life = NULL,
                       cut = 1e-7) {
  decay <- rlang::arg_match(decay)
  if (!is.null(iterations)) {
    check_count(iterations)
  }
  check_number(learning_rate, positive = TRUE)
  if (learning_rate > 1) {
    cli::cli_abort(
      c("{.arg learning_rate} must be at most 1",
        "x" = "{.arg learning_rate} is {.val {learning_rate}}."
      )
    )
  }
  if (!is.null(half_life)) {
    check_number(half_life, positive = TRUE)
  }
  check_number(cut)
  structure(
    list(
      iterations = iterations, learning_rate = learning_rate, decay = decay,
      half_life = half_life, cut = cut
    ),
    class = c("som_online", "som_algorithm")
  )
}

#' @export
format.som_online <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_text(algorithm_description(x))
  })
}

#' @export
print.som_online <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Schedule of an online training
#'
#' @param algorithm the online algorithm (see `som_online()`).
#' @param n the number of observations.
#' @param units the number of units of the map.
#' @param steps the number of radii.
#' @returns A list with components `iterations`, the number of
#'   presentations, `rates`, the learning rate of each presentation, and
#'   `block`, the index of the radius of each presentation.
#' @noRd
online_schedule <- function(algorithm, n, units, steps) {
  iterations <- algorithm$iterations
  if (is.null(iterations)) {
    iterations <- max(500 * units, 5 * n)
  }
  t <- seq_len(iterations) - 1
  rates <- switch(algorithm$decay,
    inverse = {
      half_life <- algorithm$half_life
      if (is.null(half_life)) {
        half_life <- iterations / 10
      }
      algorithm$learning_rate / (1 + t / half_life)
    },
    linear = algorithm$learning_rate * (1 - t / iterations)
  )
  bounds <- round(seq(0, iterations, length.out = steps + 1))
  block <- rep(seq_len(steps), diff(bounds))
  list(iterations = iterations, rates = rates, block = block)
}

#' Online SOM training loops
#'
#' `online_som_numeric()` trains a map of vector data and
#' `online_som_coefficients()` a map of dissimilarities or of a kernel
#' matrix, whose prototypes are given by coefficients over the
#' observations. The presentations of each radius run in compiled code
#' (`cpp_online_som()` and `cpp_online_relational()`, `src/online.cpp`),
#' then all the observations are assigned to the units.
#'
#' @param grid the prior structure.
#' @param data the matrix of the observations.
#' @param prototypes the matrix of the initial prototypes (coefficients
#'   summing to one, one row per unit, for `online_som_coefficients()`).
#' @param weights the weights of the observations, or `NULL`.
#' @param model the SOM specification.
#' @param keep_history whether to keep the prototypes of each assignment.
#' @returns A list with components `prototypes`, `unit`, `trace` and
#'   `history` (see `fit.som_model()`), and `cache` for
#'   `online_som_coefficients()`.
#' @noRd
online_som_numeric <- function(grid, data, prototypes, weights, model,
                               keep_history) {
  data <- as.matrix(data)
  control <- model_control(model, keep_history)
  algorithm <- model$algorithm
  n <- nrow(data)
  schedule <- online_schedule(algorithm, n, grid$size, length(model$radii))
  observations <- online_observations(n, schedule$iterations, weights)
  recorder <- trace_recorder(keep_history)
  unit <- NULL
  prototypes <- as.matrix(prototypes)
  for (k in seq_along(model$radii)) {
    presented <- schedule$block == k
    prototypes <- cpp_online_som(
      prototypes, data, observations[presented], schedule$rates[presented],
      as.integer(control$assignment.int), grid$dist, model$radii[k],
      as.integer(control$kernel.int), control$normalised, algorithm$cut
    )
    assigned <- if (model$assignment == "heskes") {
      nv <- neighborhood(grid, model$radii[k], control$kernel.fun,
        normalised = control$normalised
      )
      bmu_heskes(prototypes, data, nv, online_weights(weights, n))
    } else {
      bmu(prototypes, data, online_weights(weights, n))
    }
    recorder$add(k, model$radii[k], sum(schedule$block <= k), assigned$error,
      identical(unit, assigned$clusters),
      prototypes = prototypes
    )
    unit <- assigned$clusters
  }
  dimnames(prototypes) <- list(NULL, colnames(data))
  history <- recorder$history()
  if (!is.null(history)) {
    dimnames(history) <- list(NULL, colnames(data), NULL)
  }
  list(
    prototypes = prototypes, unit = as.double(unit), trace = recorder$get(),
    history = history
  )
}

#' @rdname online_som_numeric
#' @param m the squared dissimilarities (`type = "relational"`) or the
#'   kernel matrix (`type = "kernel"`).
#' @param type `"relational"` or `"kernel"`.
#' @noRd
online_som_coefficients <- function(grid, m, prototypes, weights, model,
                                    keep_history, type) {
  control <- model_control(model, keep_history)
  algorithm <- model$algorithm
  n <- nrow(m)
  terms <- switch(type,
    relational = list(diag = double(n), s1 = 1, s2 = -0.5),
    kernel = list(diag = diag(m), s1 = -2, s2 = 1)
  )
  schedule <- online_schedule(algorithm, n, grid$size, length(model$radii))
  observations <- online_observations(n, schedule$iterations, weights)
  recorder <- trace_recorder(keep_history)
  unit <- NULL
  coefficients <- t(prototypes)
  m_alpha <- m %*% coefficients
  q <- colSums(coefficients * m_alpha)
  for (k in seq_along(model$radii)) {
    presented <- schedule$block == k
    state <- cpp_online_relational(
      coefficients, m_alpha, q, m, terms$diag, terms$s1, terms$s2,
      observations[presented], schedule$rates[presented], grid$dist,
      model$radii[k], as.integer(control$kernel.int), algorithm$cut
    )
    coefficients <- state$coefficients
    m_alpha <- state$m_alpha
    if (k == length(model$radii)) {
      ## the exact products, without the rounding errors of the updates
      m_alpha <- m %*% coefficients
    }
    q <- colSums(coefficients * m_alpha)
    assigned <- coefficient_bmu(m_alpha, q, terms, online_weights(weights, n),
      relational = type == "relational"
    )
    recorder$add(k, model$radii[k], sum(schedule$block <= k), assigned$error,
      identical(unit, assigned$clusters),
      prototypes = t(coefficients)
    )
    unit <- assigned$clusters
  }
  cache <- switch(type,
    relational = list(Dalpha = unname(m_alpha), nf = q / 2),
    kernel = list(Kp = unname(m_alpha), pnorms = q)
  )
  list(
    prototypes = unname(t(coefficients)), unit = unit,
    trace = recorder$get(), history = recorder$history(), cache = cache
  )
}

#' Observations presented by an online training
#'
#' @param n the number of observations.
#' @param iterations the number of presentations.
#' @param weights the weights of the observations, or `NULL`.
#' @returns The indices of the observations presented, starting at 0,
#'   drawn with replacement with probabilities proportional to `weights`.
#' @noRd
online_observations <- function(n, iterations, weights) {
  if (is.null(weights)) {
    sample.int(n, iterations, replace = TRUE) - 1L
  } else {
    sample.int(n, iterations, replace = TRUE, prob = weights) - 1L
  }
}

#' Weights of the observations of an online training
#'
#' @param weights the weights, or `NULL`.
#' @param n the number of observations.
#' @returns `weights`, or ones without weights.
#' @noRd
online_weights <- function(weights, n) {
  if (is.null(weights)) rep(1, n) else weights
}

#' Best matching units from coefficients
#'
#' @param m_alpha the products of the squared dissimilarities or of the
#'   kernel matrix with the coefficients of the prototypes (one column per
#'   prototype).
#' @param q the quadratic forms of the coefficients.
#' @param terms a list with the `diag`, `s1` and `s2` terms of the
#'   distances (see `cpp_online_relational()`).
#' @param weights the weights of the observations.
#' @param relational whether the distances come from the relational
#'   formula, whose negative values are replaced by zero with a warning.
#' @returns A list with components `clusters`, the best matching unit of
#'   each observation, and `error`, the weighted mean of the squared
#'   distances to the prototypes of these units.
#' @noRd
coefficient_bmu <- function(m_alpha, q, terms, weights, relational) {
  distances <- terms$diag + terms$s1 * m_alpha +
    rep(terms$s2 * q, each = nrow(m_alpha))
  clusters <- max.col(-distances, ties.method = "first")
  best <- distances[cbind(seq_along(clusters), clusters)]
  best <- if (relational) relational_keep_positive(best) else pmax(best, 0)
  list(clusters = clusters, error = sum(weights * best) / sum(weights))
}
