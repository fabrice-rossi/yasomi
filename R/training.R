#' Quality of a self-organising map along its training
#'
#' `training_quality()` follows the training of a self-organising map: for
#' each assignment of the observations to the units, it gives the radius of
#' the neighbourhood and quality measures of the prototypes used by the
#' assignment. The assignments are recorded in the `trace` of the fitted map
#' (see [fit()]). [autoplot()][autoplot.som_training()] displays them.
#'
#' The quantisation error is recorded during the training, in the trace of
#' every fitted map. The other measures are [topographic_error()],
#' [kaski_lagus_error()] and [som_energy()]. They are computed from the
#' prototypes used by each assignment, which a map keeps when it is fitted
#' with `keep_history = TRUE`, and from the training data, which it must also
#' keep (`keep_data = TRUE`, the default). The energy is computed at the
#' radius of each assignment: with Heskes' rule, unnormalised influences
#' (`normalised = FALSE`) and the stepwise annealing, it decreases from an
#' epoch to the next as long as the radius does not change (Heskes, 1999).
#'
#' The distortion (`"distortion"`) and its three terms separate the
#' quantisation of the data from the cost of the organisation of the map, at
#' the radius of each assignment. The terms are `"local_variance"`,
#' `"neighbourhood_variance"` and `"neighbourhood_bias"`. The distortion and
#' its terms are computed on request only (see [distortion_decomposition()]).
#'
#' The spread of the prototypes (`"spread"`) is computed on request only. It
#' is the root mean squared distance between the prototypes and their centre
#' of mass, computed from the distances between the prototypes (see
#' [prototype_distances()]), for every type of data. It shows the
#' contraction of a map in the first steps of its training: with the
#' default initial radius (see the section "Annealing and radii" of
#' [som_model()]), the first update draws the prototypes towards the centre
#' of the data, to less than half of the spread of a PCA initialisation,
#' then the map unfolds as the radius decreases.
#'
#' For a generative topographic mapping (see [fit.gtm_model()]), each row
#' is an E step of its EM algorithm, which assigns the observations to
#' their best matching units, the modes of their responsibilities: the
#' log-likelihood replaces the radius, and the energy and the distortion,
#' which need a neighbourhood, are not available.
#'
#' The measures show how the map unfolds: the topographic error is high in
#' the first assignments, when the prototypes are still close to their
#' initial values, and decreases while the map organises; in the last
#' assignments, with small radii, the quantisation error decreases further
#' while the topographic error can increase again, as the units ignore more
#' and more their neighbours.
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param measures `NULL` (default) for the quantisation error, the
#'   topographic error, the error of Kaski and Lagus and the energy, the
#'   quantisation error alone when the map was fitted without
#'   `keep_history = TRUE`; or a subset of `"quantisation_error"`,
#'   `"topographic_error"`, `"kaski_lagus_error"`, `"energy"`,
#'   `"distortion"`, `"local_variance"`, `"neighbourhood_variance"`,
#'   `"neighbourhood_bias"` and `"spread"`.
#' @param diagonals whether the diagonal units of a rectangular grid are
#'   neighbours, for the topographic error and the error of Kaski and Lagus
#'   (see [topographic_error()]).
#' @returns An object of class `c("som_training", "data.frame")`, with one
#'   row per assignment and columns `assignment` (its index), `step`,
#'   `radius`, `iteration` and `stable` (from the trace of the map, see
#'   [fit()]; for a GTM, `iteration`, `log_likelihood` and `stable`), then
#'   one column per measure.
#' @references Heskes, T. (1999) Energy functions for self-organizing maps,
#'   in: E. Oja and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303--315.
#' @seealso [autoplot()][autoplot.som_training()] to display them.
#' @family quality measures
#' @examples
#' X <- scale(na.omit(countries[, 8:26]))
#' model <- som_model(som_grid(8, 6, topology = "hexagonal"),
#'   algorithm = som_batch("stepwise")
#' )
#' map <- fit(model, X, keep_history = TRUE)
#' head(training_quality(map))
#' tail(training_quality(map, c("quantisation_error", "topographic_error")))
#' # the contraction of the map in its first steps
#' head(training_quality(map, "spread"))
#' # the distortion and its terms
#' tail(training_quality(map, c(
#'   "distortion", "local_variance", "neighbourhood_variance",
#'   "neighbourhood_bias"
#' )))
#' @export
training_quality <- function(object, measures = NULL, diagonals = FALSE) {
  check_som_fit(object)
  check_flag(diagonals)
  distortion_terms <- c(
    "distortion", "local_variance", "neighbourhood_variance",
    "neighbourhood_bias"
  )
  all_measures <- c(
    "quantisation_error", "topographic_error", "kaski_lagus_error", "energy",
    distortion_terms, "spread"
  )
  gtm <- inherits(object, "gtm_fit")
  ## measures that need distances between distant prototypes, which a GTM
  ## with multinomial factors does not define
  undefined <- if (is_multinomial(object)) c("kaski_lagus_error", "spread")
  if (is.null(measures)) {
    measures <- if (is.null(object$history)) {
      "quantisation_error"
    } else {
      setdiff(all_measures, c(
        distortion_terms, "spread", if (gtm) "energy", undefined
      ))
    }
  } else {
    measures <- unique(match.arg(measures, all_measures, several.ok = TRUE))
    if ("kaski_lagus_error" %in% measures) {
      check_model_metric(object, "Kaski and Lagus' error needs")
    }
    if ("spread" %in% measures) {
      check_model_metric(object, "The spread of the prototypes needs")
    }
    if (gtm && "energy" %in% measures) {
      abort_gtm_neighbourhood("Heskes' energy")
    }
    if (gtm && any(distortion_terms %in% measures)) {
      abort_gtm_neighbourhood("The distortion")
    }
  }
  trace <- object$trace
  result <- if (gtm) {
    data.frame(
      assignment = seq_len(nrow(trace)), iteration = trace$iteration,
      log_likelihood = trace$log_likelihood, stable = trace$stable
    )
  } else {
    data.frame(
      assignment = seq_len(nrow(trace)), step = trace$step,
      radius = trace$radius, iteration = trace$iteration,
      stable = trace$stable
    )
  }
  columns <- names(result)
  if ("quantisation_error" %in% measures) {
    result$quantisation_error <- trace$error
  }
  recomputed <- setdiff(measures, "quantisation_error")
  if (length(recomputed) > 0L) {
    if (is.null(object$history)) {
      cli::cli_abort(
        c("{.fn training_quality} needs the prototypes of the training for
          {.val {recomputed}}",
          "x" = "The map was fitted with {.code keep_history = FALSE}.",
          "i" = "Fit the map with {.code keep_history = TRUE}."
        ),
        class = "yasomi_error_missing_data"
      )
    }
    # the spread of vector prototypes needs the prototypes only
    needs_data <- any(recomputed != "spread") ||
      inherits(object, c("som_relational", "som_kernel"))
    if (needs_data && is.null(object$data)) {
      abort_missing_data("{.fn training_quality}",
        hint = "Fit the map with {.code keep_data = TRUE}."
      )
    }
    values <- matrix(NA_real_, nrow(trace), length(recomputed),
      dimnames = list(NULL, recomputed)
    )
    squared <- training_squared_data(object)
    decompose <- any(distortion_terms %in% recomputed)
    for (k in seq_len(nrow(trace))) {
      map <- with_prototypes(object, object$history[, , k], squared)
      if (is_multinomial(object)) {
        ## the distances of a generalised GTM depend on its noise
        map$beta <- trace$beta[k]
        map$nu <- trace$nu[k]
      }
      if (is_saliency(object)) {
        map <- saliency_iteration(map, trace$beta[k], k)
      }
      if (decompose) {
        totals <- distortion_totals(
          distortion_decomposition(map, radius = trace$radius[k])
        )
      }
      values[k, ] <- vapply(recomputed, function(measure) {
        switch(measure,
          topographic_error = topographic_error(map, diagonals = diagonals),
          kaski_lagus_error = kaski_lagus_error(map, diagonals = diagonals),
          energy = som_energy(map, radius = trace$radius[k]),
          spread = prototype_spread(map),
          totals[[measure]]
        )
      }, double(1))
    }
    result <- cbind(result, values)
  }
  result <- result[c(columns, measures)]
  class(result) <- c("som_training", "data.frame")
  result
}

#' Spread of the prototypes of a map
#'
#' @param object a fitted map.
#' @returns The root mean squared distance between the prototypes and their
#'   centre of mass, from the distances between the prototypes: the mean of
#'   the squared distances to the centre of mass is the sum of the squared
#'   distances between the pairs of prototypes divided by the square of
#'   their number.
#' @noRd
prototype_spread <- function(object) {
  distances <- unclass(prototype_distances(object))
  sqrt(sum(distances^2) / object$model$grid$size^2)
}

#' Squared training data of a relational or kernel map
#'
#' @param object a fitted map, with its training data.
#' @returns The matrix of the squared dissimilarities for a relational map,
#'   the kernel matrix for a kernel map, `NULL` for vector data.
#' @noRd
training_squared_data <- function(object) {
  if (inherits(object, "som_relational")) {
    as.matrix(object$data^2, diag = 0)
  } else if (inherits(object, "som_kernel")) {
    unclass(object$data)
  }
}

#' A fitted map with other prototypes
#'
#' Replaces the prototypes of a map, and the quantities of its cache that
#' depend on them, so that the quality measures apply to the new prototypes.
#'
#' @param object a fitted map.
#' @param prototypes the new prototypes.
#' @param squared the squared dissimilarities or the kernel matrix (see
#'   `training_squared_data()`).
#' @returns `object` with `prototypes` and its cache updated; its units and
#'   trace are not.
#' @noRd
with_prototypes <- function(object, prototypes, squared) {
  dim(prototypes) <- dim(object$prototypes)
  dimnames(prototypes) <- dimnames(object$prototypes)
  object$prototypes <- prototypes
  if (inherits(object, "som_relational")) {
    d_alpha <- tcrossprod(squared, prototypes)
    object$cache <- list(
      Dalpha = d_alpha,
      nf = 0.5 * rowSums(prototypes * t(d_alpha))
    )
  } else if (inherits(object, "som_kernel")) {
    kp <- tcrossprod(squared, prototypes)
    object$cache <- list(Kp = kp, pnorms = rowSums(prototypes * t(kp)))
  }
  object
}

#' Plot the quality of a self-organising map along its training
#'
#' `autoplot()` displays the result of [training_quality()]: one panel for
#' the radius of the neighbourhood (the log-likelihood for a GTM) and one
#' per quality measure, against the index of the assignment of the
#' observations to the units. The assignments
#' that left the partition of the observations unchanged are drawn as open
#' points. `fortify()` gives the data drawn by `autoplot()`.
#'
#' @param object,model an object of class `"som_training"` returned by
#'   [training_quality()].
#' @param data not used (an argument of the generic).
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame with one row per assignment and per panel, and columns
#'   `assignment`, `step` (`NA` for a GTM), `iteration`, `stable`,
#'   `measure` (the radius, the log-likelihood or the measure, a factor)
#'   and `value`.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' X <- scale(na.omit(countries[, 8:26]))
#' model <- som_model(som_grid(8, 6, topology = "hexagonal"),
#'   algorithm = som_batch("stepwise")
#' )
#' map <- fit(model, X, keep_history = TRUE)
#' autoplot(training_quality(map))
#'
#' # the training trace of any map
#' autoplot(map, type = "training")
#' @exportS3Method ggplot2::autoplot
autoplot.som_training <- function(object, ...) {
  rlang::check_dots_empty()
  training_display(object)$draw()
}

#' @rdname autoplot.som_training
#' @exportS3Method ggplot2::fortify
fortify.som_training <- function(model, data, ...) {
  rlang::check_dots_empty()
  training_display(model)$data
}

#' Display of the quality of a map along its training
#'
#' @param x an object of class `"som_training"`.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
training_display <- function(x) {
  labels <- c(
    log_likelihood = "log-likelihood",
    radius = "radius", quantisation_error = "quantisation error",
    topographic_error = "topographic error",
    kaski_lagus_error = "Kaski-Lagus error", energy = "energy",
    distortion = "distortion", local_variance = "local variance",
    neighbourhood_variance = "neighbourhood variance",
    neighbourhood_bias = "neighbourhood bias", spread = "spread"
  )
  panels <- intersect(names(labels), names(x))
  n <- nrow(x)
  data <- data.frame(
    assignment = rep(x$assignment, times = length(panels)),
    step = rep(if (is.null(x$step)) NA_integer_ else x$step,
      times = length(panels)
    ),
    iteration = rep(x$iteration, times = length(panels)),
    stable = rep(x$stable, times = length(panels)),
    measure = factor(rep(unname(labels[panels]), each = n),
      levels = unname(labels[panels])
    ),
    value = unlist(lapply(panels, function(name) x[[name]]), use.names = FALSE)
  )
  draw <- function() {
    ggplot2::ggplot(data, ggplot2::aes(.data$assignment, .data$value)) +
      ggplot2::geom_line() +
      ggplot2::geom_point(ggplot2::aes(shape = .data$stable), size = 1.5) +
      ggplot2::scale_shape_manual(
        values = c("FALSE" = 19, "TRUE" = 1),
        labels = c("FALSE" = "changed", "TRUE" = "unchanged"),
        name = "partition"
      ) +
      ## long names on two lines: the strips are as high as the panels
      ggplot2::facet_wrap(ggplot2::vars(.data$measure),
        ncol = 1, scales = "free_y", strip.position = "left",
        labeller = ggplot2::label_wrap_gen(width = 14)
      ) +
      ggplot2::labs(x = "assignment", y = NULL) +
      ggplot2::theme(strip.placement = "outside")
  }
  list(data = data, draw = draw)
}
