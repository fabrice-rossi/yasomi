#' Prepare several dissimilarities of the same observations
#'
#' @param data a list of `"dist"` objects.
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns `data`, with class `"dist_list"` and names (`"dissimilarity_1"`,
#'   ... when they are missing).
#' @noRd
prepare_dist_list <- function(data, arg, call) {
  sizes <- vapply(data, attr, numeric(1), "Size")
  if (length(unique(sizes)) > 1L) {
    cli::cli_abort(
      c("The dissimilarities of {.arg {arg}} must describe the same
         observations",
        "x" = "They describe {sizes} observations."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  if (is.null(names(data))) {
    names(data) <- paste0("dissimilarity_", seq_along(data))
  }
  unnamed <- names(data) == ""
  names(data)[unnamed] <- paste0("dissimilarity_", which(unnamed))
  structure(data, class = "dist_list")
}

#' Combine several dissimilarities
#'
#' @param data a `"dist_list"` object.
#' @param alpha the weights of the dissimilarities.
#' @returns The `"dist"` object of the dissimilarities
#'   \eqn{\sqrt{\sum_m \alpha_m d_m^2}}{sqrt(sum_m alpha[m] d[m]^2)}, with
#'   the labels of the first dissimilarities.
#' @noRd
combine_dissimilarities <- function(data, alpha) {
  squared <- Reduce(`+`, Map(function(d, a) a * unclass(d)^2, data, alpha))
  attributes(squared) <- attributes(data[[1]])
  sqrt(squared)
}

#' Fit a self-organising map to several dissimilarities
#'
#' The method of the internal generic `fit_som()` for a list of
#' dissimilarities (see `fit.som_model()`): the relational map of their
#' combination, whose weights are adapted with `som_batch(adaptive = TRUE)`
#' and equal to 1 otherwise (any algorithm then applies to the combined
#' dissimilarities).
#'
#' @inheritParams fit_som
#' @returns A relational map, with a component `dissimilarity_weights`.
#' @noRd
#' @export
fit_som.dist_list <- function(data, model, weights, keep_data, keep_history,
                              verbose, call) {
  alpha <- stats::setNames(rep(1, length(data)), names(data))
  if (!is_adaptive(model$algorithm$adaptive)) {
    map <- fit_som(combine_dissimilarities(data, alpha), model, weights,
      keep_data, keep_history, verbose,
      call = call
    )
    map$dissimilarity_weights <- alpha
    return(map)
  }
  if (model$assignment != "single") {
    abort_assignment(model$assignment, "several dissimilarities",
      call = call
    )
  }
  check_groups(adaptive_groups(model$algorithm$adaptive), length(data),
    "dissimilarities",
    call = call
  )
  warn_random_sparse(model, call)
  control <- model_control(model, keep_history)
  squared <- lapply(data, function(d) as.matrix(d)^2)
  # the dissimilarities start standardised, the initialisation included
  alpha[] <- initial_weights(
    vapply(squared, total_dissimilarity, numeric(1), weights),
    adaptive_groups(model$algorithm$adaptive)
  )
  prototypes <- compute_init(model$init, combine_dissimilarities(data, alpha),
    model$grid, weights,
    call = call
  )$prototypes
  prototypes <- complete_initial_coefficients(prototypes, verbose)
  result <- with_negative_summary(
    multiple_relational_som(
      model$grid, squared, prototypes, weights, control, alpha
    ),
    call = call
  )
  if (verbose) {
    report_training(result$trace, model)
  }
  names(result$alpha) <- names(data)
  sparse <- isTRUE(model$algorithm$adaptive$sparse)
  if (sparse && model$algorithm$adaptive$refit) {
    alpha <- stats::setNames(
      refit_weights(result$chance, result$kept, floor = 0), names(data)
    )
    if (verbose) {
      report_refit(result$kept, model)
    }
    map <- fit_som(combine_dissimilarities(data, alpha),
      refit_model(model, result$prototypes), weights, keep_data,
      keep_history, verbose,
      call = call
    )
    map$model <- model
  } else {
    alpha <- result$alpha
    map <- new_som_fit(model, result$prototypes, result$unit, result$trace,
      data = if (keep_data) combine_dissimilarities(data, alpha),
      weights = weights, cache = result$cache, history = result$history,
      class = "som_relational"
    )
  }
  map$dissimilarity_weights <- alpha
  map$weight_history <- result$weight_history
  if (sparse) {
    map$sparse <- sparse_component(map, result, result$alpha)
  }
  map
}

#' Combine the dissimilarities between training and new observations
#'
#' A map fitted to several dissimilarities assigns new observations from
#' their dissimilarities to the training observations, one matrix per
#' dissimilarity, combined with the weights of the map.
#'
#' @param object a relational map.
#' @param new_data for a map fitted to several dissimilarities, a list of
#'   matrices (training observations in rows, new observations in
#'   columns), in the order of the dissimilarities or named as them.
#' @param call the environment of the call, for the error messages.
#' @returns The matrix of the combined dissimilarities, or `new_data` for
#'   a map fitted to a single dissimilarity.
#' @noRd
combine_new_dissimilarities <- function(object, new_data, call) {
  alpha <- object$dissimilarity_weights
  if (is.null(alpha)) {
    return(new_data)
  }
  valid <- is.list(new_data) && !is.data.frame(new_data) &&
    length(new_data) == length(alpha)
  if (!valid) {
    cli::cli_abort(
      c("{.arg new_data} must be a list of {length(alpha)} matrices of
         dissimilarities",
        "x" = "The map was fitted to {length(alpha)} dissimilarities:
               {.val {names(alpha)}}.",
        "i" = "Give one matrix per dissimilarity, between the training and
               the new observations."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  if (select_by_name(names(alpha), names(new_data))) {
    new_data <- new_data[names(alpha)]
  }
  for (d in new_data) {
    check_cross_matrix(object, d, "dissimilarities", call = call)
  }
  sqrt(Reduce(`+`, Map(function(d, a) a * d^2, new_data, alpha)))
}

#' Batch relational SOM with adaptive weights of several dissimilarities
#'
#' The relational SOM of the combination \eqn{\sum_m \alpha_m D_m^2} of
#' the squared dissimilarities, whose weights (of product 1) start from
#' `initial_weights()` and are updated after each update of the prototypes
#' by the closed form of
#' `adaptive_som()`: the dispersion of the dissimilarities \eqn{m} is
#' \eqn{S_m = \frac{1}{2} \sum_u n_u \beta_u^T D_m^2 \beta_u}{S[m] = 1/2
#' sum_u n[u] t(beta[u]) D[m]^2 beta[u]}, where \eqn{\beta_u}{beta[u]} are
#' the coefficients of the prototype of the unit \eqn{u} and \eqn{n_u}{n[u]}
#' the total influence of the observations on it.
#'
#' @param somgrid the prior structure.
#' @param squared the list of the matrices of the squared dissimilarities.
#' @param prototypes the coefficients of the initial prototypes, which sum
#'   to one.
#' @param weights the weights of the observations, or `NULL`.
#' @param control the training parameters given by `model_control()`.
#' @param start the initial weights of the dissimilarities.
#' @returns A list with components `prototypes`, `unit`, `trace`, `history`
#'   and `cache` (as for `relational_som_continuous()`), `alpha`, the
#'   final weights of the dissimilarities, `weight_history` (see
#'   `weight_history()`) and, for sparse weights, `chance` (see
#'   `dissimilarity_chance()`), `kept` and `ratios` (see
#'   `sparse_weights()`, at the last update).
#' @noRd
multiple_relational_som <- function(somgrid, squared, prototypes, weights,
                                    control, start) {
  n <- nrow(squared[[1]])
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  groups <- control$groups
  chance <- if (isTRUE(control$adaptive$sparse)) {
    dissimilarity_chance(squared, weights, groups, control$adaptive$margin)
  }
  combine <- function(alpha) Reduce(`+`, Map(`*`, alpha, squared))
  # the halves of the squared norms of the prototypes, b^T D b / 2
  half_norms <- function(coefficients, d) {
    0.5 * rowSums((coefficients %*% d) * coefficients)
  }
  relational_distances <- function(state) {
    d_alpha <- tcrossprod(state$diss, state$coefficients)
    nf <- half_norms(state$coefficients, state$diss)
    list(d_alpha = d_alpha, nf = nf, distances = sweep(d_alpha, 2, nf))
  }
  assign <- function(state) {
    distances <- relational_distances(state)$distances
    unit <- max.col(-distances, ties.method = "first")
    list(
      unit = unit,
      error = sum(weights * relational_keep_positive(
        distances[cbind(seq_len(n), unit)]
      )) / sum(weights),
      prototypes = state$coefficients
    )
  }
  update <- function(state, radius) {
    nv <- neighborhood(somgrid, radius, control$kernel.fun,
      normalised = control$normalised
    )
    influence <- nv[, state$unit, drop = FALSE] *
      rep(weights, each = nrow(nv))
    totals <- rowSums(influence)
    updated <- totals > 0
    state$coefficients[updated, ] <- influence[updated, , drop = FALSE] /
      totals[updated]
    dispersion <- vapply(squared, function(d) {
      sum(totals * half_norms(state$coefficients, d))
    }, numeric(1))
    if (is.null(chance)) {
      state$alpha <- adaptive_weights(dispersion, state$alpha, groups)
    } else {
      # the between dispersion is the total dispersion of the
      # neighbourhoods minus their within dispersion
      reach <- colSums(nv)[state$unit]
      between <- view_totals(
        colSums(weights * reach * chance$centred) - dispersion,
        chance$views
      )
      sparse <- sparse_weights(
        between, chance, influence_sums(state$unit, weights, nv),
        state$kept, state$alpha[chance$first],
        floor = 0
      )
      state$alpha <- sparse$lambda[chance$views]
      state$kept <- sparse$kept
      state$ratios <- sparse$ratios
    }
    state$diss <- combine(state$alpha)
    state$updates <- c(state$updates, list(state$alpha))
    state
  }
  alpha <- unname(start)
  result <- batch_schedule(
    control,
    list(
      unit = rep(1L, n), coefficients = prototypes, alpha = alpha,
      diss = combine(alpha), updates = list(),
      kept = if (!is.null(chance)) rep(TRUE, nrow(chance$sums))
    ),
    assign, update
  )
  state <- result$state
  final <- relational_distances(state)
  list(
    prototypes = state$coefficients, unit = state$unit,
    trace = result$trace, history = result$history,
    cache = list(Dalpha = final$d_alpha, nf = final$nf),
    alpha = state$alpha,
    weight_history = weight_history(start, state$updates, names(start)),
    chance = chance, kept = state$kept, ratios = state$ratios
  )
}
