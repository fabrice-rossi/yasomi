#' Adaptive weights of the variables
#'
#' `som_adaptive()` specifies the weights of the variables of vector data,
#' or of several dissimilarities, adapted during the batch training, for the
#' `adaptive` argument of [som_batch()]. A variable that the map organises
#' well receives a large weight. They also apply to a k-means
#' ([kmeans_model()]), a map without neighbourhood, whose help page
#' describes the sparse weights of a k-means.
#'
#' The squared distances between the observations and the prototypes of
#' vector data are weighted sums of the squared differences of their
#' variables, \eqn{\sum_j \lambda_j (x_j -
#' m_j)^2}{sum_j lambda[j] (x[j] - m[j])^2}, whose weights are adapted
#' during the training (de Carvalho et al., 2016): after each update of the
#' prototypes, the weights minimise the sum over the observations and the
#' units of the influences times the weighted squared distances, under the
#' constraint that their product is 1, which gives
#' \eqn{\lambda_j = (\prod_l S_l)^{1/p} / S_j}{lambda[j] = prod(S)^(1/p) /
#' S[j]}, where \eqn{S_j}{S[j]} is this sum restricted to the variable
#' \eqn{j} and \eqn{p} the number of variables. A variable that varies
#' little within the neighbourhoods of the map, which it therefore
#' organises well, receives a large weight. The fitted map holds the
#' weights in its `variable_weights` component; its prototypes and data are
#' in the space of the weighted variables (each variable multiplied by the
#' square root of its weight), as the scaling of the data (see the
#' `scaling` argument of [som_model()]), which includes these weights, so
#' that [predict()] and the quality measures use the weighted distances.
#'
#' The weights start from those that this formula gives to the total
#' dispersions of the variables, their variances weighted by the weights of
#' the observations. These are the dispersions of a map of a single unit:
#' the initial weights are inversely proportional to the variances, with a
#' product of 1, and the variables start standardised. The initialisation
#' of the model is computed on the variables weighted in the same way (given
#' prototypes are used as they are). The map therefore does not depend on
#' the units of the variables: multiplying a variable by a constant changes
#' its weight, not the map. The weights themselves depend on the units.
#'
#' `groups` gives the group of each variable, in the order of the columns
#' of the data: a group holds for instance the
#' indicators coming from the same source, or the dummy variables coding
#' the same factor. The variables of a group share their weight, adapted in
#' the same way from the sum of their dispersions, under the constraint that
#' the product of the weights of the groups is 1. The groups start
#' standardised: multiplying all the variables of a group by the same
#' constant does not change the map.
#'
#' The variables are those of the user: with factors or a formula (see the
#' section "Factors" of [som_model()]), the columns of a variable, the
#' indicators of a factor or the columns of a term such as `poly(x, 2)`,
#' share one weight, and `groups` gives the group of each variable of the
#' data frame or term of the formula. The `variable_weights` component of
#' the map still has one weight per column.
#'
#' The adaptive weights are implemented for vector data without missing
#' values, with the single assignment rule and without robust updates. A
#' variable that is constant within the neighbourhoods would receive an
#' infinite weight (it is bounded): remove the constant variables.
#'
#' The weights favour the variables that the map makes nearly constant
#' within its neighbourhoods, and this can go too far. A variable with a
#' few distinct values, such as a binary variable or the indicators of a
#' factor, can become constant within the units. Its dispersion then
#' approaches zero, it takes almost all the weight, and the map is
#' organised by it alone. Look at the weights after the training: when one
#' variable or group holds most of them, fit the map with equal weights, or
#' put this variable in a group with related ones.
#'
#' The adaptive weights reduce the influence of noise variables, unrelated
#' to the others, but do not remove it: in experiments with added noise
#' variables, these kept about a tenth of the weight that equal weights
#' would give them. Two approaches remove them before the training. When
#' the other variables are redundant, the leading principal coordinates of
#' [reduced_data()] hold their structure and leave out most of the noise. A
#' parallel analysis (Horn, 1965) chooses their number: it keeps the axes
#' whose variance exceeds the variance of the same axis on copies of the
#' data whose variables are permuted independently. Otherwise, fit a map
#' without each variable in turn, and test the association of the variable
#' with the units of that map by [som_association()]: a variable that the
#' other variables do not organise can be left out.
#'
#' The same weights combine several dissimilarities of the same
#' observations, given to [fit()][fit.som_model()] as a list of `"dist"`
#' objects: each dissimilarity takes the place of a variable, and its
#' dispersion is computed by the relational formula. The section "Several
#' dissimilarities" of [fit()][fit.som_model()] describes them.
#'
#' @section Sparse weights:
#' With `sparse = TRUE`, the weights leave out the views that the map does
#' not organise more than chance, such as noise variables. A view is a
#' variable, a group of variables or a dissimilarity. After each update of
#' the prototypes, the between dispersion of each view is compared with its
#' chance level. The between dispersion of a view is the dispersion of the
#' prototypes of the neighbourhoods around the centre of the data, each
#' weighted by the total influence of its neighbourhood: \eqn{B_v = \sum_u
#' N_u \|p_u - m\|^2}{B[v] = sum_u N[u] ||p[u] - m||^2}, computed on the
#' variables of the view (or by the relational formula from its
#' dissimilarity). Its chance level comes from random permutations of the
#' observations of the view, which break its relation with the map: the
#' threshold \eqn{s_v}{s[v]} is the mean of \eqn{B_v}{B[v]} under these
#' permutations plus `margin` standard deviations. \eqn{B_v}{B[v]} is a
#' Mantel statistic (Mantel, 1967), whose mean and variance under the
#' permutations have closed forms: no permutation is drawn.
#'
#' The views whose between dispersion does not exceed their threshold
#' receive a null weight (for vector data, \eqn{10^{-12}}{1e-12} times the
#' largest weight, so that the scaling of the map stays finite). The other
#' views receive weights proportional to their excess over the threshold,
#' relative to their total dispersion \eqn{T_v}{T[v]}: \eqn{\lambda_v
#' \propto (B_v - s_v) / T_v^2}{lambda[v] ~ (B[v] - s[v]) / T[v]^2}, with
#' a product of 1 over the views kept. The share of a view in the
#' dispersion of the weighted data, \eqn{\lambda_v T_v}{lambda[v] T[v]},
#' is then proportional to its relative excess \eqn{(B_v - s_v) /
#' T_v}{(B[v] - s[v]) / T[v]}, whatever the units of the views. This
#' excess is at most 1: unlike the weights of de Carvalho et al., the
#' sparse weights cannot give almost all the weight to a view that the map
#' makes constant within its neighbourhoods. When no view exceeds its
#' threshold, the weights do not change.
#'
#' With `refit = TRUE` (default), the map is then refitted with equal
#' weights on the views kept. These weights are the initial weights of
#' the views kept, those of standardised views. The training restarts from
#' the prototypes of the sparse map, with radii decreasing from
#' `refit_radius` (1 by default) to the final radius of the model, by the
#' default number of radii: a narrow neighbourhood keeps the organisation
#' of the sparse map, without the contraction of the prototypes under a
#' large radius. The fitted map holds the weights of the refit in
#' `variable_weights` (or `dissimilarity_weights`); its `trace` and
#' `history` are those of the refit, and its `sparse` component describes
#' the sparse training (see the section "Value" of
#' [fit()][fit.som_model()]). With `refit = FALSE`, the map is the sparse
#' map.
#'
#' The views kept depend on the map at the start. In experiments with
#' added noise variables, the sparse weights started from the principal
#' components kept all the views related to the others and left out about
#' 97% of the noise, whereas from random prototypes, they left out 4 to 8%
#' of the related views. [fit()][fit.som_model()] warns when sparse weights
#' start from random prototypes (class `yasomi_warning_random_sparse`).
#'
#' At each update, the thresholds take a number of operations of the order
#' of \eqn{M M_o^2}{M M_o^2}, for a map of \eqn{M} units of which \eqn{M_o}
#' hold observations: the sparse weights suit maps of a few hundred units.
#'
#' @param groups `NULL` (default) for one weight per variable or
#'   dissimilarity (the indicators of a factor sharing one), or a vector
#'   giving the group of each variable or dissimilarity (character, factor
#'   or numeric, without missing values): the members of a group share
#'   their weight.
#' @param sparse whether the weights are sparse: the views that do not
#'   organise the map more than chance are left out (see the section
#'   "Sparse weights").
#' @param margin for sparse weights, the number of standard deviations of
#'   the chance level that a view must exceed.
#' @param refit for sparse weights, whether the map is refitted with equal
#'   weights on the views kept (on the standardised views), from the
#'   prototypes of the sparse map.
#' @param refit_radius for sparse weights refitted, the initial radius of
#'   the refit.
#' @returns An object of class `"som_adaptive"`, a list with components
#'   `groups`, `sparse`, `margin`, `refit` and `refit_radius`.
#' @references de Carvalho, F. A. T., Bertrand, P. and Simões, E. C. (2016)
#'   Batch SOM algorithms for interval-valued data with automatic weighting
#'   of the variables, *Neurocomputing*, 182, 66--81.
#'
#'   Horn, J. L. (1965) A rationale and test for the number of factors in
#'   factor analysis, *Psychometrika*, 30, 179--185.
#'
#'   Mantel, N. (1967) The detection of disease clustering and a
#'   generalized regression approach, *Cancer Research*, 27(2), 209--220.
#' @family SOM fitting
#' @examples
#' som_adaptive()
#' model <- som_model(som_grid(6, 5),
#'   algorithm = som_batch(adaptive = TRUE),
#'   scaling = "unit_variance"
#' )
#' map <- fit(model, iris[1:4])
#' map$variable_weights
#'
#' # one weight for the sepals and one for the petals
#' grouped <- update(model,
#'   algorithm = som_batch(
#'     adaptive = som_adaptive(groups = c("sepal", "sepal", "petal", "petal"))
#'   )
#' )
#' fit(grouped, iris[1:4])$variable_weights
#'
#' # sparse weights leave out a noise variable
#' noisy <- cbind(iris[1:4], noise = stats::rnorm(150))
#' sparse <- update(model,
#'   algorithm = som_batch(adaptive = som_adaptive(sparse = TRUE))
#' )
#' map <- fit(sparse, noisy)
#' map$sparse$views
#' @export
som_adaptive <- function(groups = NULL, sparse = FALSE, margin = 2,
                         refit = TRUE, refit_radius = 1) {
  if (!is.null(groups)) {
    vector <- is.character(groups) || is.factor(groups) || is.numeric(groups)
    if (!vector || length(groups) == 0L || anyNA(groups)) {
      cli::cli_abort(c(
        "{.arg groups} must be {.code NULL} or a vector giving the group of
         each variable or dissimilarity, without missing values",
        "x" = "It is {.obj_type_friendly {groups}}."
      ))
    }
  }
  check_flag(sparse)
  check_number(margin)
  check_flag(refit)
  check_number(refit_radius, positive = TRUE)
  structure(
    list(
      groups = groups, sparse = sparse, margin = margin, refit = refit,
      refit_radius = refit_radius
    ),
    class = "som_adaptive"
  )
}

#' @export
format.som_adaptive <- function(x, ...) {
  cli::cli_format_method({
    # nolint next: object_usage_linter. Used in a cli message.
    description <- adaptive_description(x)
    cli::cli_text(
      "{toupper(substr(description, 1, 1))}{substring(description, 2)}."
    )
  })
}

#' @export
print.som_adaptive <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Batch SOM with adaptive weights of the variables
#'
#' Runs the batch algorithm on vector data with the squared distances
#' \eqn{\sum_j \lambda_j (x_j - m_j)^2}, with one weight \eqn{\lambda_j} per
#' variable. The weights have a product of 1. They start from
#' `initial_weights()` (standardised variables), and are updated after each
#' update of the prototypes by the closed form of de Carvalho et al. (2016):
#' \eqn{\lambda_j = (\prod_l S_l)^{1/p} / S_j}{lambda[j] = prod(S)^(1/p) /
#' S[j]}, where \eqn{S_j} is the sum over the observations and the units of
#' the influences times the squared differences on the variable \eqn{j}. The
#' assignments use the compiled search of the best matching units on the
#' data multiplied by \eqn{\sqrt{\lambda_j}}{sqrt(lambda[j])}.
#'
#' @param somgrid the prior structure.
#' @param data a numeric matrix without missing values.
#' @param prototypes the initial prototypes.
#' @param weights the weights of the observations, or `NULL`.
#' @param control the training parameters given by `model_control()`.
#' @param start the initial weights of the variables.
#' @returns A list with components `prototypes` (in the space of the
#'   data), `unit`, `trace`, `history` (as for `batchsom_lowlevel()`),
#'   `variable_weights`, the final weights of the variables,
#'   `weight_history` (see `weight_history()`) and, for sparse weights,
#'   `chance` (see `vector_chance()`), `kept` and `ratios` (see
#'   `sparse_weights()`, at the last update).
#' @noRd
adaptive_som <- function(somgrid, data, prototypes, weights, control,
                         start) {
  n <- nrow(data)
  units <- somgrid$size
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  squares <- data^2
  groups <- control$groups
  chance <- if (isTRUE(control$adaptive$sparse)) {
    vector_chance(data, weights, groups, control$adaptive$margin)
  }
  assign <- function(state) {
    root <- sqrt(state$lambda)
    winners <- cpp_bmu(
      sweep(state$prototypes, 2, root, "*"), sweep(data, 2, root, "*"),
      weights, yasomi_threads()
    )
    list(
      unit = as.integer(winners$clusters), error = winners$error,
      prototypes = state$prototypes
    )
  }
  update <- function(state, radius) {
    nv <- neighborhood(somgrid, radius, control$kernel.fun,
      normalised = control$normalised
    )
    sums <- nv %*% weighted_unit_sums(data, state$unit, weights, units)
    norms <- drop(nv %*% weighted_counts(state$unit, weights, units))
    updated <- norms > control$cut
    state$prototypes[updated, ] <- (sums / norms)[updated, ]
    # the weights of the variables, for the new prototypes
    m <- state$prototypes
    if (is.null(chance)) {
      dispersion <- colSums(
        nv %*% weighted_unit_sums(squares, state$unit, weights, units) -
          2 * m * sums + norms * m^2
      )
      state$lambda <- adaptive_weights(dispersion, state$lambda, groups)
    } else {
      reached <- norms > 0
      means <- sums[reached, , drop = FALSE] / norms[reached]
      between <- view_totals(
        colSums(norms[reached] * sweep(means, 2, chance$centre)^2),
        chance$views
      )
      sparse <- sparse_weights(
        between, chance, influence_sums(state$unit, weights, nv),
        state$kept, state$lambda[chance$first],
        floor = 1e-12
      )
      state$lambda <- sparse$lambda[chance$views]
      state$kept <- sparse$kept
      state$ratios <- sparse$ratios
    }
    state$updates <- c(state$updates, list(state$lambda))
    state
  }
  prototypes <- as.matrix(prototypes)
  result <- batch_schedule(
    control,
    list(
      unit = rep(1L, n), prototypes = prototypes,
      lambda = start, updates = list(),
      kept = if (!is.null(chance)) rep(TRUE, nrow(chance$sums))
    ),
    assign, update
  )
  prototypes <- result$state$prototypes
  dimnames(prototypes) <- list(NULL, colnames(data))
  history <- result$history
  if (!is.null(history)) {
    dimnames(history) <- list(NULL, colnames(data), NULL)
  }
  lambda <- result$state$lambda
  names(lambda) <- colnames(data)
  list(
    prototypes = prototypes, unit = result$state$unit,
    trace = result$trace, history = history, variable_weights = lambda,
    weight_history = weight_history(
      start, result$state$updates, colnames(data)
    ),
    chance = chance, kept = result$state$kept, ratios = result$state$ratios
  )
}

#' History of adaptive weights
#'
#' @param start the initial weights.
#' @param updates a list of the weights after each update.
#' @param names the names of the weights.
#' @returns A matrix with one row per update, the first one holding the
#'   initial weights, and one column per weight.
#' @noRd
weight_history <- function(start, updates, names) {
  history <- do.call(rbind, c(list(unname(start)), lapply(updates, unname)))
  dimnames(history) <- list(NULL, names)
  history
}

#' Weights of product one adapted to dispersions
#'
#' The weights \eqn{\lambda_j = (\prod_l S_l)^{1/p} / S_j}{lambda[j] =
#' prod(S)^(1/p) / S[j]} that minimise \eqn{\sum_j \lambda_j S_j}{sum_j
#' lambda[j] S[j]} under the constraint that their product is one (de
#' Carvalho et al., 2016). A null dispersion would give an infinite weight:
#' the dispersions are bounded below by `1e-10` times the largest one.
#'
#' With groups, the dispersions of a group are summed, and its weight
#' given to each of its members.
#'
#' @param dispersion the dispersions \eqn{S_j}{S[j]}.
#' @param previous the current weights, kept when all the dispersions are
#'   null.
#' @param groups the groups (integers from 1), or `NULL` for one weight per
#'   dispersion.
#' @returns The weights, one per dispersion.
#' @noRd
adaptive_weights <- function(dispersion, previous, groups = NULL) {
  largest <- max(dispersion)
  if (!(largest > 0)) {
    return(previous)
  }
  if (!is.null(groups)) {
    total <- as.vector(tapply(dispersion, groups, sum))
    return(adaptive_weights(total, previous)[groups])
  }
  dispersion <- pmax(dispersion, 1e-10 * largest)
  exp(mean(log(dispersion))) / dispersion
}

#' Initial adaptive weights
#'
#' The adaptive weights start from the weights that the closed form of
#' `adaptive_weights()` gives to the total dispersions of the views, which
#' are the dispersions of a map of a single unit: inversely proportional to
#' the total dispersions, with a product of 1. The views (variables, groups
#' of variables or dissimilarities) then start standardised, and the map
#' does not depend on their units: neither the closed form nor this start
#' change when a view is multiplied by a constant.
#'
#' @param dispersion the total dispersions of the variables or of the
#'   dissimilarities, given by `total_dispersions()` or
#'   `total_dissimilarity()`.
#' @param groups the groups (integers from 1), or `NULL` for one weight per
#'   dispersion.
#' @returns The initial weights, one per dispersion.
#' @noRd
initial_weights <- function(dispersion, groups = NULL) {
  adaptive_weights(dispersion, rep(1, length(dispersion)), groups)
}

#' Total dispersions of the variables
#'
#' @param data a numeric matrix without missing values.
#' @param weights the weights of the observations, or `NULL`.
#' @returns The weighted mean squared deviation of each variable from its
#'   weighted mean, \eqn{\sum_i w_i (x_{ij} - \bar x_j)^2 / \sum_i w_i}.
#' @noRd
total_dispersions <- function(data, weights) {
  if (is.null(weights)) {
    weights <- rep(1, nrow(data))
  }
  centre <- colSums(weights * data) / sum(weights)
  colSums(weights * sweep(data, 2, centre)^2) / sum(weights)
}

#' Total dispersion of a dissimilarity
#'
#' @param squared the matrix of the squared dissimilarities.
#' @param weights the weights of the observations, or `NULL`.
#' @returns Half the weighted mean of the squared dissimilarities,
#'   \eqn{\sum_{i,k} w_i w_k d_{ik}^2 / (2 (\sum_i w_i)^2)}: the total
#'   dispersion of `total_dispersions()`, summed over the variables, when
#'   the dissimilarity is the Euclidean distance between vectors.
#' @noRd
total_dissimilarity <- function(squared, weights) {
  if (is.null(weights)) {
    weights <- rep(1, nrow(squared))
  }
  drop(weights %*% squared %*% weights) / (2 * sum(weights)^2)
}

#' Initial prototypes of a map with adaptive weights
#'
#' The initialisation of the model computed on the data whose variables are
#' multiplied by the square roots of the initial weights (the standardised
#' views), its prototypes given back in the units of the data, so that they
#' do not depend on the units of the views either. Given prototypes are
#' kept as they are.
#'
#' @param init the initialisation of the model.
#' @param data a numeric matrix without missing values.
#' @param grid the prior structure.
#' @param weights the weights of the observations, or `NULL`.
#' @param start the initial weights of the variables.
#' @param call the environment of the call, for the error messages.
#' @returns The matrix of the initial prototypes.
#' @noRd
adaptive_init <- function(init, data, grid, weights, start, call) {
  if (inherits(init, "som_init_given")) {
    return(compute_init(init, data, grid, weights, call = call)$prototypes)
  }
  root <- sqrt(start)
  prototypes <- compute_init(init, sweep(data, 2, root, "*"), grid, weights,
    call = call
  )$prototypes
  sweep(prototypes, 2, root, "/")
}

#' Adaptive weights of an algorithm
#'
#' @param adaptive the `adaptive` component of an algorithm: `NULL` or an
#'   object of class `"som_adaptive"`.
#' @returns `is_adaptive()` returns whether weights are adapted,
#'   `adaptive_groups()` the groups as integers, or `NULL` for one weight
#'   per variable (or without adaptive weights).
#' @noRd
is_adaptive <- function(adaptive) {
  !is.null(adaptive)
}

#' @rdname is_adaptive
#' @noRd
adaptive_groups <- function(adaptive) {
  groups <- adaptive$groups
  if (is.null(groups)) NULL else as.integer(factor(groups))
}

#' Resolve the `adaptive` argument of `som_batch()`
#'
#' @param adaptive `FALSE`, `TRUE` or an object of class `"som_adaptive"`.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` without adaptive weights, otherwise their specification
#'   (`som_adaptive()` for `TRUE`).
#' @noRd
adaptive_specification <- function(adaptive, call = rlang::caller_env()) {
  if (inherits(adaptive, "som_adaptive")) {
    return(adaptive)
  }
  if (!rlang::is_bool(adaptive)) {
    cli::cli_abort(
      c("{.arg adaptive} must be {.code TRUE}, {.code FALSE} or a
         specification made by {.fn som_adaptive}",
        "x" = "It is {.obj_type_friendly {adaptive}}.",
        "i" = "Give the groups of variables by
               {.code som_adaptive(groups = )}."
      ),
      call = call
    )
  }
  if (adaptive) som_adaptive() else NULL
}

#' Describe adaptive weights
#'
#' @param adaptive an object of class `"som_adaptive"`.
#' @returns A character string.
#' @noRd
adaptive_description <- function(adaptive) {
  description <- if (is.null(adaptive$groups)) {
    "adaptive weights of the variables"
  } else {
    sprintf(
      "adaptive weights of %d groups of variables",
      length(unique(adaptive$groups))
    )
  }
  if (!isTRUE(adaptive$sparse)) {
    return(description)
  }
  refit <- if (adaptive$refit) {
    sprintf(", refitted from the radius %s", adaptive$refit_radius)
  } else {
    ", not refitted"
  }
  sprintf(
    "sparse %s at the chance level (margin %s%s)", description,
    adaptive$margin, refit
  )
}

#' Check that the groups of adaptive weights match the data
#'
#' @param groups the groups given by `adaptive_groups()`, or `NULL`.
#' @param count the number of variables or of dissimilarities.
#' @param what what is grouped, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_groups <- function(groups, count, what, call) {
  if (!is.null(groups) && length(groups) != count) {
    cli::cli_abort(
      c("The adaptive weights must give the group of each of the {what}",
        "x" = "{.arg groups} has length {length(groups)}, for {count}
               {what}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  invisible(NULL)
}

#' Check that a map with adaptive weights of the variables can be fitted
#'
#' @param model the SOM specification.
#' @param data the (scaled) numeric matrix.
#' @param coding the coding of the variables (see `new_coding()`), or
#'   `NULL`: the groups are then given per variable of the user, not per
#'   column.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_adaptive <- function(model, data, coding, call) {
  if (model$assignment != "single") {
    abort_assignment(model$assignment, "the adaptive weights of the
      variables", call = call)
  }
  if (anyNA(data)) {
    cli::cli_abort(
      c("The adaptive weights of the variables need data without missing
        values",
        "i" = "Impute the missing values first, e.g. with
               {.fn som_impute}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  count <- if (is.null(coding)) ncol(data) else length(coding$variables)
  check_groups(adaptive_groups(model$algorithm$adaptive), count,
    "variables",
    call = call
  )
  invisible(NULL)
}

#' Groups of the columns sharing an adaptive weight
#'
#' @param adaptive the specification of the adaptive weights, an object
#'   of class `"som_adaptive"`.
#' @param coding the coding of the variables (see `new_coding()`), or
#'   `NULL`.
#' @returns The group of each column, as integers, or `NULL` for one weight
#'   per column. Without a coding, the groups of `adaptive`; with one, the
#'   columns of a variable (the indicators of a factor) share its group,
#'   each variable being its own group without groups.
#' @noRd
adaptive_columns <- function(adaptive, coding) {
  if (is.null(coding)) {
    return(adaptive_groups(adaptive))
  }
  groups <- adaptive_groups(adaptive) %||% seq_along(coding$variables)
  groups[coding$assign]
}

#' Fold the weights of the variables into the scaling of the data
#'
#' A distance weighted by \eqn{\lambda_j} is the Euclidean distance between
#' vectors whose variables are multiplied by \eqn{\sqrt{\lambda_j}}: the
#' fitted map keeps its prototypes and its data in this space, the scales
#' of the scaling being divided by \eqn{\sqrt{\lambda_j}}, so that new data
#' are transformed in the same way.
#'
#' @param scaling the scaling of the data (see `data_scaling()`), or
#'   `NULL`.
#' @param lambda the weights of the variables.
#' @returns The scaling, a list with components `centre` and `scale`.
#' @noRd
fold_variable_weights <- function(scaling, lambda) {
  if (is.null(scaling)) {
    scaling <- list(
      centre = stats::setNames(rep(0, length(lambda)), names(lambda)),
      scale = stats::setNames(rep(1, length(lambda)), names(lambda))
    )
  }
  scaling$scale <- scaling$scale / sqrt(lambda)
  scaling
}

#' Views of adaptive weights
#'
#' @param object a map fitted with adaptive weights.
#' @returns A named list with one element per view (a variable of the user,
#'   a group of variables or of dissimilarities, or a dissimilarity), the
#'   indices of its columns in the weights of the map.
#' @noRd
weight_views <- function(object) {
  alpha <- object$dissimilarity_weights
  if (is.null(alpha)) {
    columns <- variable_columns(object)
  } else {
    # the dissimilarities are always named (see `dist_list()`)
    columns <- stats::setNames(as.list(seq_along(alpha)), names(alpha))
  }
  groups <- object$model$algorithm$adaptive$groups
  if (is.null(groups)) {
    return(columns)
  }
  lapply(split(seq_along(columns), factor(groups)), function(k) {
    unlist(columns[k], use.names = FALSE)
  })
}

#' Shares of the views in the weighted dispersion
#'
#' The weights start inversely proportional to the total dispersions
#' \eqn{T_v} of the views, so that the share of the view \eqn{v} in the
#' total dispersion of the weighted data, \eqn{\lambda_v T_v / \sum_w
#' \lambda_w T_w}, is the ratio of its weight to its initial weight,
#' divided by the sum of these ratios.
#'
#' @param object a map fitted with adaptive weights.
#' @returns A data frame with one row per update and view (see
#'   `weights_display()`).
#' @noRd
weight_shares <- function(object) {
  history <- object$weight_history
  views <- weight_views(object)
  first <- vapply(views, `[[`, integer(1), 1L)
  weights <- history[, first, drop = FALSE]
  ratios <- sweep(weights, 2, weights[1, ], "/")
  shares <- ratios / rowSums(ratios)
  updates <- nrow(history)
  data.frame(
    assignment = rep(seq_len(updates) - 1L, times = length(views)),
    view = factor(rep(names(views), each = updates), levels = names(views)),
    weight = as.vector(weights),
    share = as.vector(shares)
  )
}

#' Display of the adaptive weights of a map
#'
#' @param object a fitted map.
#' @param form `"history"` or `"bars"`, or `NULL` for the default.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
weights_display <- function(object, form, call) {
  if (is.null(object$weight_history)) {
    cli::cli_abort(
      c("The map has no adaptive weights",
        "i" = "Fit it with {.code som_batch(adaptive = TRUE)}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  form <- match.arg(form, c("history", "bars"))
  data <- weight_shares(object)
  if (form == "bars") {
    data <- data[data$assignment == max(data$assignment), ]
    rownames(data) <- NULL
  }
  views <- nlevels(data$view)
  draw <- function() {
    if (form == "history") {
      ggplot2::ggplot(data, ggplot2::aes(
        .data$assignment, .data$share,
        colour = .data$view
      )) +
        ggplot2::geom_line() +
        ggplot2::labs(
          x = "assignment", y = "share of the dispersion", colour = NULL
        )
    } else {
      ggplot2::ggplot(data, ggplot2::aes(
        .data$share, stats::reorder(.data$view, .data$share)
      )) +
        ggplot2::geom_col() +
        ggplot2::geom_vline(xintercept = 1 / views, linetype = "dashed") +
        ggplot2::labs(x = "share of the dispersion", y = NULL)
    }
  }
  list(data = data, draw = draw)
}
